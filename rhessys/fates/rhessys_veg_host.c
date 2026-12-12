/*--------------------------------------------------------------------------*/
/* rhessys_veg_host.c -- C host driver for the FATES vegetation backend     */
/*                                                                          */
/* ED/FATES design doc 9.4a-d, 12 (Phase 1). Plays the role of CLM's        */
/* clmfates_interfaceMod on the host side:                                  */
/*   veg_host_init   : every RHESSys patch becomes one FATES site; fixed    */
/*                     soil layers per site (soil adaptor geometry); the    */
/*                     backend allocates sites + boundary conditions.       */
/*   veg_host_daily  : called at the start of patch_daily_F; packs today's  */
/*                     soil state (soil adaptor) and daylight-mean          */
/*                     atmosphere/radiation into struct veg_bc, hands it to */
/*                     the backend and runs the FATES daily flux step       */
/*                     (Phase 2); checks the soil-adaptor mass balance.     */
/*   veg_host_transpiration : after the legacy canopy, before the patch     */
/*                     sums the soil-water demand: FATES transpiration =    */
/*                     RHESSys Penman-Monteith with the FATES canopy        */
/*                     conductance (as CLM computes transpiration from      */
/*                     FATES stomatal resistance). demog_flag 2: it         */
/*                     replaces the legacy strata transpiration demand.     */
/*   veg_host_daily_end : after the patch water balance; legacy vs FATES    */
/*                     comparison and diagnostics.                          */
/*   veg_host_finish : summary + backend cleanup.                           */
/* Sites: every patch with at least one vegetated (non NON_VEG) stratum     */
/* (water/reservoir patches are not FATES sites, as CLM uses only soil      */
/* columns). demog_flag 1 leaves RHESSys state untouched.                   */
/*                                                                          */
/* Diagnostics: one patch's daily boundary conditions are written to        */
/* <output prefix>_fates_bc.csv (patch from env RHESSYS_FATES_DIAG_PATCH,   */
/* default the first site).                                                 */
/*--------------------------------------------------------------------------*/
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include "rhessys.h"
#include "rhessys_veg.h"
#include "rhessys_soil_adaptor.h"
#include "phys_constants.h"	/* CEL_CN, LIG_CN (-demog_litter_direct) */

long	julday(struct date);
double	compute_saturation_vapor_pressure(double);
double	penman_monteith(int, double, double, double, double, double, double, int);

#define VH_NLEVSOIL	3	/* soil-adaptor layers (design doc 9.4d: start coarse) */
#define VH_NLEVDECOMP	1	/* RHESSys owns decomposition */
#define VH_EPAR		4.55	/* (umol/J) as EPAR in phys_constants.h (RHESSys PAR from Kdown) */
#define VH_TFRZ		273.15
#define VH_O2_FRAC	0.209	/* O2 mole fraction (CLM) */
#define VH_SNOW_ALB_VIS	0.85	/* ground albedo under snow, provisional (CLM-like) */
#define VH_SNOW_ALB_NIR	0.65
#define VH_MASS_TOL	1.0e-9	/* (m water) soil-adaptor mass-check tolerance */

struct site_map {
	struct patch_object	*patch;
	int			site;	/* 1-based FATES site index */
};

static struct site_map	*smap = NULL;
static int		nsites = 0;
static double		(*site_zi)[VEG_NLEV_MAX + 1] = NULL;
static struct veg_out	*site_out = NULL;	/* today's flux-step results per site */
static double		*site_tf = NULL;	/* today's FATES transpiration (m/day) */
static double		*site_tleg = NULL;	/* today's legacy transpiration demand (m/day) */
/* mode 3: N uptake granted by RHESSys (gN/m2/day) for the next FATES step, */
/* FATES N stock yesterday (kg/m2), legacy strata C+N fingerprint at start  */
static double		*site_nh4 = NULL, *site_no3 = NULL, *site_nprev = NULL, *site_legacy0 = NULL;
static double		tot_effc = 0.0, tot_effn = 0.0;
/* -demog_wood_resp: today's wood-decay respiration per site (kgC/m2: surface cel, lig;
   below-ground cel, lig), booked as litter heterotrophic respiration at end of day */
static double		(*site_wresp)[4] = NULL;
static double		cwd_frac[2] = {0.0, 0.0}, tot_wresp = 0.0, tot_wood = 0.0;
static double		command_line_wood_resp = 0.0;
/* management slash_resp (rhessys_fates_mgmt): slash CWD C still on site per site (kgC/m2) and its respired
   share; stump root reserves read from a restart (pushed to FATES after the driver file is read) */
static double		*site_slash = NULL, *site_slash_f = NULL, (*site_rsv)[64] = NULL, (*site_sroot)[82] = NULL;
static int		mgmt_host_on = 0, rsv_restored = 0, sroot_restored = 0;
static double		tot_slresp = 0.0, tot_slfrag = 0.0;
/* Phase 6: TEC disturbance events pending for the next FATES step, per site
   and leaf habit ([0] evergreen, [1] deciduous): removal (thin_harvest) and
   mortality (thin_remain / _fire_remain / _snags) fractions of above-ground C */
static double		(*ev_rem)[2] = NULL, (*ev_kill)[2] = NULL;
static int		(*ev_has)[2] = NULL;
static long		n_fire_events = 0, n_harvest_events = 0, n_thin_events = 0;
/* WMFire coupling (-demog 3 + -firespread): pending fire per site, applied next batch */
static double		(*wm_ev)[9] = NULL;	/* frac, burn, litter consumed, 6 severity params */
static long		n_wm_events = 0, n_wm_dropped = 0;
static double		wm_area_burned = 0.0;	/* sum over events of frac x patch area (m2) */
static double		resize_max = 0.0;	/* max |FATES patch_resize_err N| (kg/m2/day) */
static double		err_max = 0.0, res_err_max = 0.0;	/* FATES's own N balance error */
static double		tot_firec = 0.0, tot_firen = 0.0, tot_harvc = 0.0, tot_harvn = 0.0;
static double		tot_streamc = 0.0, tot_streamn = 0.0;	/* FATES leaf litter into streams (g/m2/day x area) */
/* -demog_litter_direct: FATES fine litter filed into RHESSys pools with the legacy rules */
static int		litter_direct = 0;
static int		host_rootcap = 0;	/* -demog_rootcap: FATES roots only in the RHESSys root zone */
static int		host_rootdyn = 0;	/* -demog_rootdyn: root depth from FATES root C (legacy equation) */
static int		host_ndiurnal = 1;	/* -demog_diurnal: daylight flux sub-steps */
static long		ld_nfall = 0, ld_nall = 0;	/* site-days whose labile N fell back to C-proportional */
static double		ld_c3 = 0.0, ld_c = 0.0;	/* C into shielded cellulose / all C filed (x area) */
static double		ld_cerr = 0.0, ld_nerr = 0.0;	/* max |filed - FATES litter flux| per site-day (g/m2/day) */
/* FATES fuel consumed in a fire: RHESSys's litter consumption fractions
   (litr1/2 100 %, litr4 71 %; compute_fire_effects) weighted by FATES leaf-
   litter chemistry (0.25 / 0.50 / 0.25 labile / cellulose / lignin) */
#define VH_FIRE_FUEL_BURN	(0.25 * 1.0 + 0.50 * 1.0 + 0.25 * 0.71)
static char		cohort_file[FILEPATH_LEN + 32] = "rhessys_fates_cohorts.csv";
static int		*site_pid = NULL;	/* RHESSys patch ID of each site (restart check) */
static int		*site_zid = NULL, *site_hid = NULL;	/* zone / hillslope ID (management targets) */
static int		*site_inv = NULL, inv_mapped = 0;	/* per-patch inventory index (map file) */
static char		inv_ctrl[FILEPATH_LEN + 32];
/* batch (world_daily_F pass 1): per site its patch/zone/basin, today's bc */
int			veg_zone_phase = 0;
static double		t_pack = 0.0, t_fates = 0.0;	/* wall seconds in the batch */
static double		sum_coh = 0.0, sum_pat = 0.0, n_batch_sd = 0.0;	/* cohorts, patches per site-day */
static double wall_now(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return(ts.tv_sec + 1.0e-9 * ts.tv_nsec);
}
static struct patch_object **site_patch = NULL;
static struct zone_object **site_zone = NULL;
static struct basin_object **site_basin = NULL;
static struct veg_bc	*site_bc = NULL;
static int		*site_nbad = NULL;
#define VH_HOST_MAGIC	"RHFHOST2"
/* FATES model day continues across restarts / spin-up segments */
static double		md_offset = 0.0, md_last = -1.0;
static double		tot_nfix = 0.0;	/* area-weighted FATES symbiotic N fixation (gN) */
static double		nb_max = 0.0, nb_sum = 0.0, leg_max = 0.0, tot_up = 0.0, tot_recv = 0.0,
			tot_litc = 0.0, tot_litn = 0.0, tot_area_days = 0.0;
static long		nb_n = 0, nb_big = 0;
static int		host_mode = 0;		/* demog_flag of this run */
static double		split_err_max = 0.0;
static double		nb_max_vs_fates = 0.0, nb_max_d = 0, nb_max_recv = 0, nb_max_lit = 0,
			nb_max_mbup = 0, nb_max_mbfrag = 0;
static int		nb_max_patch = -1;
static long		last_julday = -1;
static long		start_julday = 0;
static int		reference_date = 0;

/* diagnostics */
static FILE		*diag = NULL;
static struct patch_object *diag_patch = NULL;
/* cohort output (<prefix>_fates_cohorts.csv): which sites (1 = write) and when.
   RHESSYS_FATES_COHORTS = all | <patch ID>,<patch ID>,...  (default: the diagnostic patch)
   RHESSYS_FATES_COHORT_FREQ = semiannual (1 Jan + 1 Jul, default) | monthly | yearly (1 Jan) */
static char		*coh_on = NULL;
static int		coh_freq = 0;		/* 0 semiannual, 1 monthly, 2 yearly */
static double		max_resid = 0.0, sum_resid = 0.0;
static long		n_site_days = 0, n_bad_total = 0, n_resid_fail = 0;
static int		max_resid_patch = -1;
/* water balance (patch_daily_F's patch.water_balance), all sites */
static double		wb_max = 0, wb_sum = 0;
static long		wb_n = 0, wb_big = 0;
/* basin-mean daily comparison (area-weighted over sites) */
static FILE		*fbasin = NULL, *fflux = NULL;
/* daily N-competition diagnostic (mode 3): diag patch + area-weighted means over sites */
static FILE		*fncomp = NULL;
/* -demog_nmine: mined soil organic N granted today (gN/m2/day, handed to FATES tomorrow) and
   yearly diagnostics per site (g/m2/yr: demand, mined N, SOM C released) */
static double		*site_mine = NULL, *nm_dem_yr = NULL, *nm_n_yr = NULL, *nm_c_yr = NULL, *nm_som_n = NULL;
static double		nmine_rate = 0.0;
/* -demog_nforage: today's AM claim boost (kgN/m2/day) per site and the share of today's plant
   uptake it won (handed to FATES tomorrow); yearly sums (g/m2/yr) of the boost and the N won */
static double		*site_amboost = NULL, *site_amfrac = NULL, *nf_dem_yr = NULL, *nf_n_yr = NULL;
static int		nforage_on = 0;
/* -demog_nfun: root-zone mineral N available to plants (gN/m2, handed to FATES tomorrow as the N
   term of the FUN-style cost) and yearly sums per site (g/m2/yr): N to AM / ECM cohorts, N x cost
   AM / ECM (for N-weighted mean costs), C charged to NPP, mineral N x days */
static double		*site_navail = NULL, *nu_yr = NULL;
#define NU_NV 7
static int		nfun_on = 0;
static long		nfun_year = -1;
static FILE		*fnfun = NULL;
static int		nmine_on = 0;
static long		nmine_year = -1;
static FILE		*fnmine = NULL;
static struct date	nc_date;
static int		nc_calls = 0;
static double		nc_sum[12], nc_area = 0.0;
static long		bday = -1;
static struct date	bdate;
static double		b_area, b_gpp_f, b_gpp_l, b_tf, b_tleg, b_tact, b_lai_f, b_lai_l,
			b_btran, b_gc, b_sw, b_wbmax, b_bio, b_lit, b_fleaf, b_fcwd, b_rlit, b_rlitbg;
static long		b_n;
/* psi tracking: patch.psi vs the same call on the adaptor's rebuilt patch.S */
static double		trk_n = 0, trk_x = 0, trk_y = 0, trk_xx = 0, trk_yy = 0, trk_xy = 0;
static double		trk_absdiff = 0, trk_maxdiff = 0, trk_close = 0;
static struct date	max_resid_date;

static int find_site(struct patch_object *patch);

static int cmp_map(const void *a, const void *b)
{
	const struct patch_object *pa = ((const struct site_map *) a)->patch;
	const struct patch_object *pb = ((const struct site_map *) b)->patch;
	return((pa > pb) - (pa < pb));
}

/* a FATES site: at least one vegetated stratum (not NON_VEG) */
static int is_site(struct patch_object *patch)
{
	int i;
	for (i = 0; i < patch[0].num_canopy_strata; i++)
		if (patch[0].canopy_strata[i][0].defaults[0][0].epc.veg_type != NON_VEG)
			return(1);
	return(0);
}

/*--------------------------------------------------------------------------*/
/* Mode 2 (Phase 3b): the vegetated legacy strata take FATES's canopy        */
/* structure for today's RHESSys physics (radiation, interception,           */
/* aerodynamics, evaporation), after update_phenology (patch_daily_I) set    */
/* the legacy values. FATES LAI is split by leaf habit: evergreen strata get  */
/* the evergreen share, deciduous strata the rest (all to the other habit if */
/* a patch lacks one); within a habit LAI is per stratum cover. Sunlit share */
/* = FATES daylight laisun/(laisun+laisha). Heights = FATES canopy top, then */
/* the layers are re-sorted (canopy_stratum_daily_F finds the top layer by    */
/* height). Legacy carbon pools run on as an unused shadow (Phase 4).        */
/*--------------------------------------------------------------------------*/
void	sort_patch_layers(struct patch_object *, int *);

static void apply_structure(struct patch_object *patch, struct veg_out *o)
{
	int	i, rec = 0, habit;
	double	cov[2] = {0.0, 0.0}, lai_h[2], sai_h[2], fe, fsun, lai, sai;
	struct canopy_strata_object *st;

	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
			continue;
		habit = (st[0].defaults[0][0].epc.phenology_type == EVERGREEN) ? 0 : 1;
		cov[habit] += st[0].cover_fraction;
	}
	fe = o[0].lai_evg_frac;
	if (cov[0] <= ZERO) fe = 0.0;
	if (cov[1] <= ZERO) fe = 1.0;
	lai_h[0] = o[0].tlai * fe;  lai_h[1] = o[0].tlai * (1.0 - fe);
	sai_h[0] = o[0].tsai * fe;  sai_h[1] = o[0].tsai * (1.0 - fe);
	fsun = ((o[0].laisun + o[0].laisha) > ZERO) ? o[0].laisun / (o[0].laisun + o[0].laisha) : 0.0;

	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
			continue;
		habit = (st[0].defaults[0][0].epc.phenology_type == EVERGREEN) ? 0 : 1;
		if (cov[habit] <= ZERO)
			continue;
		lai = lai_h[habit] / cov[habit];
		sai = sai_h[habit] / cov[habit];
		st[0].epv.proj_lai = lai;
		st[0].epv.all_lai = lai * st[0].defaults[0][0].epc.lai_ratio;
		st[0].epv.proj_lai_sunlit = fsun * lai;
		st[0].epv.proj_lai_shade = lai - st[0].epv.proj_lai_sunlit;
		if (st[0].defaults[0][0].epc.veg_type == TREE) {
			st[0].epv.proj_pai = lai + sai;
			st[0].epv.all_pai = st[0].epv.all_lai + sai;
		}
		else {
			st[0].epv.proj_pai = lai;
			st[0].epv.all_pai = st[0].epv.all_lai;
		}
		st[0].epv.height = o[0].htop;
	}
	sort_patch_layers(patch, &rec);
	/*------------------------------------------------------------------*/
	/* -demog_rootdyn (2026-12-10, user: "Copy legacy exactly"): each    */
	/* vegetated stratum's root depth from legacy update_rooting_depth     */
	/* (Arora & Boer eqn 11) with the FATES site root C (kgC/m2: fine root */
	/* + belowground sapwood and structure of all cohorts) in place of     */
	/* frootc + live_crootc + dead_crootc: TREE 3 (2 rootc / stem_density) */
	/* ^root_growth_direction / root_distrib_parm, others without the stem */
	/* density; capped at epc.max_root_depth and effective soil depth      */
	/* - 0.0001, floored at 0; not updated when rootc <= 0, as legacy.     */
	/* patch_daily_I / _F take the patch depth as the strata maximum and   */
	/* move rz <-> unsat water as roots grow or die back (legacy code); the */
	/* N access fraction and -demog_rootcap follow.                        */
	/*------------------------------------------------------------------*/
	if (host_rootdyn && (o[0].rootc_m2 > ZERO)) {
		double d;
		for (i = 0; i < patch[0].num_canopy_strata; i++) {
			st = patch[0].canopy_strata[i];
			if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
				continue;
			if (st[0].defaults[0][0].epc.veg_type == TREE)
				d = 3.0 * pow(2.0 * o[0].rootc_m2 / st[0].cs.stem_density,
					st[0].defaults[0][0].epc.root_growth_direction) / st[0].defaults[0][0].epc.root_distrib_parm;
			else
				d = 3.0 * pow(2.0 * o[0].rootc_m2,
					st[0].defaults[0][0].epc.root_growth_direction) / st[0].defaults[0][0].epc.root_distrib_parm;
			d = min(d, st[0].defaults[0][0].epc.max_root_depth);
			d = min(d, patch[0].soil_defaults[0][0].effective_soil_depth - 0.0001);
			st[0].rootzone.depth = max(d, 0.0);
		}
	}
}

/*--------------------------------------------------------------------------*/
/* Mode 3 (Phase 4): FATES litter (labile / cellulose / lignin, already      */
/* fragmented from FATES CWD and leaf/root litter) goes to RHESSys litter    */
/* pools litr1 / litr2 / litr4 (g -> kg); RHESSys decomposition takes it     */
/* from there. Budget: FATES total N change must equal N uptake received    */
/* minus litter N sent to RHESSys (FATES has no other N exits with fire and  */
/* land use off); the interface itself is checked by comparing the uptake    */
/* handed to FATES with the uptake it distributed to cohorts.                */
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/* -demog_litter_direct: file one source of today's FATES litter (g/m2/day,  */
/* c and n by class: labile, cellulose, lignin) into RHESSys pools with the  */
/* legacy rules. Cellulose is split into unshielded (litr2) and shielded     */
/* (litr3) by the lignin:cellulose ratio as construct_stratum_defaults does  */
/* for leaf / fine-root / dead-wood litter. Fines (leaves, seeds, fine       */
/* roots): cellulose N at CEL_CN, lignin N at LIG_CN, the rest to labile, as */
/* compute_leaf_litfall / compute_froot_litfall; if FATES litter has too     */
/* little N for that, N goes in proportion to C (counted in ld_nfall). Wood: */
/* N in proportion to C, as compute_cwd_decay. Total C and N are FATES's.    */
/*--------------------------------------------------------------------------*/
static double shielded_share(double lig, double cel)
{
	double r;
	if (cel <= 0.0)
		return(0.0);
	r = lig / cel;
	if (r < 0.45)
		return(0.0);
	if (r < 0.7)
		return((r - 0.45) * 3.2);
	return(0.8);
}

static void file_litter(const double *c, const double *n, int fines, double *pc[4], double *pn[4])
{
	double	cc[4], nn[4], ctot, ntot, f;
	int	k;
	f = shielded_share(c[2], c[1]);
	cc[0] = c[0]; cc[1] = c[1] * (1.0 - f); cc[2] = c[1] * f; cc[3] = c[2];
	ctot = cc[0] + cc[1] + cc[2] + cc[3];
	ntot = n[0] + n[1] + n[2];
	if (ctot <= 0.0)
		return;
	if (fines) {
		nn[1] = cc[1] / CEL_CN; nn[2] = cc[2] / CEL_CN; nn[3] = cc[3] / LIG_CN;
		nn[0] = ntot - nn[1] - nn[2] - nn[3];
		ld_nall++;
		if (nn[0] < 0.0) {
			ld_nfall++;
			for (k = 0; k < 4; k++) nn[k] = ntot * cc[k] / ctot;
		}
	}
	else
		for (k = 0; k < 4; k++) nn[k] = ntot * cc[k] / ctot;
	for (k = 0; k < 4; k++) {
		*pc[k] += cc[k] / 1000.0;
		*pn[k] += nn[k] / 1000.0;
	}
}

/* slash_resp: add the slash today's removals put into FATES CWD, return the respired share of today's
   CWD fragments (slash share of the site's CWD x slash_resp) and take the slash part of the fragments
   (frag, kgC/m2) off the tracker. All wood N still enters RHESSys litter (Mattson et al. 1987: decaying
   slash keeps its N). */
static double slash_share(int site, double frag)
{
	double v[3], sh;
	if (!mgmt_host_on)
		return(0.0);
	veg_mgmt_slash(&site, v);
	if (v[0] > 0.0) {
		site_slash[site - 1] += v[0];
		site_slash_f[site - 1] = v[1];
	}
	if ((site_slash[site - 1] <= 0.0) || (v[2] <= 0.0) || (frag <= 0.0))
		return(0.0);
	sh = min(1.0, site_slash[site - 1] / v[2]);
	site_slash[site - 1] -= sh * frag;
	if (site_slash[site - 1] < 1.0e-12)
		site_slash[site - 1] = 0.0;
	return(site_slash_f[site - 1] * sh * (1.0 - command_line_wood_resp));
}

static void fates_litter_and_budget(struct patch_object *patch, int site, double given)
{
	double	litn, res, res2, exp_n = 0.0;
	struct veg_out *o = &site_out[site - 1];

	/* surface fragments (leaves, above-ground CWD, seeds) -> forest-floor
	   litter; fine roots + below-ground CWD -> RHESSys below-ground litter
	   (decomposed by update_decomp_root) */
	if (litter_direct) {
		/* -demog_litter_direct: by source with the legacy rules (see file_litter) */
		double v[30], c[3], n[3];
		double *sc[4] = { &patch[0].litter_cs.litr1c, &patch[0].litter_cs.litr2c,
				  &patch[0].litter_cs.litr3c, &patch[0].litter_cs.litr4c };
		double *sn[4] = { &patch[0].litter_ns.litr1n, &patch[0].litter_ns.litr2n,
				  &patch[0].litter_ns.litr3n, &patch[0].litter_ns.litr4n };
		double *bc[4] = { &patch[0].litter_cs.litr1c_bg, &patch[0].litter_cs.litr2c_bg,
				  &patch[0].litter_cs.litr3c_bg, &patch[0].litter_cs.litr4c_bg };
		double *bn[4] = { &patch[0].litter_ns.litr1n_bg, &patch[0].litter_ns.litr2n_bg,
				  &patch[0].litter_ns.litr3n_bg, &patch[0].litter_ns.litr4n_bg };
		double l3 = patch[0].litter_cs.litr3c + patch[0].litter_cs.litr3c_bg;
		int k;
		veg_litter_dcmp(&site, v);
		{	/* closure: the per-source split must add up to FATES's merged litter flux */
			double fc = 0.0, fn = 0.0;
			for (k = 0; k < 15; k++) { fc += v[k]; fn += v[15 + k]; }
			ld_cerr = max(ld_cerr, fabs(fc - (o[0].lit_c_lab + o[0].lit_c_cel + o[0].lit_c_lig)));
			ld_nerr = max(ld_nerr, fabs(fn - (o[0].lit_n_lab + o[0].lit_n_cel + o[0].lit_n_lig)));
		}
#define LD(cls, src, el) v[(cls) + 3 * (src) + 15 * (el)]
		for (k = 0; k < 3; k++) {			/* leaves + seeds: surface fines */
			c[k] = LD(k, 0, 0) + LD(k, 1, 0);
			n[k] = LD(k, 0, 1) + LD(k, 1, 1);
		}
		file_litter(c, n, 1, sc, sn);
		{	/* slash_resp: respired share of today's CWD fragments (C only) */
			double fr = 0.0, fs, r;
			for (k = 0; k < 3; k++) fr += LD(k, 2, 0) + LD(k, 4, 0);
			fs = slash_share(site, fr / 1000.0);
			for (k = 0; k < 3; k++) { c[k] = LD(k, 2, 0); n[k] = LD(k, 2, 1); }	/* AG CWD */
			for (k = 0, r = 0.0; k < 3; k++) { r += fs * c[k]; c[k] *= 1.0 - fs; }
			site_wresp[site - 1][0] += r / 1000.0;
			tot_slresp += patch[0].area * r / 1000.0;
			file_litter(c, n, 0, sc, sn);
			for (k = 0; k < 3; k++) { c[k] = LD(k, 3, 0); n[k] = LD(k, 3, 1); }	/* fine roots */
			file_litter(c, n, 1, bc, bn);
			for (k = 0; k < 3; k++) { c[k] = LD(k, 4, 0); n[k] = LD(k, 4, 1); }	/* BG CWD */
			for (k = 0, r = 0.0; k < 3; k++) { r += fs * c[k]; c[k] *= 1.0 - fs; }
			site_wresp[site - 1][2] += r / 1000.0;
			tot_slresp += patch[0].area * r / 1000.0;
			if (fs > 0.0) tot_slfrag += patch[0].area * fr / 1000.0;
			file_litter(c, n, 0, bc, bn);
		}
#undef LD
		ld_c3 += patch[0].area * (patch[0].litter_cs.litr3c + patch[0].litter_cs.litr3c_bg - l3) * 1000.0;
		ld_c += patch[0].area * (o[0].lit_c_lab + o[0].lit_c_cel + o[0].lit_c_lig);
	}
	else {
	patch[0].litter_cs.litr1c += o[0].ls_c_lab / 1000.0;
	patch[0].litter_cs.litr2c += o[0].ls_c_cel / 1000.0;
	patch[0].litter_cs.litr4c += o[0].ls_c_lig / 1000.0;
	patch[0].litter_ns.litr1n += o[0].ls_n_lab / 1000.0;
	patch[0].litter_ns.litr2n += o[0].ls_n_cel / 1000.0;
	patch[0].litter_ns.litr4n += o[0].ls_n_lig / 1000.0;
	patch[0].litter_cs.litr1c_bg += o[0].lb_c_lab / 1000.0;
	patch[0].litter_cs.litr2c_bg += o[0].lb_c_cel / 1000.0;
	patch[0].litter_cs.litr4c_bg += o[0].lb_c_lig / 1000.0;
	patch[0].litter_ns.litr1n_bg += o[0].lb_n_lab / 1000.0;
	patch[0].litter_ns.litr2n_bg += o[0].lb_n_cel / 1000.0;
	patch[0].litter_ns.litr4n_bg += o[0].lb_n_lig / 1000.0;
	}
	split_err_max = max(split_err_max, o[0].lit_split_err);
	if ((command_line_wood_resp > 0.0) || (mgmt_host_on && !litter_direct)) {
		/* wood decay (-demog_wood_resp): fungi respire this fraction of the C of today's
		   CWD fragments (above + below ground) instead of it entering RHESSys's cellulose /
		   lignin litter; all the wood N still enters, so the litter that does is N-richer.
		   Without -demog_litter_direct the management slash_resp share is taken here too. */
		double src[10], x[4], *w = site_wresp[site - 1], f = command_line_wood_resp;
		veg_litter_src(&site, src);		/* gC/m2/day; [2] AG CWD, [4] BG CWD */
		if (!litter_direct) {
			double fs = slash_share(site, (src[2] + src[4]) / 1000.0);
			if (fs > 0.0) tot_slfrag += patch[0].area * (src[2] + src[4]) / 1000.0;
			tot_slresp += patch[0].area * fs * (src[2] + src[4]) / 1000.0;
			f += fs;
		}
		x[0] = f * src[2] * cwd_frac[0] / 1000.0;
		x[1] = f * src[2] * cwd_frac[1] / 1000.0;
		x[2] = f * src[4] * cwd_frac[0] / 1000.0;
		x[3] = f * src[4] * cwd_frac[1] / 1000.0;
		patch[0].litter_cs.litr2c -= x[0];
		patch[0].litter_cs.litr4c -= x[1];
		patch[0].litter_cs.litr2c_bg -= x[2];
		patch[0].litter_cs.litr4c_bg -= x[3];
		w[0] += x[0]; w[1] += x[1]; w[2] += x[2]; w[3] += x[3];
		if (command_line_wood_resp > 0.0) {
			tot_wresp += patch[0].area * (x[0] + x[1] + x[2] + x[3]) * command_line_wood_resp / f;
			tot_wood += patch[0].area * (src[2] + src[4]) / 1000.0;
		}
	}
	/* root efflux -> below-ground labile litter, where FATES meant to put it */
	patch[0].litter_cs.litr1c_bg += o[0].efflux_c / 1000.0;
	patch[0].litter_ns.litr1n_bg += o[0].efflux_n / 1000.0;
	tot_effc += patch[0].area * o[0].efflux_c;
	tot_effn += patch[0].area * o[0].efflux_n;
	/* stream-side patches: FATES leaf litter that fell into the channel today
	   (taken out of FATES before its litter pools) -> stream POC/PON, as the
	   legacy leaf litterfall in canopy_stratum_daily_I */
	{
		double lx[4];
		veg_leaf_export(&site, lx);			/* g/m2/day: C, N, labile C, labile N */
		patch[0].streamflow_POC += lx[0] / 1000.0;
		patch[0].streamflow_PON += lx[1] / 1000.0;
		patch[0].streamflow_POC_labile += lx[2] / 1000.0;
		patch[0].streamflow_PON_labile += lx[3] / 1000.0;
		exp_n = lx[1];
		tot_streamc += patch[0].area * lx[0];
		tot_streamn += patch[0].area * lx[1];
	}
	litn = o[0].lit_n_lab + o[0].lit_n_cel + o[0].lit_n_lig + o[0].efflux_n;
	tot_firec += patch[0].area * o[0].fire_c;
	tot_firen += patch[0].area * o[0].fire_n;
	tot_harvc += patch[0].area * o[0].harvest_c;
	tot_harvn += patch[0].area * o[0].harvest_n;
	tot_litc += patch[0].area * (o[0].lit_c_lab + o[0].lit_c_cel + o[0].lit_c_lig);
	tot_litn += patch[0].area * litn;
	tot_up += patch[0].area * given;
	tot_recv += patch[0].area * o[0].n_uptake_recv;
	tot_nfix += patch[0].area * o[0].n_fix;
	patch[0].ndf.nfix_to_sminn = o[0].n_fix / 1000.0;	/* report FATES fixation as the patch's N fixation */
	tot_area_days += patch[0].area;
	if (site_nprev[site - 1] >= 0.0) {
		/* FATES N change = uptake received + symbiotic fixation - (litter + efflux) N sent
		   - N burned - N exported in harvested wood - leaf N into the stream */
		res = (o[0].n_stock - site_nprev[site - 1])
			- (o[0].n_uptake_recv + o[0].n_fix - litn - o[0].fire_n - o[0].harvest_n - exp_n) / 1000.0
			- o[0].mb_n_other;	/* FATES-internal terms (seeds, patch resizing, ...) */
		resize_max = max(resize_max, fabs(o[0].mb_n_resize));
		err_max = max(err_max, fabs(o[0].mb_n_err));
		res_err_max = max(res_err_max, fabs(res + o[0].mb_n_err));
		/* same change against FATES's own daily record (root uptake, fragmentation) */
		res2 = (o[0].n_stock - site_nprev[site - 1]) - (o[0].mb_n_uptake - o[0].mb_n_frag);
		nb_sum += fabs(res);
		nb_n++;
		if (fabs(res) > 1.0e-9)
			nb_big++;
		nb_max_vs_fates = max(nb_max_vs_fates, fabs(res2));
		if (fabs(res) > nb_max) {
			nb_max = fabs(res);
			nb_max_patch = patch[0].ID;
			nb_max_d = (o[0].n_stock - site_nprev[site - 1]) * 1000.0;
			nb_max_recv = o[0].n_uptake_recv;
			nb_max_lit = litn;
			nb_max_mbup = o[0].mb_n_uptake * 1000.0;
			nb_max_mbfrag = o[0].mb_n_frag * 1000.0;
		}
	}
	site_nprev[site - 1] = o[0].n_stock;
}

/*--------------------------------------------------------------------------*/
/* What RHESSys sees of the FATES forest floor. FATES keeps dead leaves in   */
/* its own pool until they fragment (fates_frag_maxdecomp, ~1/yr for leaves) */
/* so in mode 3 RHESSys's litr1-4 alone would miss them. Above-ground CWD is */
/* not added: legacy RHESSys also kept dead wood out of litr1-4 (stratum     */
/* cwdc) until it fragmented, so cover_litter_a / sediment_transport_litter_b */
/* keep their calibrated meaning.                                           */
/*--------------------------------------------------------------------------*/
double veg_host_surface_litter_c(struct patch_object *patch)
{
	int site;
	if (host_mode != 3)
		return(0.0);
	site = find_site(patch);
	return((site > 0) ? max(site_out[site - 1].leaf_litter_c, 0.0) : 0.0);
}

/* mode 3: litter interception/depth from RHESSys litter + FATES dead leaves,
   same formula as update_litter_interception_capacity */
void veg_host_litter_interception(struct patch_object *patch)
{
	double extra, total;
	extra = veg_host_surface_litter_c(patch);
	if (extra <= 0.0)
		return;
	total = patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c
		+ patch[0].litter_cs.litr3c + patch[0].litter_cs.litr4c + extra;
	patch[0].litter.rain_capacity = max(total * patch[0].litter.moist_coef
		* patch[0].litter.cover_fraction, 0.0);
	patch[0].litter.proj_pai = 1.0 * patch[0].litter.cover_fraction;
	patch[0].litter.depth = total / patch[0].litter.density;
}

/* legacy plant C + N of a patch's vegetated strata (must stay constant in mode 3) */
static double legacy_plant_cn(struct patch_object *patch)
{
	int	i;
	double	t = 0.0;
	struct canopy_strata_object *st;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
			continue;
		t += st[0].cs.leafc + st[0].cs.frootc + st[0].cs.live_stemc + st[0].cs.dead_stemc
			+ st[0].cs.live_crootc + st[0].cs.dead_crootc + st[0].cs.cpool
			+ st[0].ns.leafn + st[0].ns.frootn + st[0].ns.live_stemn + st[0].ns.dead_stemn
			+ st[0].ns.live_crootn + st[0].ns.dead_crootn + st[0].ns.npool
			+ st[0].cs.mr_deficit + st[0].cs.availc;
	}
	return(t);
}

/*--------------------------------------------------------------------------*/
/* Mode 3, before resolve_sminn_competition: the patch's plant N demand is   */
/* the FATES RD capacity (replaces the legacy strata sum).                    */
/*--------------------------------------------------------------------------*/
void veg_host_ndemand(struct patch_object *patch, struct command_line_object *command_line)
{
	int site;
	if (command_line[0].demog_flag != 3)
		return;
	site = find_site(patch);
	if (site == 0)
		return;
	patch[0].ndf.plant_potential_ndemand = site_out[site - 1].ncap / 1000.0;	/* kgN/m2/day */
	/* -demog_nforage: AM foraging strengthens the plant claim by excess C / cost, scaled by
	   the root-zone mineral N supply over the total demand (plant claim + microbial
	   immobilization), capped at 1: the effective cost per g N rises as mineral N gets
	   scarce (FUN-style active uptake), so foraging pays where mineral N is plentiful */
	if (nforage_on) {
		double perc, avail, dem, scale;
		perc = (1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].rootzone.depth)) /
			(1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].soil_defaults[0][0].active_zone_z));
		perc = min(perc, 1.0);
		if (patch[0].rootzone.depth > ZERO) perc = max(0.1, perc);
		avail = perc * max(patch[0].soil_ns.sminn + patch[0].soil_ns.nitrate + patch[0].ndf.mineralized, 0.0);
		dem = patch[0].ndf.plant_potential_ndemand + max(patch[0].ndf.potential_immob, 0.0);
		scale = (dem > ZERO) ? min(1.0, avail / dem) : 1.0;
		site_amboost[site - 1] = scale * max(site_out[site - 1].n_am_demand, 0.0) / 1000.0;
		patch[0].ndf.plant_potential_ndemand += site_amboost[site - 1];
		nf_dem_yr[site - 1] += 1000.0 * site_amboost[site - 1];
	}
}

/*--------------------------------------------------------------------------*/
/* Mode 3, after resolve_sminn_competition (legacy strata growth skipped):  */
/* the plant uptake RHESSys allows is debited from the soil by update_decomp */
/* (via ndf.sminn_to_npool, nitrate first) and handed to FATES tomorrow.     */
/*--------------------------------------------------------------------------*/
void veg_host_nuptake(struct patch_object *patch, struct command_line_object *command_line)
{
	int site;
	double u, no3;
	if (command_line[0].demog_flag != 3)
		return;
	site = find_site(patch);
	if (site == 0)
		return;
	u = max(patch[0].ndf.plant_avail_uptake, 0.0);			/* kgN/m2/day */
	if (fncomp != NULL) {
		double v[12], perc;
		int k;
		perc = (1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].rootzone.depth)) /
			(1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].soil_defaults[0][0].active_zone_z));
		perc = min(perc, 1.0);
		if (patch[0].rootzone.depth > ZERO) perc = max(0.1, perc);
		v[0] = patch[0].soil_ns.sminn; v[1] = patch[0].soil_ns.nitrate; v[2] = patch[0].ndf.mineralized;
		v[3] = patch[0].ndf.potential_immob; v[4] = patch[0].ndf.plant_potential_ndemand;
		v[5] = patch[0].rootzone.depth; v[6] = perc;
		v[7] = perc * max(v[0] + v[1] + v[2], 0.0); v[8] = u;
		v[9] = patch[0].soil_ns.fract_potential_immob; v[10] = patch[0].soil_ns.nlimit;
		v[11] = patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c + patch[0].litter_cs.litr3c
			+ patch[0].litter_cs.litr4c;
		if (patch == diag_patch)
			fprintf(fncomp, "%ld,%ld,%ld,patch%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.4f,%.4f,%.6e,%.6e,%.4f,%.0f,%.5f\n",
				nc_date.year, nc_date.month, nc_date.day, patch[0].ID, v[0], v[1], v[2], v[3], v[4],
				v[5], v[6], v[7], v[8], v[9], v[10], v[11]);
		for (k = 0; k < 12; k++) nc_sum[k] += patch[0].area * v[k];
		nc_area += patch[0].area;
		if (++nc_calls == nsites) {
			fprintf(fncomp, "%ld,%ld,%ld,basin_mean,%.6e,%.6e,%.6e,%.6e,%.6e,%.4f,%.4f,%.6e,%.6e,%.4f,%.3f,%.5f\n",
				nc_date.year, nc_date.month, nc_date.day, nc_sum[0]/nc_area, nc_sum[1]/nc_area,
				nc_sum[2]/nc_area, nc_sum[3]/nc_area, nc_sum[4]/nc_area, nc_sum[5]/nc_area,
				nc_sum[6]/nc_area, nc_sum[7]/nc_area, nc_sum[8]/nc_area, nc_sum[9]/nc_area,
				nc_sum[10]/nc_area, nc_sum[11]/nc_area);
			for (k = 0; k < 12; k++) nc_sum[k] = 0.0;
			nc_area = 0.0; nc_calls = 0;
		}
	}
	patch[0].ndf.sminn_to_npool = u;
	/* -demog_nfun: root-zone mineral N (same access fraction as resolve_sminn_competition) */
	if (nfun_on) {
		double perc;
		perc = (1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].rootzone.depth)) /
			(1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].soil_defaults[0][0].active_zone_z));
		perc = min(perc, 1.0);
		if (patch[0].rootzone.depth > ZERO) perc = max(0.1, perc);
		site_navail[site - 1] = 1000.0 * perc * max(patch[0].soil_ns.sminn + patch[0].soil_ns.nitrate
			+ patch[0].ndf.mineralized, 0.0);
	}
	no3 = min(max(patch[0].soil_ns.nitrate, 0.0), u);
	site_no3[site - 1] = 1000.0 * no3;
	site_nh4[site - 1] = 1000.0 * (u - no3);
	/* -demog_nforage: the boost's share of the claim is its share of what plants got */
	if (nforage_on) {
		double claim = patch[0].ndf.plant_potential_ndemand;
		site_amfrac[site - 1] = (claim > ZERO) ? min(1.0, max(site_amboost[site - 1], 0.0) / claim) : 0.0;
		nf_n_yr[site - 1] += 1000.0 * u * site_amfrac[site - 1];
	}
	/* -demog_nmine: mining PFTs spend excess C (FATES excess respiration / cost) on soil organic
	   N. SOM is decomposed in place: the same share of every soil pool's C and N is removed (pool
	   C:N kept), the N goes to FATES tomorrow, the C is respired (added to the pools' cumulative
	   heterotrophic-respiration sinks). At most nmine_rate of the soil organic N per year. */
	site_mine[site - 1] = 0.0;
	if (nmine_on) {
		struct soil_n_object *ns = &(patch[0].soil_ns);
		struct soil_c_object *cs = &(patch[0].soil_cs);
		double ntot, want, f, dc;
		ntot = max(ns->soil1n, 0.0) + max(ns->soil2n, 0.0) + max(ns->soil3n, 0.0) + max(ns->soil4n, 0.0);
		want = max(site_out[site - 1].n_mine_demand, 0.0) / 1000.0;		/* kgN/m2/day */
		nm_dem_yr[site - 1] += want * 1000.0;
		nm_som_n[site - 1] = ntot * 1000.0;
		if ((want > 0.0) && (ntot > ZERO) && (ns->soil1n >= 0.0) && (ns->soil2n >= 0.0)
		    && (ns->soil3n >= 0.0) && (ns->soil4n >= 0.0)) {
			f = min(want / ntot, nmine_rate / 365.0);
			dc = f * (cs->soil1c + cs->soil2c + cs->soil3c + cs->soil4c);
			cs->soil1c_hr_snk += f * cs->soil1c; cs->soil1c -= f * cs->soil1c;
			cs->soil2c_hr_snk += f * cs->soil2c; cs->soil2c -= f * cs->soil2c;
			cs->soil3c_hr_snk += f * cs->soil3c; cs->soil3c -= f * cs->soil3c;
			cs->soil4c_hr_snk += f * cs->soil4c; cs->soil4c -= f * cs->soil4c;
			ns->soil1n -= f * ns->soil1n; ns->soil2n -= f * ns->soil2n;
			ns->soil3n -= f * ns->soil3n; ns->soil4n -= f * ns->soil4n;
			site_mine[site - 1] = 1000.0 * f * ntot;
			nm_n_yr[site - 1] += 1000.0 * f * ntot;
			nm_c_yr[site - 1] += 1000.0 * dc;
		}
	}
}

/*--------------------------------------------------------------------------*/
/* -demog_nneed (mode 3): plant-priority N competition. Same pools and root- */
/* zone access as resolve_sminn_competition, but plants first take their    */
/* potential growth N need (FATES cohorts: potential C gain x tissue N:C)   */
/* from the root-zone mineral N; the rest of their RD claim then competes   */
/* with immobilization in proportion to demand, exactly as there. Keeps     */
/* young / regrowing stands from being starved by slash immobilization      */
/* (their root-capacity claim is tiny), while capacity-limited mature       */
/* stands change little.                                                    */
/*--------------------------------------------------------------------------*/
static long nn_days = 0;
static double nn_prio_sum = 0.0, nn_up_sum = 0.0;
/* -demog_ncomp tallies (site-days, kgN/m2 summed over site-days) */
static long nc_days = 0, nc_lim_days = 0;
static double nc_bid_sum = 0.0, nc_claim_sum = 0.0, nc_share_sum = 0.0, nc_up_sum = 0.0, nc_held_sum = 0.0, nc_immob_sum = 0.0, nc_pimmob_sum = 0.0;
int veg_host_sminn_competition(struct patch_object *patch, struct command_line_object *command_line)
{
	int site;
	double need, claim, sum_avail, perc, avail_p, prio, rem, avail2, sumd, immob_in, up2, act_immob;
	struct ndayflux_patch_struct *ndf = &(patch[0].ndf);
	struct soil_n_object *ns = &(patch[0].soil_ns);
	/*----------------------------------------------------------------------*/
	/* -demog_ncomp <mult> (mode 3; user 2026-11-17): competition-only plant */
	/* N demand. Same pools, root-zone access and proportional split as     */
	/* resolve_sminn_competition, but the plants' weight in the split is    */
	/* mult x the FATES claim (legacy plants bid ~3x what they take). Plants */
	/* take at most their real claim; the rest of their share is NOT given  */
	/* to the microbes and stays in the soil mineral pools. Immobilization  */
	/* (fract_potential_immob) is limited as in RHESSys, so decomposition is */
	/* N-limited as in legacy.                                              */
	/*----------------------------------------------------------------------*/
	/* -demog_ncomp_need <mult> (2026-11-18, user: test option 1 as the legacy comparison): the plants' weight is mult x the
	   potential growth N need (potential C gain x production-weighted tissue N:C, as legacy's plant_potential_ndemand)
	   instead of a multiple of the root-capacity claim; uptake still <= claim */
	if ((host_mode == 3) && !command_line[0].demog_nneed && ((command_line[0].demog_ncomp > 1.0) || (command_line[0].demog_ncomp_need > 0.0))) {
		double comp, share, up;
		site = find_site(patch);
		if (site == 0)
			return(0);
		claim = max(ndf->plant_potential_ndemand, 0.0);
		if (command_line[0].demog_ncomp_need > 0.0) {
			need = -1.0;
			veg_site_nneed(&site, &need);		/* kgN/m2/day, production-weighted */
			comp = command_line[0].demog_ncomp_need * max(need, 0.0);
			nc_bid_sum += comp;
		}
		else
			comp = command_line[0].demog_ncomp * claim;
		sum_avail = max(ns->sminn + ns->nitrate + ndf->mineralized, 0.0);
		perc = (1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].rootzone.depth)) /
			(1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].soil_defaults[0][0].active_zone_z));
		perc = min(perc, 1.0);
		if (patch[0].rootzone.depth > ZERO)
			perc = max(0.1, perc);
		avail_p = perc * sum_avail;
		sumd = comp + ndf->potential_immob;
		nc_days++; nc_claim_sum += claim; nc_pimmob_sum += max(ndf->potential_immob, 0.0);
		if ((sumd <= ZERO) || (sumd <= avail_p)) {
			ns->nlimit = 0;
			ns->fract_potential_immob = 1.0;
			ns->fract_potential_uptake = 1.0;
			ndf->plant_avail_uptake = claim;
			nc_share_sum += claim; nc_up_sum += claim; nc_immob_sum += max(ndf->potential_immob, 0.0);
		}
		else {
			ns->nlimit = 1;
			immob_in = avail_p * ndf->potential_immob / sumd;
			share = avail_p - immob_in;
			up = max(0.0, min(claim, share));
			if (ndf->potential_immob == 0)
				ns->fract_potential_immob = 0.0;
			else {
				act_immob = immob_in + sum_avail - avail_p;
				ns->fract_potential_immob = min(1.0, act_immob / ndf->potential_immob);
			}
			ndf->plant_avail_uptake = up;
			ns->fract_potential_uptake = (claim > 0.0) ? up / claim : 0.0;
			nc_lim_days++; nc_share_sum += share; nc_up_sum += up; nc_held_sum += max(share - up, 0.0);
			nc_immob_sum += max(ns->fract_potential_immob * ndf->potential_immob, 0.0);
		}
		return(1);
	}
	if ((host_mode != 3) || !command_line[0].demog_nneed)
		return(0);
	site = find_site(patch);
	if (site == 0)
		return(0);
	need = 0.0;
	veg_site_nneed(&site, &need);				/* kgN/m2/day */
	need = max(need, 0.0);
	claim = max(ndf->plant_potential_ndemand, need);	/* RD claim, kgN/m2/day */
	sum_avail = max(ns->sminn + ns->nitrate + ndf->mineralized, 0.0);
	perc = (1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].rootzone.depth)) /
		(1.0 - exp(-patch[0].soil_defaults[0][0].N_decay_rate * patch[0].soil_defaults[0][0].active_zone_z));
	perc = min(perc, 1.0);
	if (patch[0].rootzone.depth > ZERO)
		perc = max(0.1, perc);
	avail_p = perc * sum_avail;
	prio = min(need, avail_p);				/* plants first: growth need */
	rem = max(claim - prio, 0.0);
	avail2 = avail_p - prio;
	sumd = rem + ndf->potential_immob;
	ndf->plant_potential_ndemand = prio + rem;
	if (sumd <= avail2) {
		ns->nlimit = 0;
		ns->fract_potential_immob = 1.0;
		ns->fract_potential_uptake = 1.0;
		ndf->plant_avail_uptake = prio + rem;
	}
	else {
		ns->nlimit = 1;
		immob_in = (sumd > 0.0) ? avail2 * ndf->potential_immob / sumd : 0.0;
		up2 = avail2 - immob_in;
		if (ndf->potential_immob == 0)
			ns->fract_potential_immob = 0.0;
		else {
			act_immob = immob_in + sum_avail - avail_p;
			ns->fract_potential_immob = min(1.0, act_immob / ndf->potential_immob);
		}
		ndf->plant_avail_uptake = prio + up2;
		ns->fract_potential_uptake = (prio + rem > 0.0) ? ndf->plant_avail_uptake / (prio + rem) : 0.0;
	}
	nn_days++; nn_prio_sum += prio; nn_up_sum += ndf->plant_avail_uptake;
	return(1);
}

int veg_host_litter_src(struct patch_object *patch, double *v)
{
	int site, k;
	for (k = 0; k < 10; k++) v[k] = 0.0;
	if (host_mode != 3) return(0);
	site = find_site(patch);
	if (site == 0) return(0);
	veg_litter_src(&site, v);
	return(1);
}

/* the tallest vegetated stratum (aerodynamics + longwave of the canopy) */
static struct canopy_strata_object *overstory(struct patch_object *patch)
{
	int i;
	struct canopy_strata_object *top = NULL, *st;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
			continue;
		if ((top == NULL) || (st[0].epv.height > top[0].epv.height))
			top = st;
	}
	return(top);
}

static int find_site(struct patch_object *patch)
{
	struct site_map key, *hit;
	if (smap == NULL)
		return(0);
	key.patch = patch;
	hit = bsearch(&key, smap, nsites, sizeof(struct site_map), cmp_map);
	return(hit ? hit->site : 0);
}

static void adaptor_inputs(struct patch_object *patch,
			   struct soil_adaptor_params *par,
			   struct soil_adaptor_state *st)
{
	struct soil_default *sd = patch[0].soil_defaults[0];
	par[0].porosity_0 = sd[0].porosity_0;
	par[0].porosity_decay = sd[0].porosity_decay;
	par[0].soil_depth = sd[0].soil_depth;
	par[0].soil_water_cap = sd[0].soil_water_cap;
	par[0].theta_psi_curve = sd[0].theta_psi_curve;
	par[0].psi_air_entry = sd[0].psi_air_entry;
	par[0].pore_size_index = sd[0].pore_size_index;
	par[0].p3 = sd[0].p3;
	par[0].p4 = sd[0].p4;
	par[0].psi_max = sd[0].psi_max;
	st[0].rz_depth = patch[0].rootzone.depth;
	st[0].rz_storage = patch[0].rz_storage;
	st[0].unsat_storage = patch[0].unsat_storage;
	st[0].sat_deficit = patch[0].sat_deficit;
	st[0].Tsoil = patch[0].Tsoil;
}

/* soil part of the boundary conditions from the adaptor */
static void soil_bc(struct patch_object *patch, int site, struct veg_bc *bc,
		    struct soil_adaptor_out *out, double tsoil)
{
	int j, n = VH_NLEVSOIL;
	struct soil_adaptor_params par;
	struct soil_adaptor_state st;
	const double *zi = site_zi[site - 1];

	adaptor_inputs(patch, &par, &st);
	st.Tsoil = tsoil;
	soil_adaptor_profile(&par, &st, n, zi, out);
	bc[0].nlevsoil = n;
	bc[0].max_rooting_depth_index = n;	/* soil_depth is the bedrock */
	if (host_rootcap) {	/* -demog_rootcap: only the layers above the RHESSys root zone depth */
		int nr = 0;
		for (j = 1; j <= n; j++)
			if (zi[j] <= patch[0].rootzone.depth + 1.0e-3) nr = j;
		bc[0].max_rooting_depth_index = max(nr, 1);
	}
	bc[0].w_scalar = patch[0].cdf.decomp_w_scalar;	/* from patch_daily_I (today) */
	bc[0].t_scalar = patch[0].cdf.decomp_t_scalar;
	bc[0].zi[0] = zi[0];
	for (j = 0; j < n; j++) {
		bc[0].zi[j+1] = zi[j+1];
		bc[0].dz[j] = zi[j+1] - zi[j];
		bc[0].z[j] = 0.5 * (zi[j] + zi[j+1]);
		bc[0].watsat[j] = out[0].watsat[j];
		bc[0].h2o_liqvol[j] = min(max(out[0].theta[j], 0.0), out[0].watsat[j]);
		bc[0].eff_porosity[j] = max(out[0].watsat[j], 0.01);	/* no soil ice in RHESSys */
		bc[0].smp[j] = out[0].smp_mm[j];
		bc[0].tempk[j] = tsoil + VH_TFRZ;	/* zone soil temperature, all layers */
	}
}

/* daylength (s) for latitude phi and declination delta (radians) */
static double daylength(double phi, double delta, double *H)
{
	double c = -tan(phi) * tan(delta);
	c = min(max(c, -1.0), 1.0);
	*H = acos(c);
	return(86400.0 * (*H) / PI);
}

/* atmosphere/radiation part (daylight means) */
static void atm_bc(struct basin_object *basin, struct zone_object *zone,
		   struct patch_object *patch, struct date current_date, struct veg_bc *bc)
{
	int	i;
	long	doy0;
	double	phi, delta, H, Hmax, dayl, dayl_max, esat, kdir, kdif, pvis, pdif, swe;
	struct date jan1;

	jan1 = current_date; jan1.month = 1; jan1.day = 1;
	doy0 = julday(current_date) - julday(jan1);		/* 0-based */
	phi = basin[0].latitude * DtoR;
	delta = 23.44 * DtoR * sin(2.0 * PI * (284.0 + doy0 + 1) / 365.0);
	daylength(phi, delta, &H);
	dayl_max = daylength(fabs(phi), 23.44 * DtoR, &Hmax);
	dayl = zone[0].metv.dayl;

	/* daylight-mean cosine of the solar zenith angle */
	if (H > 0.0)
		bc[0].coszen = sin(phi) * sin(delta) + cos(phi) * cos(delta) * sin(H) / H;
	else
		bc[0].coszen = 0.0;
	bc[0].coszen = min(max(bc[0].coszen, 0.0), 1.0);
	/* CLM's daylength factor */
	bc[0].dayl_factor = (dayl_max > 0.0) ?
		min(1.0, max(0.01, (dayl * dayl) / (dayl_max * dayl_max))) : 1.0;

	/* shortwave: kJ/m2/day and umol/m2/day -> daylight-mean W/m2, vis = PAR */
	if (dayl > 1.0) {
		kdir = 1000.0 * zone[0].Kdown_direct / dayl;
		kdif = 1000.0 * zone[0].Kdown_diffuse / dayl;
		pvis = (zone[0].PAR_direct >= 0.0) ? zone[0].PAR_direct / VH_EPAR / dayl : 0.5 * kdir;
		pdif = (zone[0].PAR_diffuse >= 0.0) ? zone[0].PAR_diffuse / VH_EPAR / dayl : 0.5 * kdif;
	}
	else {
		kdir = kdif = pvis = pdif = 0.0;
	}
	bc[0].solad[0] = max(pvis, 0.0);
	bc[0].solad[1] = max(kdir - pvis, 0.0);
	bc[0].solai[0] = max(pdif, 0.0);
	bc[0].solai[1] = max(kdif - pdif, 0.0);

	/* air: daylight temperature, vapour pressure from the dew point */
	bc[0].forc_pbot = zone[0].metv.pa;
	bc[0].tgcm = zone[0].metv.tday + VH_TFRZ;
	bc[0].t_veg = bc[0].tgcm;
	esat = compute_saturation_vapor_pressure(zone[0].metv.tday);
	bc[0].esat_tv = esat;
	bc[0].eair = min(max(zone[0].e_dewpoint, 1.0), esat);
	bc[0].oair = VH_O2_FRAC * bc[0].forc_pbot;
	bc[0].cair = zone[0].CO2 * 1.0e-6 * bc[0].forc_pbot;
	/* CLM leaf boundary layer: rb = 1 / (0.01 sqrt(u / 0.04 m)); provisional */
	bc[0].rb = 1.0 / (0.01 * sqrt(max(zone[0].wind, 0.1) / 0.04));

	/* ground albedo and snow */
	swe = patch[0].snowpack.water_equivalent_depth;
	for (i = 0; i < VEG_NSWB; i++) {
		bc[0].albgr_dir[i] = patch[0].soil_defaults[0][0].albedo;
		bc[0].albgr_dif[i] = patch[0].soil_defaults[0][0].albedo;
	}
	if (swe > 0.0) {
		bc[0].albgr_dir[0] = bc[0].albgr_dif[0] = VH_SNOW_ALB_VIS;
		bc[0].albgr_dir[1] = bc[0].albgr_dif[1] = VH_SNOW_ALB_NIR;
	}
	bc[0].snow_depth = max(patch[0].snowpack.height, 0.0);
	bc[0].frac_sno_eff = (swe > 0.0) ? 1.0 : 0.0;
	bc[0].fcansno = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++)
		if (patch[0].canopy_strata[i][0].snow_stored > 0.0)
			bc[0].fcansno += patch[0].canopy_strata[i][0].cover_fraction;
	bc[0].fcansno = min(max(bc[0].fcansno, 0.0), 1.0);

	/* "24 h" means = today's daily values (daily host step) */
	bc[0].precip24 = max(zone[0].rain + zone[0].snow, 0.0) * 1000.0 / 86400.0;
	bc[0].relhumid24 = 100.0 * zone[0].relative_humidity;
	bc[0].wind24 = zone[0].wind;

	/* night sub-step + daily mean (Phase 2) */
	bc[0].dayl = min(max(dayl, 0.0), 86400.0);
	bc[0].t_night = zone[0].metv.tnight + VH_TFRZ;
	bc[0].esat_night = compute_saturation_vapor_pressure(zone[0].metv.tnight);
	bc[0].eair_night = min(max(zone[0].e_dewpoint, 1.0), bc[0].esat_night);
	bc[0].t_avg = zone[0].metv.tavg + VH_TFRZ;

	/* -demog_diurnal shape inputs */
	bc[0].n_diurnal = (double) host_ndiurnal;
	bc[0].cz_a = sin(phi) * sin(delta);
	bc[0].cz_b = cos(phi) * cos(delta);
	bc[0].hhalf = H;
	bc[0].tmax = zone[0].metv.tmax + VH_TFRZ;
	bc[0].tmin = zone[0].metv.tmin + VH_TFRZ;
}

static void write_diag_header(void)
{
	int j;
	fprintf(diag, "year,month,day,patchID,zwt,rz_depth,rz_storage,unsat_storage,sat_deficit,"
		"ref_water,col_water,resid,patch_S,rootzone_S,patch_psi,S_rz,S_unsat,"
		"S_patch_equiv,psi_patch_equiv");
	for (j = 1; j <= VH_NLEVSOIL; j++)
		fprintf(diag, ",zi_%d,theta_%d,watsat_%d,S_%d,smp_mm_%d,psi_patch_%d", j, j, j, j, j, j);
	fprintf(diag, ",tgcm,t_veg,eair,esat_tv,forc_pbot,oair,cair,rb,coszen,dayl_factor,"
		"solad_vis,solad_nir,solai_vis,solai_nir,albgr_vis,albgr_nir,snow_depth,frac_sno,"
		"fcansno,precip24,relhumid24,wind24,tempk_1,n_bad,w_scalar,t_scalar\n");
}

static void write_diag_row(struct patch_object *patch, struct date d, struct veg_bc *bc,
			   struct soil_adaptor_out *out, int n_bad)
{
	int j;
	fprintf(diag, "%ld,%ld,%ld,%d,%.6f,%.6f,%.9f,%.9f,%.9f,%.12f,%.12f,%.3e,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f",
		d.year, d.month, d.day, patch[0].ID, out[0].zwt, patch[0].rootzone.depth,
		patch[0].rz_storage, patch[0].unsat_storage, patch[0].sat_deficit,
		out[0].ref_water, out[0].col_water, out[0].col_water - out[0].ref_water,
		patch[0].S, patch[0].rootzone.S, patch[0].psi, out[0].S_rz, out[0].S_unsat,
		out[0].S_patch_equiv, out[0].psi_patch_equiv);
	for (j = 0; j < VH_NLEVSOIL; j++)
		fprintf(diag, ",%.4f,%.6f,%.6f,%.6f,%.6g,%.6f", bc[0].zi[j+1], out[0].theta[j],
			out[0].watsat[j], out[0].S[j], bc[0].smp[j], out[0].psi_patch[j]);
	fprintf(diag, ",%.3f,%.3f,%.2f,%.2f,%.1f,%.1f,%.3f,%.3f,%.5f,%.5f,%.3f,%.3f,%.3f,%.3f,"
		"%.3f,%.3f,%.4f,%.1f,%.3f,%.4e,%.2f,%.3f,%.3f,%d,%.4f,%.4f\n",
		bc[0].tgcm, bc[0].t_veg, bc[0].eair, bc[0].esat_tv, bc[0].forc_pbot, bc[0].oair,
		bc[0].cair, bc[0].rb, bc[0].coszen, bc[0].dayl_factor, bc[0].solad[0], bc[0].solad[1],
		bc[0].solai[0], bc[0].solai[1], bc[0].albgr_dir[0], bc[0].albgr_dir[1],
		bc[0].snow_depth, bc[0].frac_sno_eff, bc[0].fcansno, bc[0].precip24,
		bc[0].relhumid24, bc[0].wind24, bc[0].tempk[0], n_bad, bc[0].w_scalar, bc[0].t_scalar);
}

/* FATES model time for a RHESSys date (day_of_year 1-based, as CLM's get_curr_calday) */
static void fill_time(struct date d, struct veg_time *t)
{
	long jd;
	struct date jan1, jan1n;
	jd = julday(d);
	jan1 = d; jan1.month = 1; jan1.day = 1;
	jan1n = jan1; jan1n.year += 1;
	t[0].year = (int) d.year;
	t[0].month = (int) d.month;
	t[0].day = (int) d.day;
	t[0].day_of_year = (int) (jd - julday(jan1)) + 1;	/* 1 = 1 Jan (FATES phenology: day 1, day 270) */
	t[0].days_per_year = (int) (julday(jan1n) - julday(jan1));
	/* FATES assumes a no-leap (365-day) year, as CLM runs it: its cohort
	   number update uses hlm_freq_day = 1/days_per_year while its mortality
	   litter uses the constant years_per_day = 1/365, so a 366-day year
	   creates mass in proportion to the plants killed (visible for large
	   management kills). Leap years: 365 days, 31 Dec repeats day 365. */
	if (t[0].days_per_year > 365) {
		t[0].days_per_year = 365;
		if (t[0].day_of_year > 365)
			t[0].day_of_year = 365;
	}
	t[0].current_date = t[0].year * 10000 + t[0].month * 100 + t[0].day;
	t[0].reference_date = reference_date;
	t[0].model_day = md_offset + (double) (jd - start_julday);
	md_last = t[0].model_day;
}

/*--------------------------------------------------------------------------*/
/* Restart (Phase 5): <statefile>.fates = FATES restart vectors (Fortran),   */
/* <statefile>.fates_host = this driver's carry-over state per site: the    */
/* last flux-step outputs (struct veg_out; patch_daily_I reads the FATES     */
/* structure and dead-leaf litter before the next flux step) and the N      */
/* uptake RHESSys granted but FATES has not yet received. Written at        */
/* output_current_state, so a run restarted from that state file continues  */
/* as the uninterrupted run would.                                          */
/*--------------------------------------------------------------------------*/
void veg_host_write_restart(const char *statefile)
{
	int	s, n = nsites, sz = (int) sizeof(struct veg_out);
	size_t	len;
	char	file[FILEPATH_LEN + 160];
	FILE	*f;

	if (smap == NULL)
		return;
	sprintf(file, "%s.fates", statefile);
	len = strlen(file);
	veg_restart_write(file, &len);
	sprintf(file, "%s.fates_host", statefile);
	if ((f = fopen(file, "wb")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot write %s\n", file);
		exit(EXIT_FAILURE);
	}
	fwrite(VH_HOST_MAGIC, 1, 8, f);
	fwrite(&n, sizeof(int), 1, f);
	fwrite(&sz, sizeof(int), 1, f);
	fwrite(&md_last, sizeof(double), 1, f);		/* model day of the last day run */
	fwrite(&reference_date, sizeof(int), 1, f);
	for (s = 0; s < nsites; s++) {
		fwrite(&site_pid[s], sizeof(int), 1, f);
		fwrite(&site_out[s], sizeof(struct veg_out), 1, f);
		fwrite(&site_nh4[s], sizeof(double), 1, f);
		fwrite(&site_no3[s], sizeof(double), 1, f);
	}
	/* -demog_nmine: mined N still owed to FATES (optional trailing block) */
	fwrite("NMINE001", 1, 8, f);
	for (s = 0; s < nsites; s++)
		fwrite(&site_mine[s], sizeof(double), 1, f);
	fwrite("NFORG001", 1, 8, f);
	for (s = 0; s < nsites; s++)
		fwrite(&site_amfrac[s], sizeof(double), 1, f);
	fwrite("NFUN0001", 1, 8, f);
	for (s = 0; s < nsites; s++)
		fwrite(&site_navail[s], sizeof(double), 1, f);
	/* management slash tracker and stump root reserves */
	fwrite("MGMT0001", 1, 8, f);
	for (s = 0; s < nsites; s++) {
		int si = s + 1, zero = 0;
		double v[64];
		memset(v, 0, sizeof(v));
		veg_mgmt_rsv(&si, &zero, v);
		fwrite(&site_slash[s], sizeof(double), 1, f);
		fwrite(&site_slash_f[s], sizeof(double), 1, f);
		fwrite(v, sizeof(double), 64, f);
	}
	/* management stump roots (stump_roots) */
	fwrite("MGMT0002", 1, 8, f);
	for (s = 0; s < nsites; s++) {
		int si = s + 1, zero = 0;
		double v[82];
		memset(v, 0, sizeof(v));
		veg_mgmt_sroot(&si, &zero, v);
		fwrite(v, sizeof(double), 82, f);
	}
	fclose(f);
	fprintf(stderr, "FATES host: restart written: %s.fates(+_host)\n", statefile);
}

/* model-day count + reference date only (needed before the FATES restart read) */
static void read_host_header(const char *file)
{
	int	n, sz, refd;
	double	mdl;
	char	magic[8];
	FILE	*f;
	if (((f = fopen(file, "rb")) == NULL) || (fread(magic, 1, 8, f) != 8)
	    || (memcmp(magic, VH_HOST_MAGIC, 8) != 0) || (fread(&n, sizeof(int), 1, f) != 1)
	    || (fread(&sz, sizeof(int), 1, f) != 1) || (fread(&mdl, sizeof(double), 1, f) != 1)
	    || (fread(&refd, sizeof(int), 1, f) != 1)) {
		fprintf(stderr, "FATAL ERROR: cannot read FATES host restart %s\n", file);
		exit(EXIT_FAILURE);
	}
	fclose(f);
	md_offset = mdl + 1.0;		/* the restarted run starts the next day */
	reference_date = refd;
}

static void read_host_restart(const char *file)
{
	int	s, n, sz, pid, refd;
	double	mdl;
	char	magic[8];
	FILE	*f;

	if ((f = fopen(file, "rb")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot open FATES host restart %s\n", file);
		exit(EXIT_FAILURE);
	}
	if ((fread(magic, 1, 8, f) != 8) || (memcmp(magic, VH_HOST_MAGIC, 8) != 0)
	    || (fread(&n, sizeof(int), 1, f) != 1) || (fread(&sz, sizeof(int), 1, f) != 1)
	    || (n != nsites)
	    || ((sz != (int) sizeof(struct veg_out)) && (sz != (int) offsetof(struct veg_out, fire_c))
	        && (sz != (int) offsetof(struct veg_out, n_sub))
	        && (sz != (int) offsetof(struct veg_out, n_fix)))
	    || (fread(&mdl, sizeof(double), 1, f) != 1) || (fread(&refd, sizeof(int), 1, f) != 1)) {
		fprintf(stderr, "FATAL ERROR: FATES host restart %s does not match this run\n", file);
		exit(EXIT_FAILURE);
	}
	md_offset = mdl + 1.0;		/* the restarted run starts the next day */
	reference_date = refd;
	for (s = 0; s < nsites; s++) {
		if ((fread(&pid, sizeof(int), 1, f) != 1) || (pid != site_pid[s])
		    || (memset(&site_out[s], 0, sizeof(struct veg_out)) == NULL)
		    /* pre-Phase-6 sidecars stop before fire_c (the per-day disturbance
		       fluxes, zero-filled here); pre-fixation sidecars stop before n_fix */
		    || (fread(&site_out[s], (size_t) sz, 1, f) != 1)
		    || (fread(&site_nh4[s], sizeof(double), 1, f) != 1)
		    || (fread(&site_no3[s], sizeof(double), 1, f) != 1)) {
			fprintf(stderr, "FATAL ERROR: FATES host restart %s: site %d (patch %d) mismatch\n",
				file, s + 1, site_pid[s]);
			exit(EXIT_FAILURE);
		}
	}
	{	/* optional -demog_nmine block (older sidecars end here: nothing owed) */
		char tag[8];
		if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "NMINE001", 8) == 0)) {
			for (s = 0; s < nsites; s++)
				if (fread(&site_mine[s], sizeof(double), 1, f) != 1)
					site_mine[s] = 0.0;
			if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "NFORG001", 8) == 0)) {
				for (s = 0; s < nsites; s++)
					if (fread(&site_amfrac[s], sizeof(double), 1, f) != 1)
						site_amfrac[s] = 0.0;
				if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "NFUN0001", 8) == 0)) {
					for (s = 0; s < nsites; s++)
						if (fread(&site_navail[s], sizeof(double), 1, f) != 1)
							site_navail[s] = 0.0;
					if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "MGMT0001", 8) == 0)) {
						for (s = 0; s < nsites; s++)
							if ((fread(&site_slash[s], sizeof(double), 1, f) != 1)
							    || (fread(&site_slash_f[s], sizeof(double), 1, f) != 1)
							    || (fread(site_rsv[s], sizeof(double), 64, f) != 64)) {
								fprintf(stderr, "FATAL ERROR: FATES host restart %s: truncated MGMT block\n", file);
								exit(EXIT_FAILURE);
							}
						rsv_restored = 1;
						if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "MGMT0002", 8) == 0)) {
							for (s = 0; s < nsites; s++)
								if (fread(site_sroot[s], sizeof(double), 82, f) != 82) {
									fprintf(stderr, "FATAL ERROR: FATES host restart %s: truncated MGMT0002 block\n", file);
									exit(EXIT_FAILURE);
								}
							sroot_restored = 1;
						}
					}
				}
			}
		}
	}
	fclose(f);
}

/*--------------------------------------------------------------------------*/
/* Per-patch inventories (-demog_inv <map file>). A map file assigns FATES  */
/* inventory files (ED2 pss/css, FATES "type 1") to RHESSys patches:        */
/*   header line, then  <target> <pss file> <css file>  per line            */
/*   target = all | patch:<id> | patches:[id,...] | patches:@<id file> |    */
/*            zone:<id> | zones:[...] | hill:<id> | hills:[...] |           */
/*            veg:<stratum default ID> | vegs:[...]  (dominant legacy stratum)*/
/* Later lines override earlier ones; relative paths are relative to the map */
/* file. A FATES control file (header starts with "type") is used as is: one */
/* inventory for every site (FATES matches sites by lat/lon, and all RHESSys */
/* patches share one). For a map file the host writes a FATES control file   */
/* <prefix>_fates_inv_ctrl.txt with one placeholder coordinate per inventory */
/* and the binding gives each site its inventory's coordinate during the     */
/* inventory read only (FATES's own nearest-site matching, FATES unmodified).*/
/*--------------------------------------------------------------------------*/
#define VH_INV_MAX 20000
static int inv_match(const char *kind, int id, int s, const int *vegid)
{
	if (!strcmp(kind, "patch") || !strcmp(kind, "patches")) return(site_pid[s] == id);
	if (!strcmp(kind, "zone") || !strcmp(kind, "zones")) return(site_zid[s] == id);
	if (!strcmp(kind, "hill") || !strcmp(kind, "hills")) return(site_hid[s] == id);
	if (!strcmp(kind, "veg") || !strcmp(kind, "vegs")) return(vegid[s] == id);
	fprintf(stderr, "FATAL ERROR: inventory map: unknown target kind '%s'\n", kind);
	exit(EXIT_FAILURE);
}

static void inv_path(const char *dir, const char *f, char *out)
{
	if ((f[0] == '/') || (dir[0] == '\0'))
		snprintf(out, FILEPATH_LEN, "%s", f);
	else
		snprintf(out, FILEPATH_LEN, "%s/%s", dir, f);
}

/* returns 1 and fills ctrl_out + idx[] if mapfile is a map file, 0 if it is a FATES control file */
static int read_inventory_map(const char *mapfile, const char *prefix, const int *vegid,
			      int *idx, char *ctrl_out, int *n_inv)
{
	FILE *f, *g;
	char line[4 * FILEPATH_LEN], tgt[FILEPATH_LEN], pss[FILEPATH_LEN], css[FILEPATH_LEN];
	char dir[FILEPATH_LEN], pp[FILEPATH_LEN], cp[FILEPATH_LEN], kind[64], *c, *tok;
	static char (*plist)[FILEPATH_LEN] = NULL, (*clist)[FILEPATH_LEN] = NULL;
	int s, k, n = 0, header = 0, nline = 0, id, hit, unassigned, *cnt;
	if ((f = fopen(mapfile, "r")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot open inventory file %s\n", mapfile);
		exit(EXIT_FAILURE);
	}
	snprintf(dir, FILEPATH_LEN, "%s", mapfile);
	c = strrchr(dir, '/');
	if (c != NULL) *c = '\0'; else dir[0] = '\0';
	plist = calloc(VH_INV_MAX, FILEPATH_LEN); clist = calloc(VH_INV_MAX, FILEPATH_LEN);
	for (s = 0; s < nsites; s++) idx[s] = -1;
	while (fgets(line, sizeof(line), f) != NULL) {
		if ((c = strchr(line, '!')) != NULL) *c = '\0';
		if ((c = strchr(line, '#')) != NULL) *c = '\0';
		if (sscanf(line, "%s", tgt) != 1) continue;
		if (!header) {
			header = 1;
			if (!strcmp(tgt, "type")) {	/* FATES control file: use as is */
				fclose(f); free(plist); free(clist);
				return(0);
			}
			continue;
		}
		if (sscanf(line, "%s %s %s", tgt, pss, css) != 3) {
			fprintf(stderr, "FATAL ERROR: inventory map %s: need <target> <pss> <css>: %s", mapfile, line);
			exit(EXIT_FAILURE);
		}
		nline++;
		inv_path(dir, pss, pp); inv_path(dir, css, cp);
		for (k = 0; k < n; k++)
			if (!strcmp(plist[k], pp) && !strcmp(clist[k], cp)) break;
		if (k == n) {
			if (n == VH_INV_MAX) { fprintf(stderr, "FATAL ERROR: more than %d inventories\n", VH_INV_MAX); exit(EXIT_FAILURE); }
			strcpy(plist[n], pp); strcpy(clist[n], cp); n++;
		}
		hit = 0;
		if (!strcmp(tgt, "all")) {
			for (s = 0; s < nsites; s++) idx[s] = k;
			hit = nsites;
		}
		else {
			c = strchr(tgt, ':');
			if (c == NULL) { fprintf(stderr, "FATAL ERROR: inventory map: bad target %s\n", tgt); exit(EXIT_FAILURE); }
			*c = '\0'; snprintf(kind, sizeof(kind), "%s", tgt); c++;
			if (c[0] == '@') {			/* file of IDs */
				char fn[FILEPATH_LEN];
				inv_path(dir, c + 1, fn);
				if ((g = fopen(fn, "r")) == NULL) { fprintf(stderr, "FATAL ERROR: cannot open %s\n", fn); exit(EXIT_FAILURE); }
				while (fscanf(g, "%d", &id) == 1)
					for (s = 0; s < nsites; s++)
						if (inv_match(kind, id, s, vegid)) { idx[s] = k; hit++; }
				fclose(g);
			}
			else {
				for (tok = strtok(c, "[], "); tok != NULL; tok = strtok(NULL, "[], ")) {
					id = atoi(tok);
					for (s = 0; s < nsites; s++)
						if (inv_match(kind, id, s, vegid)) { idx[s] = k; hit++; }
				}
			}
		}
		if (hit == 0)
			fprintf(stderr, "WARNING: inventory map %s: target %s matches no vegetated patch\n", mapfile, tgt);
	}
	fclose(f);
	for (unassigned = 0, s = 0; s < nsites; s++)
		if (idx[s] < 0) unassigned++;
	if (unassigned > 0) {
		fprintf(stderr, "FATAL ERROR: inventory map %s leaves %d vegetated patches without an inventory "
			"(add an 'all' line first)\n", mapfile, unassigned);
		exit(EXIT_FAILURE);
	}
	/* FATES control file, placeholder coordinate per inventory (1 deg grid) */
	snprintf(ctrl_out, FILEPATH_LEN, "%s_fates_inv_ctrl.txt", prefix);
	if ((g = fopen(ctrl_out, "w")) == NULL) { fprintf(stderr, "FATAL ERROR: cannot write %s\n", ctrl_out); exit(EXIT_FAILURE); }
	fprintf(g, "type latitude longitude pss-name css-name\n");
	for (k = 0; k < n; k++)
		fprintf(g, "1 %.1f %.1f %s %s\n", -80.0 + (double) (k / 360), (double) (k % 360), plist[k], clist[k]);
	fclose(g);
	cnt = calloc(n, sizeof(int));
	for (s = 0; s < nsites; s++) cnt[idx[s]]++;
	fprintf(stderr, "FATES host: inventory map %s: %d lines, %d distinct inventories for %d sites",
		mapfile, nline, n, nsites);
	for (k = 0; k < n && k < 4; k++) {
		c = strrchr(plist[k], '/');
		fprintf(stderr, "%s %s x%d", k ? "," : ";", c ? c + 1 : plist[k], cnt[k]);
	}
	fprintf(stderr, "%s\n", n > 4 ? ", ..." : "");
	free(cnt); free(plist); free(clist);
	*n_inv = n;
	return(1);
}

/*--------------------------------------------------------------------------*/
void veg_host_init(struct world_object *world, struct command_line_object *command_line)
{
	int	b, h, z, p, s, nlevsoil = VH_NLEVSOIL, nlevdecomp = VH_NLEVDECOMP, diag_id = -1;
	int	n_nonveg;
	size_t	pf_len, inv_len, log_len;
	double	*lat;
	char	*env, path[FILEPATH_LEN + 32], path2[FILEPATH_LEN + 32];
	struct basin_object *basin;
	struct zone_object *zone;
	struct patch_object *patch;
	struct veg_bc bc;
	struct soil_adaptor_out out;
	struct date d0;

	/*--- every vegetated patch is a site ---*/
	nsites = 0;
	n_nonveg = 0;
	for (b = 0; b < world[0].num_basin_files; b++)
		for (h = 0; h < world[0].basins[b][0].num_hillslopes; h++)
			for (z = 0; z < world[0].basins[b][0].hillslopes[h][0].num_zones; z++) {
				zone = world[0].basins[b][0].hillslopes[h][0].zones[z];
				for (p = 0; p < zone[0].num_patches; p++) {
					if (is_site(zone[0].patches[p]))
						nsites++;
					else
						n_nonveg++;
				}
			}
	if (nsites == 0) {
		fprintf(stderr, "FATAL ERROR: veg_host_init: no vegetated patches for FATES\n");
		exit(EXIT_FAILURE);
	}
	smap = (struct site_map *) calloc(nsites, sizeof(struct site_map));
	site_zi = calloc(nsites, sizeof(*site_zi));
	lat = (double *) calloc(nsites, sizeof(double));
	site_pid = (int *) calloc(nsites, sizeof(int));
	site_zid = (int *) calloc(nsites, sizeof(int));
	wm_ev = calloc(nsites, sizeof(*wm_ev));
	site_hid = (int *) calloc(nsites, sizeof(int));
	site_patch = calloc(nsites, sizeof(*site_patch));
	site_zone = calloc(nsites, sizeof(*site_zone));
	site_basin = calloc(nsites, sizeof(*site_basin));
	site_bc = (struct veg_bc *) calloc(nsites, sizeof(struct veg_bc));
	site_nbad = (int *) calloc(nsites, sizeof(int));
	ev_rem = calloc(nsites, sizeof(*ev_rem));
	ev_kill = calloc(nsites, sizeof(*ev_kill));
	ev_has = calloc(nsites, sizeof(*ev_has));
	if ((site_patch == NULL) || (site_zone == NULL) || (site_basin == NULL) || (site_bc == NULL)
	    || (site_nbad == NULL) || (ev_rem == NULL) || (ev_kill == NULL) || (ev_has == NULL)) {
		fprintf(stderr, "FATAL ERROR: veg_host_init: out of memory\n");
		exit(EXIT_FAILURE);
	}
	if ((smap == NULL) || (site_zi == NULL) || (lat == NULL)) {
		fprintf(stderr, "FATAL ERROR: veg_host_init: out of memory (%d sites)\n", nsites);
		exit(EXIT_FAILURE);
	}
	s = 0;
	for (b = 0; b < world[0].num_basin_files; b++) {
		basin = world[0].basins[b];
		for (h = 0; h < basin[0].num_hillslopes; h++)
			for (z = 0; z < basin[0].hillslopes[h][0].num_zones; z++) {
				zone = basin[0].hillslopes[h][0].zones[z];
				for (p = 0; p < zone[0].num_patches; p++) {
					patch = zone[0].patches[p];
					if (!is_site(patch))
						continue;
					smap[s].patch = patch;
					smap[s].site = s + 1;
					site_pid[s] = patch[0].ID;
					site_zid[s] = zone[0].ID;
					site_hid[s] = basin[0].hillslopes[h][0].ID;
					site_patch[s] = patch;
					site_zone[s] = zone;
					site_basin[s] = basin;
					lat[s] = basin[0].latitude;
					if (soil_adaptor_geometry(nlevsoil, patch[0].rootzone.depth,
							patch[0].soil_defaults[0][0].soil_depth, site_zi[s]) != 0) {
						fprintf(stderr, "FATAL ERROR: veg_host_init: bad soil column "
							"for patch %d (soil_depth %g)\n", patch[0].ID,
							patch[0].soil_defaults[0][0].soil_depth);
						exit(EXIT_FAILURE);
					}
					s++;
				}
			}
	}

	/*--- per-patch inventories: map file -> generated FATES control file ---*/
	{
		int *vegid = calloc(nsites, sizeof(int)), k2, n_inv = 0;
		double cmax;
		site_inv = calloc(nsites, sizeof(int));
		for (s = 0; s < nsites; s++) {
			patch = site_patch[s];
			vegid[s] = -1; cmax = -1.0;
			for (k2 = 0; k2 < patch[0].num_canopy_strata; k2++)
				if (patch[0].canopy_strata[k2][0].cover_fraction > cmax) {
					cmax = patch[0].canopy_strata[k2][0].cover_fraction;
					vegid[s] = patch[0].canopy_strata[k2][0].defaults[0][0].ID;
				}
		}
		if ((command_line[0].fates_invfile[0] != '\0') && (command_line[0].demog_restart == 0))
			inv_mapped = read_inventory_map(command_line[0].fates_invfile,
				(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys",
				vegid, site_inv, inv_ctrl, &n_inv);
		free(vegid);
	}

	/*--- backend globals + sites ---*/
	pf_len = strlen(command_line[0].fates_paramfile);
	inv_len = strlen(inv_mapped ? inv_ctrl : command_line[0].fates_invfile);
	sprintf(path, "%s_fates.log",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	log_len = strlen(path);
	{	/* stomatal conductance model, before FATES reads its control parameters */
		int sm = command_line[0].demog_medlyn ? 2 : 1;
		veg_set_stomatal(&sm);
		if (command_line[0].demog_medlyn)
			fprintf(stderr, "FATES host: Medlyn stomatal conductance (-demog_medlyn; g1 = fates_leaf_stomatal_slope_medlyn)\n");
		sm = command_line[0].demog_trs ? 2 : 1;
		veg_set_regen(&sm);
		if (command_line[0].demog_trs)
			fprintf(stderr, "FATES host: Tree Recruitment Scheme with seedling dynamics (-demog_trs; fates_trs_* parameters)\n");
		sm = command_line[0].demog_coage;
		veg_set_coage(&sm);
		if (command_line[0].demog_coage)
			fprintf(stderr, "FATES host: cohort age tracking on (-demog_coage)\n");
		sm = command_line[0].demog_dayl;
		veg_set_dayl(&sm);
		sm = command_line[0].demog_disperse;
		veg_set_disperse(&sm);
		if (command_line[0].demog_disperse)
			fprintf(stderr, "FATES host: seed dispersal between neighbouring sites, %.3f m per flow-table unit (-demog_disperse)\n",
				command_line[0].demog_disperse_cell);
		if (command_line[0].demog_dayl)
			fprintf(stderr, "FATES host: day-length factor on photosynthetic capacity (-demog_dayl)\n");
		if (command_line[0].demog_wetcanopy)
			fprintf(stderr, "FATES host: transpiration excludes the wet-canopy drying time (-demog_wetcanopy)\n");
		host_rootcap = command_line[0].demog_rootcap;
		host_rootdyn = command_line[0].demog_rootdyn;
		if (host_rootdyn)
			fprintf(stderr, "FATES host: root depth from FATES site root C with the legacy update_rooting_depth equation (-demog_rootdyn)\n");
		if (host_rootcap)
			fprintf(stderr, "FATES host: FATES roots limited to the RHESSys root zone (-demog_rootcap)\n");
		veg_set_nvcmax(&command_line[0].demog_nvcmax);
		if (command_line[0].demog_nvcmax > 0.0)
			fprintf(stderr, "FATES host: Vcmax25/Jmax25/TPU25 x leaf N:C / target, floor %.3g (-demog_nvcmax)\n", command_line[0].demog_nvcmax);
		if (command_line[0].demog_nmine_cost > 0.0) {
			nmine_on = 1;
			nmine_rate = command_line[0].demog_nmine_rate;
			veg_set_nmine(&command_line[0].demog_nmine_cost, &command_line[0].demog_nmine_mask);
			fprintf(stderr, "FATES host: C-paid N acquisition, %.3g gC/gN, at most %.3g of soil organic N per yr, "
				"PFT mask %d (-demog_nmine)\n", command_line[0].demog_nmine_cost, nmine_rate,
				command_line[0].demog_nmine_mask);
		}
		if (command_line[0].demog_nfun_k[0] > 0.0) {
			nfun_on = 1;
			veg_set_nfun(command_line[0].demog_nfun_k, &command_line[0].demog_nfun_charge, &command_line[0].demog_nfun_mask);
			fprintf(stderr, "FATES host: FUN-style N cost kN/N + kC/root C, AM %.3g / %.3g, ECM %.3g / %.3g, "
				"charge %d, ECM PFT mask %d (-demog_nfun)\n", command_line[0].demog_nfun_k[0],
				command_line[0].demog_nfun_k[1], command_line[0].demog_nfun_k[2], command_line[0].demog_nfun_k[3],
				command_line[0].demog_nfun_charge, command_line[0].demog_nfun_mask);
		}
		if (command_line[0].demog_nforage_cost > 0.0) {
			nforage_on = 1;
			veg_set_nforage(&command_line[0].demog_nforage_cost, &command_line[0].demog_nforage_mask);
			fprintf(stderr, "FATES host: AM foraging, excess C / %.3g gC/gN added to the plant mineral-N claim, "
				"PFT mask %d (-demog_nforage)\n", command_line[0].demog_nforage_cost, command_line[0].demog_nforage_mask);
		}
		veg_set_min_n(&command_line[0].demog_min_n);
		if (command_line[0].demog_min_n > 0.0)
			fprintf(stderr, "FATES host: cohorts below %.3g stems/ha terminated (-demog_min_n)\n", command_line[0].demog_min_n);
		veg_set_l2fr_max(&command_line[0].demog_l2fr_max);
		if (command_line[0].demog_l2fr_max > 0.0)
			fprintf(stderr, "FATES host: leaf-to-fineroot ratio capped at %.2f (-demog_l2fr_max)\n", command_line[0].demog_l2fr_max);
	}
	veg_init(command_line[0].fates_paramfile, &pf_len, inv_mapped ? inv_ctrl : command_line[0].fates_invfile,
		&inv_len, path, &log_len, &nlevsoil, &nlevdecomp, &command_line[0].demog_flag,
		&nsites, &command_line[0].demog_restart);
	{
		int mode = command_line[0].demog_nneed + 2 * command_line[0].demog_nstore_reg + 4 * command_line[0].demog_ncap +
			8 * (command_line[0].demog_nsplit == 1) + 16 * (command_line[0].demog_nsplit == 2) +
			32 * command_line[0].demog_nprod + 64 * command_line[0].demog_nlegacy;
		if (command_line[0].demog_nlegacy) {
			if (command_line[0].demog_nneed || command_line[0].demog_nstore_reg || command_line[0].demog_ncap ||
			    (command_line[0].demog_ncomp > 1.0) || (command_line[0].demog_ncomp_need > 0.0)) {
				fprintf(stderr, "FATES host: -demog_nlegacy cannot be combined with -demog_nneed / nstore_reg / ncap / ncomp / ncomp_need\n");
				exit(EXIT_FAILURE);
			}
			fprintf(stderr, "FATES host: plant N claim = potential growth N need + N store refill, no root capacity; "
				"proportional split with immobilization (-demog_nlegacy)\n");
		}
		if (command_line[0].demog_nprod)
			fprintf(stderr, "FATES host: growth N need uses the N:C of the latest daily allocation (-demog_nprod)\n");
		veg_set_ndemand(&mode, &command_line[0].demog_ncap_mult);
	}
	command_line_wood_resp = (command_line[0].demog_flag == 3) ? command_line[0].demog_wood_resp : 0.0;
	if (command_line_wood_resp > 0.0) {
		veg_cwd_frac(cwd_frac);
		fprintf(stderr, "FATES host: wood decay respires %.3f of FATES CWD fragmentation C before RHESSys litter "
			"(-demog_wood_resp; CWD cellulose/lignin %.2f/%.2f)\n", command_line_wood_resp, cwd_frac[0], cwd_frac[1]);
	}
	if (command_line[0].demog_nneed)
		fprintf(stderr, "FATES host: plant N demand = max(RD root capacity, potential growth N need) (-demog_nneed)\n");
	if (command_line[0].demog_nsplit)
		fprintf(stderr, "FATES host: granted plant N shared among cohorts by %s(RD root capacity, potential growth N need); "
			"claim unchanged (-demog_nsplit %d)\n", (command_line[0].demog_nsplit == 2) ? "min" : "max", command_line[0].demog_nsplit);
	if (command_line[0].demog_nstore_reg)
		fprintf(stderr, "FATES host: plant N claim x max(0, 1 - N store / N store overflow level) per cohort (-demog_nstore_reg)\n");
	if (command_line[0].demog_ncap)
		fprintf(stderr, "FATES host: plant N claim capped at %.2f x (growth N need + N store refill over 30 days) per cohort (-demog_ncap)\n",
			command_line[0].demog_ncap_mult);
	litter_direct = (command_line[0].demog_flag == 3) && command_line[0].demog_litter_direct;
	{
		int f = litter_direct;
		veg_set_litter_direct(&f);
	}
	if (litter_direct)
		fprintf(stderr, "FATES host: fine litter (leaves, seeds, fine roots) into RHESSys litter pools on the day "
			"it falls, legacy filing rules (-demog_litter_direct); CWD still fragments in FATES\n");
	for (s = 0; s < nsites; s++) {
		memset(&bc, 0, sizeof(bc));
		soil_bc(smap[s].patch, smap[s].site, &bc, &out, smap[s].patch[0].Tsoil);
		veg_init_site(&smap[s].site, &smap[s].patch[0].ID, &lat[s], &bc);
	}
	/*--- cold start: patches + cohorts (inventory or seedlings) ---*/
	site_out = (struct veg_out *) calloc(nsites, sizeof(struct veg_out));
	site_tf = (double *) calloc(nsites, sizeof(double));
	site_tleg = (double *) calloc(nsites, sizeof(double));
	site_nh4 = (double *) calloc(nsites, sizeof(double));
	site_mine = (double *) calloc(nsites, sizeof(double));
	site_amboost = (double *) calloc(nsites, sizeof(double));
	site_amfrac = (double *) calloc(nsites, sizeof(double));
	site_navail = (double *) calloc(nsites, sizeof(double));
	nu_yr = (double *) calloc((size_t) nsites * NU_NV, sizeof(double));
	nf_dem_yr = (double *) calloc(nsites, sizeof(double));
	nf_n_yr = (double *) calloc(nsites, sizeof(double));
	nm_dem_yr = (double *) calloc(nsites, sizeof(double));
	nm_n_yr = (double *) calloc(nsites, sizeof(double));
	nm_c_yr = (double *) calloc(nsites, sizeof(double));
	nm_som_n = (double *) calloc(nsites, sizeof(double));
	site_no3 = (double *) calloc(nsites, sizeof(double));
	site_nprev = (double *) calloc(nsites, sizeof(double));
	site_legacy0 = (double *) calloc(nsites, sizeof(double));
	site_wresp = calloc(nsites, sizeof(*site_wresp));
	site_slash = (double *) calloc(nsites, sizeof(double));
	site_slash_f = (double *) calloc(nsites, sizeof(double));
	site_rsv = calloc(nsites, sizeof(*site_rsv));
	site_sroot = calloc(nsites, sizeof(*site_sroot));
	for (s = 0; s < nsites; s++) {
		site_nprev[s] = -1.0;
		site_legacy0[s] = -1.0;
	}
	if ((site_navail == NULL) || (nu_yr == NULL) || (site_amboost == NULL) || (site_amfrac == NULL) || (nf_dem_yr == NULL) || (nf_n_yr == NULL) || (site_mine == NULL) || (nm_dem_yr == NULL) || (nm_n_yr == NULL) || (nm_c_yr == NULL) || (nm_som_n == NULL)
	    || (site_out == NULL) || (site_tf == NULL) || (site_tleg == NULL) || (site_nh4 == NULL)
	    || (site_no3 == NULL) || (site_nprev == NULL) || (site_legacy0 == NULL) || (site_wresp == NULL)
	    || (site_slash == NULL) || (site_slash_f == NULL) || (site_rsv == NULL) || (site_sroot == NULL)) {
		fprintf(stderr, "FATAL ERROR: veg_host_init: out of memory\n");
		exit(EXIT_FAILURE);
	}
	d0 = world[0].start_date;
	start_julday = julday(d0);
	reference_date = (int) (d0.year * 10000 + d0.month * 100 + d0.day);
	if (command_line[0].demog_restart) {
		/* restart: FATES state + this driver's carry-over from the state file's companions */
		struct veg_time t0;
		size_t rl;
		char rfile[FILEPATH_LEN + 160];
		sprintf(rfile, "%s.fates_host", command_line[0].world_filename);
		read_host_header(rfile);		/* model-day count, reference date */
		fill_time(d0, &t0);
		veg_set_time(&t0);
		sprintf(rfile, "%s.fates", command_line[0].world_filename);
		rl = strlen(rfile);
		veg_restart_read(rfile, &rl, site_out);
		sprintf(rfile, "%s.fates_host", command_line[0].world_filename);
		read_host_restart(rfile);		/* host carry-over (overrides site_out) */
		if (command_line[0].demog_flag >= 2)
			for (s = 0; s < nsites; s++)
				apply_structure(smap[s].patch, &site_out[s]);
	}
	else {
		if (inv_mapped)
			veg_inv_assign(&nsites, site_inv);
		veg_coldstart(site_out);
	}

	/*--- forest management (mode 3): driver file and/or TEC thinning ---*/
	if (command_line[0].demog_flag == 3) {
		size_t ml = strlen(command_line[0].fates_mgmtfile);
		veg_mgmt_init(command_line[0].fates_mgmtfile, &ml, &nsites, site_pid, site_zid, site_hid);
		mgmt_host_on = (ml > 0);
		if (mgmt_host_on && (command_line_wood_resp <= 0.0))
			veg_cwd_frac(cwd_frac);
		if (rsv_restored) {
			int one = 1;
			for (s = 0; s < nsites; s++) {
				int si = s + 1;
				veg_mgmt_rsv(&si, &one, site_rsv[s]);
			}
		}
		if (sroot_restored) {
			int one = 1;
			for (s = 0; s < nsites; s++) {
				int si = s + 1;
				veg_mgmt_sroot(&si, &one, site_sroot[s]);
			}
		}
	}

	/*--- diagnostics: pick the patch before sorting the map ---*/
	env = getenv("RHESSYS_FATES_DIAG_PATCH");
	if (env != NULL)
		diag_id = atoi(env);
	diag_patch = smap[0].patch;
	if (diag_id >= 0) {
		diag_patch = NULL;
		for (s = 0; s < nsites; s++)
			if (smap[s].patch[0].ID == diag_id) { diag_patch = smap[s].patch; break; }
		if (diag_patch == NULL) {
			fprintf(stderr, "WARNING: RHESSYS_FATES_DIAG_PATCH %d not found; using patch %d\n",
				diag_id, smap[0].patch[0].ID);
			diag_patch = smap[0].patch;
		}
	}
	/*--- seed dispersal (-demog_disperse): site centroids (flow-table x, y x cell size, m) and areas ---*/
	if (command_line[0].demog_disperse) {
		double *dx = (double *) calloc(nsites, sizeof(double));
		double *dy = (double *) calloc(nsites, sizeof(double));
		double *da = (double *) calloc(nsites, sizeof(double));
		int ns = nsites;
		if ((dx == NULL) || (dy == NULL) || (da == NULL)) {
			fprintf(stderr, "FATAL ERROR: veg_host_init: out of memory (dispersal)\n");
			exit(EXIT_FAILURE);
		}
		for (s = 0; s < nsites; s++) {
			int k = smap[s].site - 1;
			dx[k] = smap[s].patch[0].flow_x * command_line[0].demog_disperse_cell;
			dy[k] = smap[s].patch[0].flow_y * command_line[0].demog_disperse_cell;
			da[k] = smap[s].patch[0].area;
		}
		veg_set_disperse_geom(&ns, dx, dy, da);
		free(dx); free(dy); free(da);
	}
	/*--- -demog_browse: browse mortality of small saplings ---*/
	if (command_line[0].demog_browse_rate > 0.0) {
		veg_set_browse(&command_line[0].demog_browse_rate, &command_line[0].demog_browse_height,
			&command_line[0].demog_browse_mask);
		fprintf(stderr, "FATES host: browse mortality %.3g /yr on trees below %.3g m, PFT mask %d (-demog_browse)\n",
			command_line[0].demog_browse_rate, command_line[0].demog_browse_height, command_line[0].demog_browse_mask);
	}
	/*--- -demog_suppress: growth-dependent (suppression) mortality ---*/
	if ((command_line[0].demog_supp_gcrit > 0.0) && (command_line[0].demog_supp_npft > 0)) {
		int k;
		veg_set_suppress(&command_line[0].demog_supp_gcrit, &command_line[0].demog_supp_dbhmax,
			&command_line[0].demog_supp_npft, command_line[0].demog_supp_rate, &command_line[0].demog_supp_minlayer);
		fprintf(stderr, "FATES host: suppression mortality rate x (1 - g/%.3g cm/yr), dbh < %.3g cm, canopy layer >= %d, rate by PFT:",
			command_line[0].demog_supp_gcrit, command_line[0].demog_supp_dbhmax, command_line[0].demog_supp_minlayer);
		for (k = 0; k < command_line[0].demog_supp_npft; k++) fprintf(stderr, " %.3g", command_line[0].demog_supp_rate[k]);
		fprintf(stderr, " /yr (-demog_suppress); the growth running mean is not in the restart (resets to 1 cm/yr)\n");
	}
	/*--- -demog_mort_disturb: per-site fates_mort_disturb_frac for the listed patches ---*/
	if (command_line[0].demog_mdist_frac >= 0.0) {
		int k, nset = 0;
		for (s = 0; s < nsites; s++)
			for (k = 0; k < command_line[0].demog_mdist_n; k++)
				if (smap[s].patch[0].ID == command_line[0].demog_mdist_pid[k]) {
					int site = smap[s].site;
					veg_set_mort_disturb(&site, &command_line[0].demog_mdist_pfrac[k]);
					nset++;
				}
		fprintf(stderr, "FATES host: fates_mort_disturb_frac set on %d of %d listed patches (-demog_mort_disturb):",
			nset, command_line[0].demog_mdist_n);
		for (k = 0; k < command_line[0].demog_mdist_n; k++)
			fprintf(stderr, " %d=%.3g", command_line[0].demog_mdist_pid[k], command_line[0].demog_mdist_pfrac[k]);
		fprintf(stderr, "\n");
	}

	/*--- cohort output: sites and frequency ---*/
	coh_on = (char *) calloc(nsites, sizeof(char));
	env = getenv("RHESSYS_FATES_COHORTS");
	if ((env != NULL) && (strcmp(env, "all") == 0)) {
		for (s = 0; s < nsites; s++) coh_on[s] = 1;
	}
	else if ((env != NULL) && (env[0] != '\0')) {
		char buf[8192], *tk;
		int n_req = 0, n_hit = 0, id;
		strncpy(buf, env, sizeof(buf) - 1); buf[sizeof(buf) - 1] = '\0';
		for (tk = strtok(buf, ", "); tk != NULL; tk = strtok(NULL, ", ")) {
			id = atoi(tk); n_req++;
			for (s = 0; s < nsites; s++)
				if (smap[s].patch[0].ID == id) { coh_on[smap[s].site - 1] = 1; n_hit++; break; }
		}
		if (n_hit < n_req)
			fprintf(stderr, "WARNING: RHESSYS_FATES_COHORTS: %d of %d patch IDs are not vegetated FATES sites\n",
				n_req - n_hit, n_req);
	}
	else {
		for (s = 0; s < nsites; s++)
			if (smap[s].patch == diag_patch) coh_on[smap[s].site - 1] = 1;
	}
	env = getenv("RHESSYS_FATES_COHORT_FREQ");
	if (env != NULL) {
		if (strcmp(env, "monthly") == 0) coh_freq = 1;
		else if (strcmp(env, "yearly") == 0) coh_freq = 2;
		else if (strcmp(env, "semiannual") != 0)
			fprintf(stderr, "WARNING: RHESSYS_FATES_COHORT_FREQ %s unknown; using semiannual\n", env);
	}
	{
		int n_on = 0;
		for (s = 0; s < nsites; s++) n_on += coh_on[s];
		fprintf(stderr, "FATES host: cohort output for %d site(s), %s\n", n_on,
			(coh_freq == 1) ? "monthly" : ((coh_freq == 2) ? "1 Jan" : "1 Jan + 1 Jul"));
	}
	qsort(smap, nsites, sizeof(struct site_map), cmp_map);
	free(lat);

	sprintf(path, "%s_fates_bc.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	diag = fopen(path, "w");
	if (diag == NULL)
		fprintf(stderr, "WARNING: cannot open FATES diagnostics file %s\n", path);
	else
		write_diag_header();
	sprintf(path2, "%s_fates_basin.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	fbasin = fopen(path2, "w");
	if (fbasin != NULL)
		fprintf(fbasin, "year,month,day,n_sites,gpp_fates,gpp_legacy,transp_fates,"
			"transp_legacy_demand,transp_actual,lai_fates,lai_legacy,btran,gc_canopy,"
			"swabs_canopy,wb_absmax,biomass_c,litter_c,fates_leaf_litter_c,fates_ag_cwd_c,"
			"rhessys_litter_c,rhessys_litter_bg_c\n");
	sprintf(cohort_file, "%s_fates_cohorts.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	sprintf(path2, "%s_fates_flux.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	fflux = fopen(path2, "w");
	if (command_line[0].demog_flag == 3) {
		char path3[FILEPATH_LEN + 32];
		sprintf(path3, "%s_fates_ncomp.csv",
			(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
		fncomp = fopen(path3, "w");
		if (command_line[0].demog_nfun_k[0] > 0.0) {
			char path5[FILEPATH_LEN + 32];
			sprintf(path5, "%s_fates_nfun.csv",
				(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
			fnfun = fopen(path5, "w");
			if (fnfun != NULL)
				fprintf(fnfun, "year,patchID,n_am_gN_m2_yr,n_ecm_gN_m2_yr,cost_am_gC_gN,cost_ecm_gC_gN,"
					"c_charged_gC_m2_yr,n_avail_gN_m2\n");
		}
		if ((command_line[0].demog_nmine_cost > 0.0) || (command_line[0].demog_nforage_cost > 0.0)) {
			char path4[FILEPATH_LEN + 32];
			sprintf(path4, "%s_fates_nmine.csv",
				(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
			fnmine = fopen(path4, "w");
			if (fnmine != NULL)
				fprintf(fnmine, "year,patchID,demand_gN_m2_yr,mined_gN_m2_yr,som_c_released_gC_m2_yr,soil_org_n_gN_m2,"
					"am_claim_boost_gN_m2_yr,am_won_gN_m2_yr\n");
		}
		if (fncomp != NULL)
			fprintf(fncomp, "year,month,day,scope,sminn,nitrate,mineralized,potential_immob,"
				"plant_claim,rootzone_depth,perc_inroot,avail_plant,plant_uptake,fract_immob,nlimit,litter_c\n");
	}
	if (fflux != NULL)
		fprintf(fflux, "year,month,day,patchID,npatches,ncohorts,tlai,elai,htop,laisun,laisha,"
			"rssun,rssha,gc_canopy,swabs_canopy,btran,gpp_day,gpp_night,resp_m,"
			"transp_fates,transp_legacy_demand,transp_actual,gpp_legacy,lai_legacy,"
			"water_balance,biomass_c,litter_c,n_stock,n_uptake_recv,lit_n,mb_n_uptake,mb_n_frag,mb_n_err,ncap\n");

	host_mode = command_line[0].demog_flag;
	host_ndiurnal = command_line[0].demog_diurnal;
	if (host_ndiurnal > 1)
		fprintf(stderr, "FATES host: daylight split into %d flux sub-steps with diurnal light, temperature and VPD (-demog_diurnal)\n", host_ndiurnal);
	last_julday = -1;
	fprintf(stderr, "FATES host: %d sites (vegetated patches; %d non-vegetated patches "
		"skipped), %d soil layers, mode %d (%s); diagnostics for patch %d -> %s\n",
		nsites, n_nonveg, nlevsoil, command_line[0].demog_flag,
		(command_line[0].demog_flag == 3) ? "FATES water, structure, N uptake, litter" :
		(command_line[0].demog_flag == 2) ? "FATES transpiration + structure drive water" : "read-only",
		diag_patch[0].ID, path);
	fprintf(stderr, "FATES host: %s (%s): site 1 has %d patches, %d cohorts, "
		"LAI %.2f, canopy height %.1f m\n",
		command_line[0].demog_restart ? "restart" : "cold start",
		command_line[0].demog_restart ? command_line[0].world_filename :
		(command_line[0].fates_invfile[0] != '\0') ? command_line[0].fates_invfile : "seedlings",
		site_out[0].npatches, site_out[0].ncohorts, site_out[0].tlai, site_out[0].htop);
}

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/* Phase 6: TEC thin events on FATES sites (mode 3). The legacy CCR events  */
/* are pairs on one day: thin_harvest (removal = consumed by fire, or a     */
/* clear-cut) and thin_remain / thin_fire_remain (killed, left on site).    */
/* Resolved at the next FATES step (same day: events run at H1/H2, before   */
/* world_daily_F):                                                          */
/*   removal + kill  -> fire: mortality c + k(1-c), crowns burned c         */
/*   removal only    -> harvest (clear-cut) if >= 0.99, else fire (c, c)    */
/*   kill only       -> fire-type disturbance without combustion            */
/* Above-ground fractions are used (FATES kills whole trees; the legacy     */
/* separate root fractions have no equivalent).                             */
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/* WMFire coupling (-demog 3 + -firespread)                                 */
/*--------------------------------------------------------------------------*/
/* FATES fuels of a patch for WMFire (kgC/m2): live leaf C, standing dead leaves
   (unfragmented FATES leaf litter; WMFire adds the RHESSys litter pools itself)
   and above-ground CWD. 0 = not a FATES site (caller uses the legacy strata). */
int veg_host_fire_fuels(struct patch_object *patch, double *veg, double *litter, double *cwd)
{
	int site;
	if (host_mode != 3)
		return(0);
	site = find_site(patch);
	if (site == 0)
		return(0);
	veg_leaf_c(&site, veg);
	*litter = max(site_out[site - 1].leaf_litter_c, 0.0);
	*cwd = max(site_out[site - 1].ag_cwd_c, 0.0);
	return(1);
}

/* One WMFire fire on a patch family this month. wm_frac = burned fraction of the
   family (sum of burned-cell shares), wm_fb = sum(burn x share). RHESSys litter /
   surface soil losses (WMFire's fractions) are scaled by the burned fraction; the
   legacy strata are left alone (inert shadow in mode 3); each FATES site gets a fire
   for its next FATES step: burned fraction, mean intensity of the burned cells,
   litter C consumed per m2 burned, and WMFire's severity parameters. */
void update_litter_soil_mortality(struct cdayflux_patch_struct *, struct ndayflux_patch_struct *,
	struct soil_c_object *, struct soil_n_object *, struct litter_c_object *,
	struct litter_n_object *, struct fire_litter_soil_loss_struct);

void veg_host_wmfire_family(struct patch_family_object *fam)
{
	int p, site;
	double f, b, litc;
	struct patch_object *patch;
	struct canopy_strata_object *st;
	struct fire_litter_soil_loss_struct L;
	static const double base[16] = { 1.0, 1.0, 0.85, 0.71, 0.71, 0.0, 0.0, 0.0,
					  1.0, 1.0, 0.85, 0.71, 0.71, 0.0, 0.0, 0.0 };
	f = min(max(fam[0].patches[0][0].wm_frac, 0.0), 1.0);
	if (f <= 0.0)
		return;
	b = min(max(fam[0].patches[0][0].wm_fb / fam[0].patches[0][0].wm_frac, 0.0), 1.0);
	/* litter C consumed per m2 of burned area (before the losses), family mean */
	litc = 0.0;
	for (p = 0; p < fam[0].num_patches_in_fam; p++) {
		patch = fam[0].patches[p];
		site = find_site(patch);
		litc += patch[0].family_pct_cover * (patch[0].litter_cs.litr1c * base[0]
			+ patch[0].litter_cs.litr2c * base[1] + patch[0].litter_cs.litr3c * base[2]
			+ patch[0].litter_cs.litr4c * base[3]
			+ ((site > 0) ? max(site_out[site - 1].leaf_litter_c, 0.0) : 0.0));
	}
	L.loss_litr1c = f * base[0]; L.loss_litr2c = f * base[1]; L.loss_litr3c = f * base[2];
	L.loss_litr4c = f * base[3]; L.loss_soil1c = f * base[4];
	L.loss_soil2c = L.loss_soil3c = L.loss_soil4c = 0.0;
	L.loss_litr1n = f * base[8]; L.loss_litr2n = f * base[9]; L.loss_litr3n = f * base[10];
	L.loss_litr4n = f * base[11]; L.loss_soil1n = f * base[12];
	L.loss_soil2n = L.loss_soil3n = L.loss_soil4n = 0.0;
	for (p = 0; p < fam[0].num_patches_in_fam; p++) {
		patch = fam[0].patches[p];
		update_litter_soil_mortality(&(patch[0].cdf), &(patch[0].ndf), &(patch[0].soil_cs),
			&(patch[0].soil_ns), &(patch[0].litter_cs), &(patch[0].litter_ns), L);
		patch[0].pspread = f * b;
		patch[0].fire.litter_c_consumed = litc * f;
		site = find_site(patch);
		if (site == 0)
			continue;
		st = patch[0].canopy_strata[0];
		wm_ev[site - 1][0] = f;
		wm_ev[site - 1][1] = b;
		wm_ev[site - 1][2] = litc;
		wm_ev[site - 1][3] = st[0].defaults[0][0].understory_mort;
		wm_ev[site - 1][4] = st[0].defaults[0][0].consumption;
		wm_ev[site - 1][5] = st[0].defaults[0][0].overstory_mort_k1;
		wm_ev[site - 1][6] = st[0].defaults[0][0].overstory_mort_k2;
		wm_ev[site - 1][7] = fam[0].understory_height_thresh;
		wm_ev[site - 1][8] = fam[0].overstory_height_thresh;
		n_wm_events++;
		wm_area_burned += f * patch[0].area;
	}
}

int veg_host_strata_event(struct patch_object *patch, struct canopy_strata_object *st,
			  int thintyp, struct mortality_struct *mort)
{
	int site, h;
	double f;
	if (host_mode != 3)
		return(0);
	site = find_site(patch);
	if (site == 0)
		return(0);
	h = (st[0].defaults[0][0].epc.phenology_type == EVERGREEN) ? 0 : 1;
	f = min(max(max(mort[0].mort_leafc, max(mort[0].mort_livestemc, mort[0].mort_deadstemc)), 0.0), 1.0);
	if (thintyp == 2)
		ev_rem[site - 1][h] = max(ev_rem[site - 1][h], f);
	else
		ev_kill[site - 1][h] = max(ev_kill[site - 1][h], f);
	ev_has[site - 1][h] = 1;
	return(1);
}

static void resolve_disturbance(int s, struct veg_bc *bc)
{
	int h, any_rem = 0, any_kill = 0;
	double c, k;
	bc[0].dist_kind = 0.0;
	if (!ev_has[s][0] && !ev_has[s][1]) {
		if (wm_ev[s][0] > 0.0) {			/* WMFire, burned fraction of the patch */
			bc[0].dist_kind = 4.0;
			bc[0].wm_frac = wm_ev[s][0];
			bc[0].wm_burn = wm_ev[s][1];
			bc[0].wm_litter_consumed = wm_ev[s][2];
			bc[0].wm_under_mort = wm_ev[s][3];
			bc[0].wm_consumption = wm_ev[s][4];
			bc[0].wm_over_k1 = wm_ev[s][5];
			bc[0].wm_over_k2 = wm_ev[s][6];
			bc[0].wm_under_h = wm_ev[s][7];
			bc[0].wm_over_h = wm_ev[s][8];
			wm_ev[s][0] = 0.0;
		}
		return;
	}
	if (wm_ev[s][0] > 0.0) {			/* a TEC event the same day takes precedence */
		n_wm_dropped++;
		wm_ev[s][0] = 0.0;
	}
	for (h = 0; h < 2; h++)			/* a patch without one habit's stratum: same event for it */
		if (!ev_has[s][h]) {
			ev_rem[s][h] = ev_rem[s][1 - h];
			ev_kill[s][h] = ev_kill[s][1 - h];
		}
	for (h = 0; h < 2; h++) {
		if (ev_rem[s][h] > 0.0) any_rem = 1;
		if (ev_kill[s][h] > 0.0) any_kill = 1;
	}
	if (any_rem && !any_kill && (max(ev_rem[s][0], ev_rem[s][1]) >= 0.99)) {
		bc[0].dist_kind = 2.0;			/* clear-cut harvest */
		n_harvest_events++;
	}
	else if (any_rem && !any_kill) {
		bc[0].dist_kind = 3.0;			/* partial removal: proportional thinning */
		for (h = 0; h < 2; h++)
			bc[0].thin_frac[h] = ev_rem[s][h];
		n_thin_events++;
	}
	else if (any_rem || any_kill) {
		bc[0].dist_kind = 1.0;			/* fire, uniform severity */
		for (h = 0; h < 2; h++) {
			c = ev_rem[s][h];
			k = ev_kill[s][h];
			bc[0].fire_mort[h] = c + k * (1.0 - c);
			bc[0].crown_burn[h] = c;
		}
		bc[0].fuel_burn_leaf = any_rem ? VH_FIRE_FUEL_BURN : 0.0;
		bc[0].fuel_burn_twig = any_rem ? VH_FIRE_FUEL_BURN : 0.0;
		n_fire_events++;
	}
	ev_rem[s][0] = ev_rem[s][1] = ev_kill[s][0] = ev_kill[s][1] = 0.0;
	ev_has[s][0] = ev_has[s][1] = 0;
}

/*--------------------------------------------------------------------------*/
/* Batched FATES daily step (world_daily_F pass 1, after every zone's daily  */
/* weather): pack each site's boundary conditions (soil adaptor + daylight-  */
/* mean forcing; patch state is what patch_daily_F starts from -- nothing   */
/* else touches a patch before its own patch_daily_F) and run all sites'    */
/* flux sub-steps + dynamics in one call (OpenMP over sites in the backend). */
/*--------------------------------------------------------------------------*/
void veg_host_daily_batch(struct command_line_object *command_line, struct date current_date)
{
	nc_date = current_date;
	int	s, site, n_bad;
	double	resid, tsoil;
	struct veg_time t;
	struct soil_adaptor_out out;
	struct patch_object *patch;
	struct zone_object *zone;

	double	w0, w1;
	if (smap == NULL)
		return;
	w0 = wall_now();
	fill_time(current_date, &t);
	veg_set_time(&t);
	last_julday = julday(current_date);
	/* -demog_nfun: last year's totals per site (written on the first day of a new year) */
	if (nfun_on && (fnfun != NULL) && (current_date.year != nfun_year)) {
		if (nfun_year > 0)
			for (s = 0; s < nsites; s++) {
				double *q = &nu_yr[s * NU_NV];
				fprintf(fnfun, "%ld,%d,%.5f,%.5f,%.4f,%.4f,%.5f,%.6f\n", nfun_year, site_patch[s][0].ID,
					q[0], q[1], (q[0] > 0.0) ? q[2] / q[0] : -1.0, (q[1] > 0.0) ? q[3] / q[1] : -1.0,
					q[4], (q[6] > 0.0) ? q[5] / q[6] : 0.0);
				memset(q, 0, NU_NV * sizeof(double));
			}
		nfun_year = current_date.year;
	}
	/* -demog_nmine: last year's totals per site (written on the first day of a new year) */
	if ((nmine_on || nforage_on) && (fnmine != NULL) && (current_date.year != nmine_year)) {
		if (nmine_year > 0)
			for (s = 0; s < nsites; s++) {
				fprintf(fnmine, "%ld,%d,%.5f,%.5f,%.5f,%.3f,%.5f,%.5f\n", nmine_year, site_patch[s][0].ID,
					nm_dem_yr[s], nm_n_yr[s], nm_c_yr[s], nm_som_n[s], nf_dem_yr[s], nf_n_yr[s]);
				nm_dem_yr[s] = nm_n_yr[s] = nm_c_yr[s] = 0.0;
				nf_dem_yr[s] = nf_n_yr[s] = 0.0;
			}
		nmine_year = current_date.year;
	}

	for (s = 0; s < nsites; s++) {
		site = s + 1;
		patch = site_patch[s];
		zone = site_zone[s];
		/* patch_daily_F sets patch Tsoil from the zone at its start */
		tsoil = (command_line[0].surface_energy_flag == 0) ? zone[0].metv.tsoil : patch[0].Tsoil;
		memset(&site_bc[s], 0, sizeof(struct veg_bc));
		soil_bc(patch, site, &site_bc[s], &out, tsoil);
		atm_bc(site_basin[s], zone, patch, current_date, &site_bc[s]);

		/*--- soil-adaptor mass check ---*/
		resid = fabs(out.col_water - out.ref_water);
		sum_resid += resid;
		n_site_days++;
		if (resid > VH_MASS_TOL) {
			n_resid_fail++;
			if (n_resid_fail <= 10)
				fprintf(stderr, "FATES host: mass check %ld-%02ld-%02ld patch %d: adaptor %.9f "
					"RHESSys %.9f m\n", current_date.year, current_date.month,
					current_date.day, patch[0].ID, out.col_water, out.ref_water);
		}
		if (resid > max_resid) {
			max_resid = resid;
			max_resid_patch = patch[0].ID;
			max_resid_date = current_date;
		}
		/*--- psi tracking (patch.psi from patch_daily_I vs the adaptor) ---*/
		trk_n += 1.0;
		trk_x += patch[0].psi; trk_y += out.psi_patch_equiv;
		trk_xx += patch[0].psi * patch[0].psi; trk_yy += out.psi_patch_equiv * out.psi_patch_equiv;
		trk_xy += patch[0].psi * out.psi_patch_equiv;
		trk_absdiff += fabs(patch[0].psi - out.psi_patch_equiv);
		trk_maxdiff = max(trk_maxdiff, fabs(patch[0].psi - out.psi_patch_equiv));
		if (fabs(patch[0].psi - out.psi_patch_equiv) <= 0.01)
			trk_close += 1.0;

		n_bad = 0;
		veg_set_bc(&site, &site_bc[s], &n_bad);
		site_nbad[s] = n_bad;
		n_bad_total += n_bad;
		/* mode 3: N uptake RHESSys granted yesterday */
		site_bc[s].n_uptake_nh4 = site_nh4[s];
		site_bc[s].n_uptake_no3 = site_no3[s];
		site_bc[s].n_uptake_mine = (site_mine != NULL) ? site_mine[s] : 0.0;
		site_bc[s].n_uptake_am_frac = (site_amfrac != NULL) ? site_amfrac[s] : 0.0;
		site_bc[s].n_avail = (site_navail != NULL) ? site_navail[s] : 0.0;
		/* Phase 6: today's TEC disturbance, if any */
		resolve_disturbance(s, &site_bc[s]);
		/* mode 3, stream-side patches: the share of today's fresh FATES leaf litter
		   that falls into the channel (stream_litter_frac, as for legacy litterfall) */
		if ((host_mode == 3) && (patch[0].stream_litter_frac > 0.0)) {
			double f = patch[0].stream_litter_frac;
			veg_set_leaf_export(&site, &f);
		}
	}
	/*--- all FATES sites: day + night flux sub-steps + daily dynamics ---*/
	w1 = wall_now();
	veg_do_all(&nsites, site_bc, site_out);
	t_pack += w1 - w0;
	t_fates += wall_now() - w1;
	if (nfun_on)
		for (s = 0; s < nsites; s++) {
			double v[5];
			int k, site1 = s + 1;
			veg_nfun_diag(&site1, v);
			for (k = 0; k < 5; k++) nu_yr[s * NU_NV + k] += v[k];
			nu_yr[s * NU_NV + 5] += site_bc[s].n_avail;
			nu_yr[s * NU_NV + 6] += 1.0;
		}
	for (s = 0; s < nsites; s++) {
		sum_coh += site_out[s].ncohorts;
		sum_pat += site_out[s].npatches;
	}
	n_batch_sd += nsites;
	/* yearly timing line: FATES wall time and mean cohorts per site over the year */
	{
		static double t_yr0 = 0.0, coh_yr0 = 0.0, sd_yr0 = 0.0;
		if ((current_date.month == 12) && (current_date.day == 31)) {
			fprintf(stderr, "FATES host year %ld: FATES step %.1f s wall, mean %.2f cohorts per site\n",
				current_date.year, t_fates - t_yr0,
				(n_batch_sd > sd_yr0) ? (sum_coh - coh_yr0) / (n_batch_sd - sd_yr0) : 0.0);
			t_yr0 = t_fates; coh_yr0 = sum_coh; sd_yr0 = n_batch_sd;
		}
	}
}

/*--------------------------------------------------------------------------*/
/* Start of patch_daily_F: per-patch use of the batch results.              */
/*--------------------------------------------------------------------------*/
void veg_host_daily(struct world_object *world, struct basin_object *basin,
		    struct zone_object *zone, struct patch_object *patch,
		    struct command_line_object *command_line, struct date current_date)
{
	int	site;
	struct veg_bc bc;
	struct soil_adaptor_out out;

	(void) world; (void) basin; (void) zone;
	site = find_site(patch);
	if (site == 0)
		return;					/* non-vegetated patch */

	/*--- cohort output: selected sites on the first of the month (see coh_freq) ---*/
	if ((coh_on != NULL) && coh_on[site - 1] && (current_date.day == 1)
	    && ((coh_freq == 1) || (current_date.month == 1)
		|| ((coh_freq == 0) && (current_date.month == 7)))) {
		static int first = 1;
		int ymd = (int) (current_date.year * 10000 + current_date.month * 100 + current_date.day);
		size_t fl = strlen(cohort_file);
		veg_dump(&site, &patch[0].ID, &ymd, cohort_file, &fl, &first);
		first = 0;
	}

	/*--- modes 2-3: FATES canopy structure drives RHESSys canopy physics ---*/
	if (command_line[0].demog_flag >= 2)
		apply_structure(patch, &site_out[site - 1]);

	/*--- mode 3: FATES litter -> RHESSys litter pools; FATES N budget ---*/
	if (command_line[0].demog_flag == 3)
		fates_litter_and_budget(patch, site,
			site_bc[site - 1].n_uptake_nh4 + site_bc[site - 1].n_uptake_no3);
	site_tf[site - 1] = 0.0;
	site_tleg[site - 1] = 0.0;

	if ((diag != NULL) && (patch == diag_patch)) {
		/* adaptor details for the row (state unchanged since the batch) */
		soil_bc(patch, site, &bc, &out, site_bc[site - 1].tempk[0] - VH_TFRZ);
		write_diag_row(patch, current_date, &site_bc[site - 1], &out, site_nbad[site - 1]);
	}
}

/*--------------------------------------------------------------------------*/
/* FATES transpiration: RHESSys penman_monteith (as the legacy canopy uses)  */
/* with the FATES daylight canopy conductance (incl. leaf boundary layer)    */
/* and FATES canopy-absorbed shortwave, plus the overstory stratum's net     */
/* longwave and aerodynamic conductance from today's legacy canopy step.     */
/* Daylight only, minus the rain time; with -demog_wetcanopy also minus the  */
/* overstory's wet-canopy drying time, as canopy_stratum_daily_F does (the   */
/* default rule omits it, so FATES transpires while the intercepted water    */
/* evaporates). demog_flag 2: rescale every stratum's transpiration demand so the   */
/* patch total equals the FATES value (RHESSys's soil-water supply limits,   */
/* sat/unsat partition and accounting then apply unchanged).                 */
/*--------------------------------------------------------------------------*/
void veg_host_transpiration(struct zone_object *zone, struct patch_object *patch,
			    struct command_line_object *command_line)
{
	int	i, site;
	double	dayl, rain_day, rnet, rate, tf, tleg, f;
	struct veg_out *o;
	struct canopy_strata_object *st, *top;

	site = find_site(patch);
	if (site == 0)
		return;
	o = &site_out[site - 1];
	dayl = zone[0].metv.dayl;
	top = overstory(patch);

	/* legacy demand (cover-weighted, as patch_daily_F sums it) */
	tleg = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		tleg += st[0].cover_fraction * (st[0].transpiration_unsat_zone + st[0].transpiration_sat_zone);
	}

	tf = 0.0;
	if ((o[0].n_sub > 1.5) && (dayl > 1.0) && (top != NULL) && (top[0].ga > 0.0)) {
		/* -demog_diurnal: Penman-Monteith per daylight sub-step with that step's FATES
		   conductance, absorbed shortwave, temperature and VPD; the overstory net
		   longwave and aerodynamic conductance stay daylight means; the rain (and
		   wet-canopy) time is taken evenly from every sub-step */
		int k, nk = (int) (o[0].n_sub + 0.5);
		double avail;
		rain_day = zone[0].rain_duration * dayl / 86400.0;
		if (command_line[0].demog_wetcanopy)
			rain_day += top[0].wet_canopy_time;
		avail = max(dayl - rain_day, 0.0) / (double) nk;
		for (k = 0; k < nk && k < VEG_NSUB_MAX; k++) {
			if (o[0].sub_gc[k] <= 0.0) continue;
			rnet = o[0].sub_swabs[k] + 1000.0 * top[0].Lstar_day / dayl;
			if (rnet <= 0.0) continue;
			rate = penman_monteith(command_line[0].verbose_flag, o[0].sub_t[k],
				zone[0].metv.pa, max(o[0].sub_vpd[k], 0.0), rnet,
				1.0 / o[0].sub_gc[k], 1.0 / top[0].ga, 2);		/* m/s */
			tf += max(rate, 0.0) * avail;
		}
	}
	else if ((dayl > 1.0) && (top != NULL) && (o[0].gc_canopy > 0.0) && (top[0].ga > 0.0)) {
		rnet = o[0].swabs_canopy + 1000.0 * top[0].Lstar_day / dayl;
		if (rnet > 0.0) {
			rate = penman_monteith(command_line[0].verbose_flag, zone[0].metv.tday,
				zone[0].metv.pa, zone[0].metv.vpd_day, rnet,
				1.0 / o[0].gc_canopy, 1.0 / top[0].ga, 2);		/* m/s */
			rain_day = zone[0].rain_duration * dayl / 86400.0;
			/* -demog_wetcanopy: also exclude the overstory's wet-canopy	*/
			/* drying time, as canopy_stratum_daily_F does (default off:	*/
			/* rain time only, the original host rule)			*/
			if (command_line[0].demog_wetcanopy)
				rain_day += top[0].wet_canopy_time;
			tf = max(rate, 0.0) * max(dayl - rain_day, 0.0);
		}
	}
	site_tf[site - 1] = tf;
	site_tleg[site - 1] = tleg;

	if (command_line[0].demog_flag < 2)
		return;
	if (tleg > ZERO) {
		f = tf / tleg;
		for (i = 0; i < patch[0].num_canopy_strata; i++) {
			st = patch[0].canopy_strata[i];
			st[0].transpiration_unsat_zone *= f;
			st[0].transpiration_sat_zone *= f;
		}
	}
	else if ((tf > 0.0) && (top != NULL) && (top[0].cover_fraction > ZERO)) {
		/* no legacy demand to rescale: the overstory draws it, from the
		   saturated zone if the water table is in the root zone */
		if (patch[0].sat_deficit_z > patch[0].rootzone.depth)
			top[0].transpiration_unsat_zone = tf / top[0].cover_fraction;
		else
			top[0].transpiration_sat_zone = tf / top[0].cover_fraction;
	}
}

static void flush_basin_day(void)
{
	if ((fbasin != NULL) && (b_n > 0) && (b_area > 0.0))
		fprintf(fbasin, "%ld,%ld,%ld,%ld,%.6f,%.6f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.4f,%.3f,%.3e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n",
			bdate.year, bdate.month, bdate.day, b_n,
			1000.0 * b_gpp_f / b_area, 1000.0 * b_gpp_l / b_area,		/* gC/m2/day */
			1000.0 * b_tf / b_area, 1000.0 * b_tleg / b_area,		/* mm/day */
			1000.0 * b_tact / b_area, b_lai_f / b_area, b_lai_l / b_area,
			b_btran / b_area, 1000.0 * b_gc / b_area, b_sw / b_area, b_wbmax,
			b_bio / b_area, b_lit / b_area, b_fleaf / b_area, b_fcwd / b_area,
			b_rlit / b_area, b_rlitbg / b_area);
	b_area = b_gpp_f = b_gpp_l = b_tf = b_tleg = b_tact = b_lai_f = b_lai_l = 0.0;
	b_btran = b_gc = b_sw = b_wbmax = b_bio = b_lit = 0.0;
	b_fleaf = b_fcwd = b_rlit = b_rlitbg = 0.0;
	b_n = 0;
}

/*--------------------------------------------------------------------------*/
/* End of patch_daily_F (after the water balance): legacy vs FATES.          */
/*--------------------------------------------------------------------------*/
void veg_host_daily_end(struct zone_object *zone, struct patch_object *patch,
			struct command_line_object *command_line, struct date current_date)
{
	int	i, site;
	long	jd;
	double	gpp_l, lai_l, tact, wb, a;
	struct veg_out *o;
	struct canopy_strata_object *st;

	(void) zone;
	site = find_site(patch);
	if (site == 0)
		return;
	o = &site_out[site - 1];

	if ((command_line_wood_resp > 0.0) || mgmt_host_on) {
		/* wood-decay respiration -> today's litter heterotrophic respiration (after
		   update_decomp has set the decomposition fluxes, before output) */
		double *w = site_wresp[site - 1];
		patch[0].cdf.litr2c_hr += w[0];
		patch[0].cdf.litr4c_hr += w[1];
		patch[0].cdf.litr2c_hr_bg += w[2];
		patch[0].cdf.litr4c_hr_bg += w[3];
		w[0] = w[1] = w[2] = w[3] = 0.0;
	}

	gpp_l = lai_l = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		gpp_l += st[0].cover_fraction * st[0].cdf.psn_to_cpool;
		lai_l += st[0].cover_fraction * st[0].epv.proj_lai;
	}
	tact = patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone;
	if (command_line[0].demog_flag == 3) {
		a = legacy_plant_cn(patch);
		if (site_legacy0[site - 1] < 0.0)
			site_legacy0[site - 1] = a;
		leg_max = max(leg_max, fabs(a - site_legacy0[site - 1]));
	}
	wb = fabs(patch[0].water_balance);
	wb_max = max(wb_max, wb);
	wb_sum += wb;
	wb_n++;
	if (wb > 1.0e-6)
		wb_big++;

	/* basin-mean daily row (area-weighted), written when the day changes */
	jd = julday(current_date);
	if (jd != bday) {
		flush_basin_day();
		bday = jd;
		bdate = current_date;
	}
	a = patch[0].area;
	b_area += a;
	b_n++;
	b_gpp_f += a * (o[0].gpp_day + o[0].gpp_night);
	b_gpp_l += a * gpp_l;
	b_tf += a * site_tf[site - 1];
	b_tleg += a * site_tleg[site - 1];
	b_tact += a * tact;
	b_lai_f += a * o[0].tlai;
	b_lai_l += a * lai_l;
	b_btran += a * o[0].btran;
	b_gc += a * o[0].gc_canopy;
	b_sw += a * o[0].swabs_canopy;
	b_bio += a * o[0].biomass_c;
	b_lit += a * o[0].litter_c;
	b_fleaf += a * o[0].leaf_litter_c;
	b_fcwd += a * o[0].ag_cwd_c;
	b_rlit += a * (patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c
		+ patch[0].litter_cs.litr3c + patch[0].litter_cs.litr4c);
	b_rlitbg += a * (patch[0].litter_cs.litr1c_bg + patch[0].litter_cs.litr2c_bg
		+ patch[0].litter_cs.litr3c_bg + patch[0].litter_cs.litr4c_bg);
	b_wbmax = max(b_wbmax, wb);

	if ((fflux != NULL) && (patch == diag_patch))
		fprintf(fflux, "%ld,%ld,%ld,%d,%d,%d,%.4f,%.4f,%.3f,%.4f,%.4f,%.2f,%.2f,%.6f,%.3f,%.4f,"
			"%.4e,%.4e,%.4e,%.4e,%.4e,%.4e,%.4e,%.4f,%.3e,%.5f,%.5f,%.8e,%.6e,%.6e,%.6e,%.6e,%.3e,%.5e\n",
			current_date.year, current_date.month, current_date.day, patch[0].ID,
			o[0].npatches, o[0].ncohorts, o[0].tlai, o[0].elai, o[0].htop, o[0].laisun,
			o[0].laisha, o[0].rssun, o[0].rssha, o[0].gc_canopy, o[0].swabs_canopy,
			o[0].btran, o[0].gpp_day, o[0].gpp_night, o[0].resp_m, site_tf[site - 1],
			site_tleg[site - 1], tact, gpp_l, lai_l, patch[0].water_balance,
			o[0].biomass_c, o[0].litter_c, o[0].n_stock, o[0].n_uptake_recv,
			o[0].lit_n_lab + o[0].lit_n_cel + o[0].lit_n_lig, o[0].mb_n_uptake * 1000.0,
			o[0].mb_n_frag * 1000.0, o[0].mb_n_err, o[0].ncap);
}

/*--------------------------------------------------------------------------*/
void veg_host_finish(struct command_line_object *command_line)
{
	(void) command_line;
	if (diag != NULL) {
		fclose(diag);
		diag = NULL;
	}
	flush_basin_day();
	if (fbasin != NULL) { fclose(fbasin); fbasin = NULL; }
	if (fflux != NULL) { fclose(fflux); fflux = NULL; }
	if (fncomp != NULL) { fclose(fncomp); fncomp = NULL; }
	if (fnmine != NULL) { fclose(fnmine); fnmine = NULL; }
	if (fnfun != NULL) { fclose(fnfun); fnfun = NULL; }
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host N/litter (mode 3, area-weighted site means per day): uptake "
			"granted %.4f gN/m2, received by FATES %.4f; symbiotic N fixation %.5f gN/m2; litter to RHESSys %.4f gC/m2, %.5f gN/m2; "
			"FATES N budget |dN - (uptake + fixation - litter N - efflux N)| max %.3e mean %.3e kgN/m2 (%ld site-days); "
			"legacy strata C+N max change %.3e kg/m2\n",
			tot_area_days ? tot_up / tot_area_days : 0.0, tot_area_days ? tot_recv / tot_area_days : 0.0,
			tot_area_days ? tot_nfix / tot_area_days : 0.0,
			tot_area_days ? tot_litc / tot_area_days : 0.0, tot_area_days ? tot_litn / tot_area_days : 0.0,
			nb_max, nb_n ? nb_sum / nb_n : 0.0, nb_n, leg_max);
	if (command_line_wood_resp > 0.0)
		fprintf(stderr, "FATES host wood decay (-demog_wood_resp %.3f): %.2f of %.2f kgC/m2 of CWD fragments "
			"respired (site-area-weighted, whole run)\n", command_line_wood_resp,
			tot_area_days ? tot_wresp / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0,
			tot_area_days ? tot_wood / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0);
	if (tot_slfrag > 0.0)
		fprintf(stderr, "FATES host management slash_resp: %.3f kgC/m2 of slash CWD fragments respired (of %.3f kgC/m2 of "
			"CWD fragments while slash was on site; area sums over sites)\n", tot_slresp, tot_slfrag);
	if ((command_line[0].demog_flag == 3) && !command_line[0].demog_nneed && (command_line[0].demog_ncomp_need > 0.0))
		fprintf(stderr, "FATES host growth-need competition bid (-demog_ncomp_need %.2f): bid %.5f gN/m2/day (site mean)\n",
			command_line[0].demog_ncomp_need, nc_days ? 1000.0 * nc_bid_sum / nc_days : 0.0);
	if ((command_line[0].demog_flag == 3) && !command_line[0].demog_nneed && ((command_line[0].demog_ncomp > 1.0) || (command_line[0].demog_ncomp_need > 0.0)))
		fprintf(stderr, "FATES host competition-only plant N demand (-demog_ncomp %.2f): %ld site-days, N-limited %.3f; "
			"site means gN/m2/day: claim %.5f, plant share %.5f, uptake %.5f, share left in soil %.5f, "
			"potential immobilization %.5f, immobilization allowed %.5f\n", command_line[0].demog_ncomp, nc_days,
			nc_days ? nc_lim_days / (double) nc_days : 0.0, nc_days ? 1000.0 * nc_claim_sum / nc_days : 0.0,
			nc_days ? 1000.0 * nc_share_sum / nc_days : 0.0, nc_days ? 1000.0 * nc_up_sum / nc_days : 0.0,
			nc_days ? 1000.0 * nc_held_sum / nc_days : 0.0, nc_days ? 1000.0 * nc_pimmob_sum / nc_days : 0.0,
			nc_days ? 1000.0 * nc_immob_sum / nc_days : 0.0);
	if ((command_line[0].demog_flag == 3) && command_line[0].demog_nneed)
		fprintf(stderr, "FATES host plant-priority N (-demog_nneed): %ld site-days, growth-need priority "
			"%.4f of %.4f gN/m2/day granted (site means)\n", nn_days,
			nn_days ? 1000.0 * nn_prio_sum / nn_days : 0.0, nn_days ? 1000.0 * nn_up_sum / nn_days : 0.0);
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host disturbance (TEC events on FATES sites): %ld site fire events, "
			"%ld site harvests, %ld site thinnings, %ld WMFire site fires (%.1f ha burned, %ld dropped for TEC events); burned %.2f gC/m2 %.4f gN/m2, harvested wood %.2f gC/m2 %.4f gN/m2 "
			"(site-area-weighted totals over the run); max FATES patch-resize N error %.3e kg/m2; "
			"FATES's own N balance error max %.3e kg/m2, host residual after adding it max %.3e\n",
			n_fire_events, n_harvest_events, n_thin_events, n_wm_events, wm_area_burned * 1.0e-4, n_wm_dropped,
			tot_area_days ? tot_firec / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0,
			tot_area_days ? tot_firen / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0,
			tot_area_days ? tot_harvc / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0,
			tot_area_days ? tot_harvn / (tot_area_days / max(nb_n / (double) max(nsites, 1), 1.0)) : 0.0,
			resize_max, err_max, res_err_max);
	if (litter_direct)
		fprintf(stderr, "FATES host -demog_litter_direct: %.4f of litter C filed into shielded cellulose (litr3); "
			"labile N fell back to C-proportional on %ld of %ld fine-litter filings; "
			"max |filed - FATES litter flux| %.3e gC/m2/day, %.3e gN/m2/day\n",
			ld_c ? ld_c3 / ld_c : 0.0, ld_nfall, ld_nall, ld_cerr, ld_nerr);
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host leaf litter into streams (stream-side patches, stream_litter_frac): "
			"%.5f gC/m2/day, %.6f gN/m2/day (basin-area mean over the run)\n",
			tot_area_days ? tot_streamc / tot_area_days : 0.0, tot_area_days ? tot_streamn / tot_area_days : 0.0);
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host litter split (surface vs below ground) vs FATES merged flux: "
			"max error %.3e g/m2/day; root efflux delivered to below-ground labile litter "
			"%.5f gC/m2/day, %.6f gN/m2/day (site-area mean)\n", split_err_max,
			tot_area_days ? tot_effc / tot_area_days : 0.0, tot_area_days ? tot_effn / tot_area_days : 0.0);
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host N budget detail: %ld site-days > 1e-9 kgN/m2; worst patch %d: "
			"dN %.6f recv %.6f litterN %.6f | FATES record uptake %.6f frag %.6f gN/m2; "
			"max |dN - FATES record| %.3e kgN/m2\n", nb_big, nb_max_patch, nb_max_d, nb_max_recv,
			nb_max_lit, nb_max_mbup, nb_max_mbfrag, nb_max_vs_fates);
	fprintf(stderr, "FATES host timing: FATES step (all sites) %.1f s, boundary-condition packing %.1f s; "
		"mean %.2f FATES patches, %.2f cohorts per site\n",
		t_fates, t_pack, (n_batch_sd > 0) ? sum_pat / n_batch_sd : 0.0,
		(n_batch_sd > 0) ? sum_coh / n_batch_sd : 0.0);
	fprintf(stderr, "FATES host water balance (patch_daily_F patch.water_balance, sites): "
		"max |wb| = %.3e m, mean %.3e m, %ld of %ld site-days > 1e-6 m\n",
		wb_max, wb_n ? wb_sum / wb_n : 0.0, wb_big, wb_n);
	fprintf(stderr, "FATES host summary: %d sites, %ld site-days; soil-adaptor mass check "
		"max |resid| = %.3e m", nsites, n_site_days, max_resid);
	if (max_resid_patch >= 0)
		fprintf(stderr, " (patch %d, %ld-%02ld-%02ld)", max_resid_patch,
			max_resid_date.year, max_resid_date.month, max_resid_date.day);
	fprintf(stderr, ", mean %.3e m, %ld site-days > %.0e m; bc_in validation failures: %ld\n",
		n_site_days ? sum_resid / n_site_days : 0.0, n_resid_fail, VH_MASS_TOL, n_bad_total);
	if (trk_n > 1.0) {
		double vx = trk_xx / trk_n - pow(trk_x / trk_n, 2.0);
		double vy = trk_yy / trk_n - pow(trk_y / trk_n, 2.0);
		double cxy = trk_xy / trk_n - (trk_x / trk_n) * (trk_y / trk_n);
		fprintf(stderr, "FATES host psi tracking: patch.psi vs adaptor (same curve, rebuilt "
			"patch.S): r = %.4f, mean |diff| = %.4f MPa, max %.4f MPa, %.1f%% within 0.01 MPa\n",
			(vx > 0.0 && vy > 0.0) ? cxy / sqrt(vx * vy) : 1.0, trk_absdiff / trk_n,
			trk_maxdiff, 100.0 * trk_close / trk_n);
	}
	veg_clean();
	free(smap); smap = NULL;
	free(site_zi); site_zi = NULL;
	free(site_out); site_out = NULL;
	free(site_pid); site_pid = NULL;
	free(site_zid); site_zid = NULL;
	free(site_inv); site_inv = NULL;
	free(wm_ev); wm_ev = NULL;
	free(site_hid); site_hid = NULL;
	free(site_patch); free(site_zone); free(site_basin); free(site_bc); free(site_nbad);
	free(ev_rem); free(ev_kill); free(ev_has); ev_rem = NULL; ev_kill = NULL; ev_has = NULL;
	site_patch = NULL; site_zone = NULL; site_basin = NULL; site_bc = NULL; site_nbad = NULL;
	free(site_tf); site_tf = NULL;
	free(site_tleg); site_tleg = NULL;
	free(site_nh4); free(site_no3); free(site_nprev); free(site_legacy0);
	free(site_mine); free(nm_dem_yr); free(nm_n_yr); free(nm_c_yr); free(nm_som_n);
	site_mine = nm_dem_yr = nm_n_yr = nm_c_yr = nm_som_n = NULL;
	free(site_amboost); free(site_amfrac); free(nf_dem_yr); free(nf_n_yr);
	site_amboost = site_amfrac = nf_dem_yr = nf_n_yr = NULL;
	free(site_navail); free(nu_yr); site_navail = nu_yr = NULL;
	site_nh4 = site_no3 = site_nprev = site_legacy0 = NULL;
	free(site_wresp); site_wresp = NULL;
	free(site_slash); site_slash = NULL; free(site_slash_f); site_slash_f = NULL; free(site_rsv); site_rsv = NULL; free(site_sroot); site_sroot = NULL;
}
