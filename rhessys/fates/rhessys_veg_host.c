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
/* Diagnostics: one patch's daily boundary conditions (the first site) are */
/* written to <output prefix>_fates_bc.csv.                                 */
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
/* management slash_resp: today's slash respiration per site (kgC/m2: surface cel, lig;
   below-ground cel, lig), booked as litter heterotrophic respiration at end of day */
static double		(*site_wresp)[4] = NULL;
static double		cwd_frac[2] = {0.0, 0.0};
/* management slash_resp (rhessys_fates_mgmt): slash CWD C still on site per site (kgC/m2) and its respired
   share; stump root reserves read from a restart (pushed to FATES after the driver file is read) */
static double		*site_slash = NULL, *site_slash_f = NULL, (*site_rsv)[64] = NULL;
static int		mgmt_host_on = 0, rsv_restored = 0;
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
/* -demog_litter_direct (2026-12-14): today's FATES CWD (all of it, unfragmented) goes to the legacy CWD
   pools of the patch's largest-cover tree stratum (cs.cwdc / cwdc_bg, ns.cwdn / cwdn_bg); patch_daily_I
   fragments it at the legacy kfrag. A patch with no tree stratum files it as litter (file_litter). */
static int		cwd_host = 0;
static double		tot_cwdhost_c = 0.0;
static int		host_rootcap = 0;	/* -demog_legacy_roots: FATES roots only in the RHESSys root zone */
static int		host_rootdyn = 0;	/* -demog_legacy_roots: root depth from FATES root C (legacy equation) */
static int		host_nsub = 1;		/* settings daylight_substeps */
static int		host_leb = 0;		/* settings leaf_energy_balance */
static double		leb_dt_sum = 0.0, leb_dt_min = 1.0e9, leb_dt_max = -1.0e9, leb_resid_max = 0.0,
			leb_pass_sum = 0.0, leb_step_n = 0.0, leb_t_le = 0.0, leb_t_pm = 0.0;
static long		leb_sd = 0;		/* site-days with the leaf energy balance */
static int		host_grad = 0;		/* settings ground_radiation fates */
static double		gr_top = 0.0, gr_leg = 0.0, gr_fat = 0.0;	/* area x shortwave (kJ/day): above canopy, at the ground legacy / FATES */
static long		gr_n = 0, gr_skip = 0;	/* site-days replaced / kept legacy (no valid FATES transmittance) */
static int		host_canopy = 0;	/* settings canopy_radiation_water fates */
static int		host_evg_on = 0;	/* settings evergreen_seasonal */
static double		host_evg[5];		/* drop fraction, drop day, drop days, flush day, flush days */
static double		(*site_ktop)[3] = NULL;	/* per site today: direct, diffuse light above the canopy (kJ/m2/day), valid flag */
static double		cn_leg = 0.0, cn_fat = 0.0, cn_top = 0.0, cn_cov = 0.0, cn_area = 0.0;	/* diagnostics (area x kJ/day; area x cover) */
static long		cn_n = 0;
double	compute_ra_overstory(int, double, double *, double, double, double, double *);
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
static long		bday = -1;
static struct date	bdate;
static double		b_rx, b_area, b_gpp_f, b_gpp_l, b_tf, b_tleg, b_tact, b_lai_f, b_lai_l,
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
	/* -demog_legacy_roots (2026-12-10, user: "Copy legacy exactly"): each    */
	/* vegetated stratum's root depth from legacy update_rooting_depth     */
	/* (Arora & Boer eqn 11) with the FATES site root C (kgC/m2: fine root */
	/* + belowground sapwood and structure of all cohorts) in place of     */
	/* frootc + live_crootc + dead_crootc: TREE 3 (2 rootc / stem_density) */
	/* ^root_growth_direction / root_distrib_parm, others without the stem */
	/* density; capped at epc.max_root_depth and effective soil depth      */
	/* - 0.0001, floored at 0; not updated when rootc <= 0, as legacy.     */
	/* patch_daily_I / _F take the patch depth as the strata maximum and   */
	/* move rz <-> unsat water as roots grow or die back (legacy code); the */
	/* N access fraction and -demog_legacy_roots follow.                        */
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
	return(site_slash_f[site - 1] * sh);
}

/* -> the patch's tree stratum with the largest cover (legacy CWD pools live there), or NULL */
static struct canopy_strata_object *cwd_stratum(struct patch_object *patch)
{
	struct canopy_strata_object *best = NULL, *st;
	int l, k;
	for (l = 0; l < patch[0].num_layers; l++)
		for (k = 0; k < patch[0].layers[l].count; k++) {
			st = patch[0].canopy_strata[patch[0].layers[l].strata[k]];
			if ((st->defaults[0][0].epc.veg_type == TREE) && (st->cover_fraction > ZERO)
			    && ((best == NULL) || (st->cover_fraction > best->cover_fraction)))
				best = st;
		}
	return(best);
}

/* rx_fire under -demog_litter_direct: the fire also burns the host's dead fuel, which this flag keeps out
   of FATES. Today's event of the site (burned fraction f, fine-fuel share fb) consumes
   (a) f x 0.339 of the above-ground legacy CWD of every tree stratum (legacy CONSUME rule, as
       compute_fire_effects; below-ground CWD does not burn), to fe.m_cwdc/n_to_atmos, and
   (b) f x fb of the surface litter litr1-4 (C and N), through update_litter_soil_mortality as the
       WMFire host fire does.
   Called before today's litter handoff, so today's FATES fire debris is not burned again. */
static double	tot_rx_cwdc = 0.0, tot_rx_cwdn = 0.0, tot_rx_litc = 0.0, tot_rx_litn = 0.0;
static double	tot_wm_cwdc = 0.0, tot_wm_cwdn = 0.0;	/* WMFire on legacy CWD (-demog_litter_direct) */
static long	n_rx_host = 0;
static void rx_host_burn(struct patch_object *patch, int site)
{
	void update_litter_soil_mortality(struct cdayflux_patch_struct *, struct ndayflux_patch_struct *,
		struct soil_c_object *, struct soil_n_object *, struct litter_c_object *,
		struct litter_n_object *, struct fire_litter_soil_loss_struct);
	double v[2], f, fb, dc, dn, lc0, ln0, lc1, ln1;
	struct canopy_strata_object *st;
	struct fire_litter_soil_loss_struct L;
	int l, k;
	veg_mgmt_rxfire(&site, v);
	f = min(max(v[0], 0.0), 1.0);
	fb = min(max(v[1], 0.0), 1.0);
	if (f <= 0.0)
		return;
	n_rx_host++;
	for (l = 0; l < patch[0].num_layers; l++)
		for (k = 0; k < patch[0].layers[l].count; k++) {
			st = patch[0].canopy_strata[patch[0].layers[l].strata[k]];
			if ((st->defaults[0][0].epc.veg_type != TREE) || (st->cover_fraction <= ZERO))
				continue;
			dc = f * 0.339 * max(st->cs.cwdc, 0.0);
			dn = f * 0.339 * max(st->ns.cwdn, 0.0);
			st->cs.cwdc -= dc;
			st->ns.cwdn -= dn;
			st->fe.m_cwdc_to_atmos += dc;
			st->fe.m_cwdn_to_atmos += dn;
			/* per m2 of patch: the stratum pools are per m2 of its cover */
			patch[0].fire_c_veg_consumed += st->cover_fraction * dc;
			patch[0].fire_n_veg_consumed += st->cover_fraction * dn;
			tot_rx_cwdc += patch[0].area * st->cover_fraction * dc;
			tot_rx_cwdn += patch[0].area * st->cover_fraction * dn;
		}
	lc0 = patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c + patch[0].litter_cs.litr3c + patch[0].litter_cs.litr4c;
	ln0 = patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n;
	memset(&L, 0, sizeof(L));
	L.loss_litr1c = L.loss_litr2c = L.loss_litr3c = L.loss_litr4c = f * fb;
	L.loss_litr1n = L.loss_litr2n = L.loss_litr3n = L.loss_litr4n = f * fb;
	update_litter_soil_mortality(&(patch[0].cdf), &(patch[0].ndf), &(patch[0].soil_cs),
		&(patch[0].soil_ns), &(patch[0].litter_cs), &(patch[0].litter_ns), L);
	lc1 = patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c + patch[0].litter_cs.litr3c + patch[0].litter_cs.litr4c;
	ln1 = patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n;
	patch[0].fire.litter_c_consumed += lc0 - lc1;
	patch[0].fire.litter_n_consumed += ln0 - ln1;
	tot_rx_litc += patch[0].area * (lc0 - lc1);
	tot_rx_litn += patch[0].area * (ln0 - ln1);
}

static void fates_litter_and_budget(struct patch_object *patch, int site, double given)
{
	double	litn, res, res2, exp_n = 0.0;
	struct veg_out *o = &site_out[site - 1];

	/* surface fragments (leaves, above-ground CWD, seeds) -> forest-floor
	   litter; fine roots + below-ground CWD -> RHESSys below-ground litter
	   (decomposed by update_decomp_root) */
	if (litter_direct && mgmt_host_on)
		rx_host_burn(patch, site);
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
			struct canopy_strata_object *cst = cwd_host ? cwd_stratum(patch) : NULL;
			for (k = 0; k < 3; k++) { c[k] = LD(k, 2, 0); n[k] = LD(k, 2, 1); }	/* AG CWD */
			for (k = 0, r = 0.0; k < 3; k++) { r += fs * c[k]; c[k] *= 1.0 - fs; }
			site_wresp[site - 1][0] += r / 1000.0;
			tot_slresp += patch[0].area * r / 1000.0;
			if (cst != NULL) {	/* unfragmented, to the legacy CWD pool */
				cst->cs.cwdc += (c[0] + c[1] + c[2]) / 1000.0 / cst->cover_fraction;
				cst->ns.cwdn += (n[0] + n[1] + n[2]) / 1000.0 / cst->cover_fraction;
				tot_cwdhost_c += patch[0].area * (c[0] + c[1] + c[2]) / 1000.0;
			}
			else
			file_litter(c, n, 0, sc, sn);
			for (k = 0; k < 3; k++) { c[k] = LD(k, 3, 0); n[k] = LD(k, 3, 1); }	/* fine roots */
			file_litter(c, n, 1, bc, bn);
			for (k = 0; k < 3; k++) { c[k] = LD(k, 4, 0); n[k] = LD(k, 4, 1); }	/* BG CWD */
			for (k = 0, r = 0.0; k < 3; k++) { r += fs * c[k]; c[k] *= 1.0 - fs; }
			site_wresp[site - 1][2] += r / 1000.0;
			tot_slresp += patch[0].area * r / 1000.0;
			if (fs > 0.0) tot_slfrag += patch[0].area * fr / 1000.0;
			if (cst != NULL) {
				cst->cs.cwdc_bg += (c[0] + c[1] + c[2]) / 1000.0 / cst->cover_fraction;
				cst->ns.cwdn_bg += (n[0] + n[1] + n[2]) / 1000.0 / cst->cover_fraction;
				tot_cwdhost_c += patch[0].area * (c[0] + c[1] + c[2]) / 1000.0;
			}
			else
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
	if (mgmt_host_on && !litter_direct) {
		/* management slash_resp without -demog_litter_direct: the slash share of the C of today's
		   CWD fragments (above + below ground) is respired instead of entering RHESSys's cellulose /
		   lignin litter; all the wood N still enters, so the litter that does is N-richer. */
		double src[10], x[4], *w = site_wresp[site - 1], f;
		veg_litter_src(&site, src);		/* gC/m2/day; [2] AG CWD, [4] BG CWD */
		f = slash_share(site, (src[2] + src[4]) / 1000.0);
		if (f > 0.0) tot_slfrag += patch[0].area * (src[2] + src[4]) / 1000.0;
		tot_slresp += patch[0].area * f * (src[2] + src[4]) / 1000.0;
		x[0] = f * src[2] * cwd_frac[0] / 1000.0;
		x[1] = f * src[2] * cwd_frac[1] / 1000.0;
		x[2] = f * src[4] * cwd_frac[0] / 1000.0;
		x[3] = f * src[4] * cwd_frac[1] / 1000.0;
		patch[0].litter_cs.litr2c -= x[0];
		patch[0].litter_cs.litr4c -= x[1];
		patch[0].litter_cs.litr2c_bg -= x[2];
		patch[0].litter_cs.litr4c_bg -= x[3];
		w[0] += x[0]; w[1] += x[1]; w[2] += x[2]; w[3] += x[3];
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
	patch[0].ndf.sminn_to_npool = u;
	no3 = min(max(patch[0].soil_ns.nitrate, 0.0), u);
	site_no3[site - 1] = 1000.0 * no3;
	site_nh4[site - 1] = 1000.0 * (u - no3);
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
	if (host_rootcap) {	/* -demog_legacy_roots: only the layers above the RHESSys root zone depth */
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

/* settings evergreen_seasonal: today's elongation factor of the evergreen PFTs, as the
   legacy evergreen phenology (epc.leaf_turnover dropped over epc.ndays_litfall days from
   epc.day_leafoff, regrown over the flush days): 1 from the end of the flush
   to the drop, falling linearly to 1 - drop fraction over the drop, held through winter,
   rising linearly back to 1 over the flush. yday = day of year (1-366); < 0 = off */
static double evg_elong(int yday)
{
	double	f = host_evg[0];
	int	d0 = (int) host_evg[1], nd = (int) host_evg[2], f0 = (int) host_evg[3], nf = (int) host_evg[4];

	if (!host_evg_on) return(-1.0);
	if ((yday >= d0) && (yday < d0 + nd)) return(1.0 - f * (double) (yday - d0 + 1) / (double) nd);
	if ((yday >= d0 + nd) || (yday < f0)) return(1.0 - f);
	if (yday < f0 + nf) return(1.0 - f + f * (double) (yday - f0 + 1) / (double) nf);
	return(1.0);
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

	/* settings daylight_substeps / leaf_energy_balance (rhessys_fates.F90 daylight_steps) */
	bc[0].n_sub = (double) host_nsub;
	bc[0].leb = (double) host_leb;
	bc[0].cz_a = sin(phi) * sin(delta);
	bc[0].cz_b = cos(phi) * cos(delta);
	bc[0].hhalf = H;
	bc[0].tmax = zone[0].metv.tmax + VH_TFRZ;
	bc[0].tmin = zone[0].metv.tmin + VH_TFRZ;
	bc[0].ldown = (dayl > 1.0) ? 1000.0 * zone[0].Ldown_day / dayl : 0.0;
	bc[0].evg_elong = evg_elong((int) doy0 + 1);
	bc[0].ga = 0.0;
	if (host_leb) {
		/* overstory aerodynamic conductance as canopy_stratum_daily_F computes it for the
		   top layer (compute_ra_overstory with today's wind; stability correction 1) */
		struct canopy_strata_object *top = overstory(patch);
		if ((top != NULL) && (top[0].epv.height > 0.0) && (patch[0].num_layers > 0)) {
			double u = zone[0].wind, gdum = 0.0;
			double ra = compute_ra_overstory(0, top[0].defaults[0][0].wind_attenuation_coeff, &u,
				zone[0].base_stations[0][0].screen_height, top[0].epv.height,
				patch[0].layers[0].base, &gdum);
			if (ra > 0.0)
				bc[0].ga = 1.0 / ra;
		}
	}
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
	        && (sz != (int) offsetof(struct veg_out, gr_tdd))
	        && (sz != (int) offsetof(struct veg_out, cr_cover))
	        && (sz != (int) offsetof(struct veg_out, n_fix))
	        && (sz != (int) offsetof(struct veg_out, resp_excess)))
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
		       fluxes, zero-filled here); pre-fixation sidecars stop before n_fix;
		       pre-resp_excess sidecars stop before resp_excess (recomputed daily) */
		    || (fread(&site_out[s], (size_t) sz, 1, f) != 1)
		    || (fread(&site_nh4[s], sizeof(double), 1, f) != 1)
		    || (fread(&site_no3[s], sizeof(double), 1, f) != 1)) {
			fprintf(stderr, "FATAL ERROR: FATES host restart %s: site %d (patch %d) mismatch\n",
				file, s + 1, site_pid[s]);
			exit(EXIT_FAILURE);
		}
	}
	{	/* optional management block (older sidecars end here: no slash, no reserves) */
		char tag[8];
		if ((fread(tag, 1, 8, f) == 8) && (memcmp(tag, "MGMT0001", 8) == 0)) {
			for (s = 0; s < nsites; s++)
				if ((fread(&site_slash[s], sizeof(double), 1, f) != 1)
				    || (fread(&site_slash_f[s], sizeof(double), 1, f) != 1)
				    || (fread(site_rsv[s], sizeof(double), 64, f) != 64)) {
					fprintf(stderr, "FATAL ERROR: FATES host restart %s: truncated MGMT block\n", file);
					exit(EXIT_FAILURE);
				}
			rsv_restored = 1;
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
/*--------------------------------------------------------------------------*/
/* -demog_inv_legacy: the inventory stands are matched to each patch's      */
/* legacy vegetation at the cold start (rhessys_fates.F90 legacy_match_*).  */
/* Per site, from the vegetated legacy strata of the start state, weighted  */
/* by cover fraction (kg/m2): wood C (live + dead stem and coarse root),     */
/* peak leaf C (leaf + store + transfer), non-structural C (cpool, every     */
/* store and transfer pool, growth-respiration store and transfer) and       */
/* non-structural N (npool, retransn, every store and transfer pool); the    */
/* site starts leaves-off when its largest stratum is deciduous with no      */
/* leaf C. After the cold start the host writes <prefix>_fates_legacy_init.csv.*/
/*--------------------------------------------------------------------------*/
static void legacy_match_send(struct date d0)
{
	int	s, i, doy, *off;
	double	*v, f, cmax;
	struct canopy_strata_object *st, *big;
	struct date jan1;

	off = calloc(nsites, sizeof(int));
	v = calloc(4 * (size_t) nsites, sizeof(double));
	if ((off == NULL) || (v == NULL)) {
		fprintf(stderr, "FATAL ERROR: -demog_inv_legacy: out of memory\n");
		exit(EXIT_FAILURE);
	}
	jan1 = d0; jan1.month = 1; jan1.day = 1;
	doy = (int) (julday(d0) - julday(jan1)) + 1;
	for (s = 0; s < nsites; s++) {
		big = NULL; cmax = -1.0;
		for (i = 0; i < site_patch[s][0].num_canopy_strata; i++) {
			st = site_patch[s][0].canopy_strata[i];
			if (st[0].defaults[0][0].epc.veg_type == NON_VEG)
				continue;
			f = st[0].cover_fraction;
			v[4*s+0] += f * (st[0].cs.live_stemc + st[0].cs.dead_stemc + st[0].cs.live_crootc + st[0].cs.dead_crootc);
			v[4*s+1] += f * (st[0].cs.leafc + st[0].cs.leafc_store + st[0].cs.leafc_transfer);
			v[4*s+2] += f * (st[0].cs.cpool + st[0].cs.leafc_store + st[0].cs.leafc_transfer
				+ st[0].cs.frootc_store + st[0].cs.frootc_transfer
				+ st[0].cs.livestemc_store + st[0].cs.livestemc_transfer
				+ st[0].cs.deadstemc_store + st[0].cs.deadstemc_transfer
				+ st[0].cs.livecrootc_store + st[0].cs.livecrootc_transfer
				+ st[0].cs.deadcrootc_store + st[0].cs.deadcrootc_transfer
				+ st[0].cs.gresp_store + st[0].cs.gresp_transfer);
			v[4*s+3] += f * (st[0].ns.npool + st[0].ns.retransn + st[0].ns.leafn_store + st[0].ns.leafn_transfer
				+ st[0].ns.frootn_store + st[0].ns.frootn_transfer
				+ st[0].ns.livestemn_store + st[0].ns.livestemn_transfer
				+ st[0].ns.deadstemn_store + st[0].ns.deadstemn_transfer
				+ st[0].ns.livecrootn_store + st[0].ns.livecrootn_transfer
				+ st[0].ns.deadcrootn_store + st[0].ns.deadcrootn_transfer);
			if (f > cmax) { cmax = f; big = st; }
		}
		off[s] = (big != NULL) && (big[0].defaults[0][0].epc.phenology_type == DECID) && (big[0].cs.leafc <= 0.0);
	}
	veg_legacy_match(&nsites, &doy, off, v);
	free(off); free(v);
}

static void legacy_match_report(const char *prefix)
{
	int	s, i;
	double	*r, sum[10] = {0};
	char	path[FILEPATH_LEN + 64];
	FILE	*f;

	r = calloc(10 * (size_t) nsites, sizeof(double));
	if (r == NULL) {
		fprintf(stderr, "FATAL ERROR: -demog_inv_legacy: out of memory\n");
		exit(EXIT_FAILURE);
	}
	veg_legacy_result(&nsites, r);
	sprintf(path, "%s_fates_legacy_init.csv", prefix);
	if ((f = fopen(path, "w")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot write %s\n", path);
		exit(EXIT_FAILURE);
	}
	fprintf(f, "patchID,inv_wood_c,density_factor,wood_c,legacy_wood_c,legacy_leaf_c,trim_wanted,leaf_c_full,"
		"store_c,legacy_store_c,store_n,legacy_store_n\n");
	for (s = 0; s < nsites; s++) {
		double *x = r + 10 * s;
		fprintf(f, "%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", site_pid[s],
			x[0], x[1], x[2], x[0] * x[1], x[3], x[4], x[5], x[6], x[7], x[8], x[9]);
		for (i = 0; i < 10; i++) sum[i] += x[i] / nsites;
	}
	fclose(f);
	fprintf(stderr, "FATES host: inventory stands matched to the legacy vegetation (-demog_inv_legacy), site means: "
		"wood C %.3f -> %.3f kg/m2 (density x%.3f), peak leaf C %.3f (legacy %.3f), storage C %.3f (legacy %.3f), "
		"storage N %.4f (legacy %.4f); %s\n", sum[0], sum[2], sum[1], sum[5], sum[3], sum[6], sum[7], sum[8], sum[9], path);
	free(r);
}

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
	int	b, h, z, p, s, nlevsoil = VH_NLEVSOIL, nlevdecomp = VH_NLEVDECOMP;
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
	site_ktop = calloc(nsites, sizeof(*site_ktop));
	site_nbad = (int *) calloc(nsites, sizeof(int));
	ev_rem = calloc(nsites, sizeof(*ev_rem));
	ev_kill = calloc(nsites, sizeof(*ev_kill));
	ev_has = calloc(nsites, sizeof(*ev_has));
	if ((site_patch == NULL) || (site_zone == NULL) || (site_basin == NULL) || (site_bc == NULL) || (site_ktop == NULL)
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
	{	/* FATES control switches, before FATES reads its control parameters */
		int sm = command_line[0].demog_trs ? 2 : 1;
		veg_set_regen(&sm);
		if (command_line[0].demog_trs)
			fprintf(stderr, "FATES host: Tree Recruitment Scheme with seedling dynamics (settings regeneration_model trs; fates_trs_* parameters)\n");
		sm = command_line[0].demog_dayl;
		veg_set_dayl(&sm);
		sm = command_line[0].demog_disperse;
		veg_set_disperse(&sm);
		if (command_line[0].demog_disperse)
			fprintf(stderr, "FATES host: seed dispersal between neighbouring sites, %.3f m per flow-table unit (settings disperse_cell)\n",
				command_line[0].demog_disperse_cell);
		if (command_line[0].demog_dayl)
			fprintf(stderr, "FATES host: day-length factor on photosynthetic capacity (settings daylength_factor)\n");
		if (command_line[0].demog_wetcanopy)
			fprintf(stderr, "FATES host: transpiration excludes the wet-canopy drying time (-demog_wetcanopy)\n");
		host_rootcap = host_rootdyn = command_line[0].demog_legacy_roots;
		host_nsub = command_line[0].demog_nsub;
		host_leb = command_line[0].demog_leb;
		host_grad = command_line[0].demog_grad;
		host_canopy = command_line[0].demog_canopy;
		host_evg_on = command_line[0].demog_evg_on;
		memcpy(host_evg, command_line[0].demog_evg, sizeof(host_evg));
		if (host_evg_on)
			fprintf(stderr, "FATES host: evergreen PFTs drop %.2f of their leaves over %d days from day %d and "
				"regrow them from daily growth over %d days from day %d; continuous evergreen leaf turnover off "
				"(settings evergreen_seasonal)\n", host_evg[0], (int) host_evg[2], (int) host_evg[1],
				(int) host_evg[4], (int) host_evg[3]);
		if (host_canopy)
			fprintf(stderr, "FATES host: canopy shortwave absorption and rain/snow interception from the FATES patches: "
				"strata absorb their PAI share of the FATES canopy absorption, rain and snow on the crown-free part "
				"of each site fall through (settings canopy_radiation_water fates)\n");
		if (host_grad)
			fprintf(stderr, "FATES host: shortwave and PAR at the ground from the FATES patch transmittances, summed "
				"over the FATES patches of each site (settings ground_radiation fates)\n");
		if (host_nsub > 1)
			fprintf(stderr, "FATES host: daylight split into %d flux sub-steps with diurnal light, temperature and VPD (settings daylight_substeps)\n", host_nsub);
		if (host_leb)
			fprintf(stderr, "FATES host: leaf temperature from the canopy energy balance, iterated with FATES photosynthesis; "
				"transpiration = its latent heat flux (settings leaf_energy_balance)\n");
		if (command_line[0].demog_legacy_roots)
			fprintf(stderr, "FATES host: legacy roots: root depth from FATES site root C with the legacy update_rooting_depth "
				"equation (cap epc.max_root_depth), FATES water uptake only above it (-demog_legacy_roots)\n");
		veg_set_min_n(&command_line[0].demog_min_n);
		if (command_line[0].demog_min_n > 0.0)
			fprintf(stderr, "FATES host: cohorts below %.3g stems/ha terminated (settings min_n)\n", command_line[0].demog_min_n);
		veg_set_l2fr_max(&command_line[0].demog_l2fr_max);
		if (command_line[0].demog_l2fr_max > 0.0)
			fprintf(stderr, "FATES host: leaf-to-fineroot ratio capped at %.2f (settings l2fr_max)\n", command_line[0].demog_l2fr_max);
	}
	veg_init(command_line[0].fates_paramfile, &pf_len, inv_mapped ? inv_ctrl : command_line[0].fates_invfile,
		&inv_len, path, &log_len, &nlevsoil, &nlevdecomp, &command_line[0].demog_flag,
		&nsites, &command_line[0].demog_restart);
	{
		int mode = command_line[0].demog_nprod + 2 * command_line[0].demog_nlegacy;
		if (command_line[0].demog_nlegacy)
			fprintf(stderr, "FATES host: plant N claim = potential growth N need + N store refill, no root capacity; "
				"proportional split with immobilization (-demog_nlegacy)\n");
		if (command_line[0].demog_nprod)
			fprintf(stderr, "FATES host: growth N need uses the N:C of the latest daily allocation (-demog_nprod)\n");
		veg_set_ndemand(&mode);
	}
	litter_direct = (command_line[0].demog_flag == 3) && command_line[0].demog_litter_direct;
	cwd_host = litter_direct;
	{
		int f = litter_direct;
		veg_set_litter_direct(&f);
	}
	if (litter_direct)
		fprintf(stderr, "FATES host: fine litter (leaves, seeds, fine roots) into RHESSys litter pools on the day "
			"it falls, legacy filing rules; FATES CWD (unfragmented) into the legacy stratum CWD pools, fragmented at the "
			"legacy kfrag (-demog_litter_direct)\n");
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
	site_no3 = (double *) calloc(nsites, sizeof(double));
	site_nprev = (double *) calloc(nsites, sizeof(double));
	site_legacy0 = (double *) calloc(nsites, sizeof(double));
	site_wresp = calloc(nsites, sizeof(*site_wresp));
	site_slash = (double *) calloc(nsites, sizeof(double));
	site_slash_f = (double *) calloc(nsites, sizeof(double));
	site_rsv = calloc(nsites, sizeof(*site_rsv));
	for (s = 0; s < nsites; s++) {
		site_nprev[s] = -1.0;
		site_legacy0[s] = -1.0;
	}
	if ((site_out == NULL) || (site_tf == NULL) || (site_tleg == NULL) || (site_nh4 == NULL)
	    || (site_no3 == NULL) || (site_nprev == NULL) || (site_legacy0 == NULL) || (site_wresp == NULL)
	    || (site_slash == NULL) || (site_slash_f == NULL) || (site_rsv == NULL)) {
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
		if (command_line[0].demog_inv_legacy)
			legacy_match_send(d0);
		veg_coldstart(site_out);
		if (command_line[0].demog_inv_legacy)
			legacy_match_report((command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	}

	/*--- forest management (mode 3): driver file and/or TEC thinning ---*/
	if (command_line[0].demog_flag == 3) {
		size_t ml = strlen(command_line[0].fates_mgmtfile);
		veg_mgmt_init(command_line[0].fates_mgmtfile, &ml, &nsites, site_pid, site_zid, site_hid);
		mgmt_host_on = (ml > 0);
		if (mgmt_host_on)
			veg_cwd_frac(cwd_frac);
		if (rsv_restored) {
			int one = 1;
			for (s = 0; s < nsites; s++) {
				int si = s + 1;
				veg_mgmt_rsv(&si, &one, site_rsv[s]);
			}
		}
	}

	/*--- diagnostics: the first site, picked before sorting the map ---*/
	diag_patch = smap[0].patch;
	/*--- seed dispersal (settings disperse_cell): site centroids (flow-table x, y x cell size, m) and areas ---*/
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
	/*--- settings browse: browse mortality of small saplings ---*/
	if (command_line[0].demog_browse_rate > 0.0) {
		veg_set_browse(&command_line[0].demog_browse_rate, &command_line[0].demog_browse_height,
			&command_line[0].demog_browse_mask);
		fprintf(stderr, "FATES host: browse mortality %.3g /yr on trees below %.3g m, PFT mask %d (settings browse)\n",
			command_line[0].demog_browse_rate, command_line[0].demog_browse_height, command_line[0].demog_browse_mask);
	}
	/*--- settings suppress: growth-dependent (suppression) mortality ---*/
	if ((command_line[0].demog_supp_gcrit > 0.0) && (command_line[0].demog_supp_npft > 0)) {
		int k;
		veg_set_suppress(&command_line[0].demog_supp_gcrit, &command_line[0].demog_supp_dbhmax,
			&command_line[0].demog_supp_npft, command_line[0].demog_supp_rate, &command_line[0].demog_supp_minlayer);
		fprintf(stderr, "FATES host: suppression mortality rate x (1 - g/%.3g cm/yr), dbh < %.3g cm, canopy layer >= %d, rate by PFT:",
			command_line[0].demog_supp_gcrit, command_line[0].demog_supp_dbhmax, command_line[0].demog_supp_minlayer);
		for (k = 0; k < command_line[0].demog_supp_npft; k++) fprintf(stderr, " %.3g", command_line[0].demog_supp_rate[k]);
		fprintf(stderr, " /yr (settings suppress); the growth running mean is not in the restart (resets to 1 cm/yr)\n");
	}
	/*--- settings mort_disturb: per-site fates_mort_disturb_frac for the listed patches ---*/
	if (command_line[0].demog_mdist_frac >= 0.0) {
		int k, nset = 0;
		for (s = 0; s < nsites; s++)
			for (k = 0; k < command_line[0].demog_mdist_n; k++)
				if (smap[s].patch[0].ID == command_line[0].demog_mdist_pid[k]) {
					int site = smap[s].site;
					veg_set_mort_disturb(&site, &command_line[0].demog_mdist_pfrac[k]);
					nset++;
				}
		fprintf(stderr, "FATES host: fates_mort_disturb_frac set on %d of %d listed patches (settings mort_disturb):",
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
			"rhessys_litter_c,rhessys_litter_bg_c,resp_excess\n");
	sprintf(cohort_file, "%s_fates_cohorts.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	sprintf(path2, "%s_fates_flux.csv",
		(command_line[0].output_prefix != NULL) ? command_line[0].output_prefix : "rhessys");
	fflux = fopen(path2, "w");
	if (fflux != NULL)
		fprintf(fflux, "year,month,day,patchID,npatches,ncohorts,tlai,elai,htop,laisun,laisha,"
			"rssun,rssha,gc_canopy,swabs_canopy,btran,gpp_day,gpp_night,resp_m,"
			"transp_fates,transp_legacy_demand,transp_actual,gpp_legacy,lai_legacy,"
			"water_balance,biomass_c,litter_c,n_stock,n_uptake_recv,lit_n,mb_n_uptake,mb_n_frag,mb_n_err,ncap\n");

	host_mode = command_line[0].demog_flag;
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
/* Fuels of a FATES patch for WMFire (kgC/m2), by the legacy fuel definition of execute_firespread_event.c
   (WMFire adds the RHESSys litter pools litr1-4 itself):
   veg    live leaf C of all cohorts (FATES owns the live plants);
   litter the short-shrub term of the FATES cohorts (rhessys_veg_fire_fuels), plus, without
          -demog_litter_direct, the unfragmented FATES leaf litter (FATES holds dead leaves about a year
          before fragmenting them); with it FATES holds no dead leaves and they are already in litr1-4;
   cwd    with -demog_litter_direct the legacy stratum CWD, sum of cover_fraction x cs.cwdc (the legacy
          formula; FATES CWD goes there the day it forms), else FATES above-ground CWD.
   0 = not a FATES site (caller uses the legacy strata). */
int veg_host_fire_fuels(struct patch_object *patch, double *veg, double *litter, double *cwd)
{
	int site, l, k;
	double thresh, shrub;
	struct canopy_strata_object *st;
	if (host_mode != 3)
		return(0);
	site = find_site(patch);
	if (site == 0)
		return(0);
	thresh = patch[0].soil_defaults[0][0].understory_height_thresh;
	veg_fire_fuels(&site, &thresh, veg, &shrub);
	*litter = shrub;
	if (litter_direct) {
		*cwd = 0.0;
		for (l = 0; l < patch[0].num_layers; l++)
			for (k = 0; k < patch[0].layers[l].count; k++) {
				st = patch[0].canopy_strata[patch[0].layers[l].strata[k]];
				*cwd += st->cover_fraction * max(st->cs.cwdc, 0.0);
			}
	}
	else {
		*litter += max(site_out[site - 1].leaf_litter_c, 0.0);
		*cwd = max(site_out[site - 1].ag_cwd_c, 0.0);
	}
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
			+ (((site > 0) && !litter_direct) ? max(site_out[site - 1].leaf_litter_c, 0.0) : 0.0));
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
		/* -demog_litter_direct: the fire burns the legacy CWD pools, f x 0.339 of each stratum's above-ground
		   CWD (legacy CONSUME rule of compute_fire_effects, scaled by the burned fraction like the litter
		   losses); below-ground CWD does not burn. Cover-weighted into the patch consumption. */
		if (litter_direct) {
			int l, k;
			double dc, dn;
			struct canopy_strata_object *cs;
			for (l = 0; l < patch[0].num_layers; l++)
				for (k = 0; k < patch[0].layers[l].count; k++) {
					cs = patch[0].canopy_strata[patch[0].layers[l].strata[k]];
					dc = f * 0.339 * max(cs->cs.cwdc, 0.0);
					dn = f * 0.339 * max(cs->ns.cwdn, 0.0);
					if (dc <= 0.0) continue;
					cs->cs.cwdc -= dc;  cs->ns.cwdn -= dn;
					cs->fe.m_cwdc_to_atmos += dc;  cs->fe.m_cwdn_to_atmos += dn;
					patch[0].fire_c_veg_consumed += cs->cover_fraction * dc;
					patch[0].fire_n_veg_consumed += cs->cover_fraction * dn;
					tot_wm_cwdc += patch[0].area * cs->cover_fraction * dc;
					tot_wm_cwdn += patch[0].area * cs->cover_fraction * dn;
				}
		}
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
/* settings ground_radiation fates: after the legacy strata have attenuated  */
/* the light (patch_daily_F, layers above the snowpack), replace the light   */
/* at the ground with the light above the canopy times today's FATES site    */
/* transmittance (FATES patches summed as CLM sums them, see veg_out gr_*):  */
/*   Kdown_direct  = Kdir_top x t_dd                                         */
/*   Kdown_diffuse = Kdir_top x t_id + Kdif_top x t_ii                       */
/* broadband t from the visible / near-IR values weighted by the site's      */
/* direct and diffuse band fluxes; PAR with the visible values. The legacy   */
/* strata's absorbed shortwave (canopy evaporation) is not changed.          */
/*--------------------------------------------------------------------------*/
void veg_host_ground_radiation(struct patch_object *patch, struct command_line_object *command_line,
	double Kdir_top, double Kdif_top, double PARdir_top, double PARdif_top)
{
	int	site;
	double	sd, si, tdd, tid, tii, k_old, k_new;
	struct veg_out *o;
	struct veg_bc *bc;

	if (!host_grad || (command_line[0].demog_flag != 3))
		return;
	site = find_site(patch);
	if (site == 0)
		return;
	o = &site_out[site - 1];
	bc = &site_bc[site - 1];
	if (o[0].gr_ok < 0.5) {
		gr_skip++;
		return;
	}
	sd = bc[0].solad[0] + bc[0].solad[1];
	si = bc[0].solai[0] + bc[0].solai[1];
	tdd = (sd > 0.0) ? (bc[0].solad[0] * o[0].gr_tdd[0] + bc[0].solad[1] * o[0].gr_tdd[1]) / sd : o[0].gr_tdd[0];
	tid = (sd > 0.0) ? (bc[0].solad[0] * o[0].gr_tid[0] + bc[0].solad[1] * o[0].gr_tid[1]) / sd : o[0].gr_tid[0];
	tii = (si > 0.0) ? (bc[0].solai[0] * o[0].gr_tii[0] + bc[0].solai[1] * o[0].gr_tii[1]) / si : o[0].gr_tii[0];
	k_old = patch[0].Kdown_direct + patch[0].Kdown_diffuse;
	patch[0].Kdown_direct = Kdir_top * tdd;
	patch[0].Kdown_diffuse = Kdir_top * tid + Kdif_top * tii;
	if ((PARdir_top >= 0.0) && (PARdif_top >= 0.0)) {
		patch[0].PAR_direct = PARdir_top * o[0].gr_tdd[0];
		patch[0].PAR_diffuse = PARdir_top * o[0].gr_tid[0] + PARdif_top * o[0].gr_tii[0];
	}
	k_new = patch[0].Kdown_direct + patch[0].Kdown_diffuse;
	gr_n++;
	gr_top += patch[0].area * (Kdir_top + Kdif_top);
	gr_leg += patch[0].area * k_old;
	gr_fat += patch[0].area * k_new;
}

/*--------------------------------------------------------------------------*/
/* settings canopy_radiation_water fates (needs ground_radiation fates).     */
/* The terms of the canopy that differ between FATES patches are taken from  */
/* the FATES patches each day, summed over the site as CLM sums its patches: */
/*  - shortwave absorbed by the canopy = Kdir_top x fabd + Kdif_top x fabi   */
/*    (crown-covered fraction x FATES fabd/fabi, summed over the patches;    */
/*    broadband from the site's band fluxes). Each vegetated stratum gets    */
/*    its PAI share: Kstar_i = PAI_i x K_abs / sum_j(cover_j x PAI_j), per    */
/*    m2 of stratum cover. Canopy evaporation, sublimation and the legacy    */
/*    transpiration demand use it. Reflection = what neither the canopy nor  */
/*    the ground (ground_radiation) takes.                                  */
/*  - interception: rain and snow on the crown-free part of the site fall    */
/*    through: each stratum's gap fraction is 1 - crown cover / sum(cover).  */
/*    The legacy storage capacity (specific capacity x PAI) is linear in     */
/*    PAI, so its site sum is already the FATES-patch sum. The canopy water  */
/*    store stays per stratum (FATES patches split and fuse every day).      */
/*--------------------------------------------------------------------------*/
void veg_host_canopy_top(struct patch_object *patch, struct command_line_object *command_line,
	double Kdir_top, double Kdif_top)
{
	int site;
	if (!host_canopy || (command_line[0].demog_flag != 3))
		return;
	if ((site = find_site(patch)) == 0)
		return;
	site_ktop[site - 1][0] = Kdir_top;
	site_ktop[site - 1][1] = Kdif_top;
	site_ktop[site - 1][2] = (site_out[site - 1].gr_ok > 0.5) ? 1.0 : 0.0;
}

double veg_host_canopy_gap(struct patch_object *patch, struct command_line_object *command_line,
	double gap_fraction)
{
	int i, site;
	double cov = 0.0;
	struct canopy_strata_object *st;
	if (!host_canopy || (command_line[0].demog_flag != 3))
		return(gap_fraction);
	if ((site = find_site(patch)) == 0)
		return(gap_fraction);
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type != NON_VEG)
			cov += st[0].cover_fraction;
	}
	if (cov <= ZERO)
		return(gap_fraction);
	return(1.0 - min(site_out[site - 1].cr_cover / cov, 1.0));
}

void veg_host_canopy_kstar(struct patch_object *patch, struct command_line_object *command_line,
	struct canopy_strata_object *stratum)
{
	int i, site;
	double sd, si, fabd, fabi, cpai = 0.0, kabs_d, kabs_i, old;
	struct canopy_strata_object *st;
	struct veg_out *o;
	struct veg_bc *bc;
	if (!host_canopy || (command_line[0].demog_flag != 3))
		return;
	if (stratum[0].defaults[0][0].epc.veg_type == NON_VEG)
		return;
	if ((site = find_site(patch)) == 0)
		return;
	if (site_ktop[site - 1][2] < 0.5)
		return;			/* no valid FATES radiation today: legacy absorption */
	o = &site_out[site - 1];
	bc = &site_bc[site - 1];
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		st = patch[0].canopy_strata[i];
		if (st[0].defaults[0][0].epc.veg_type != NON_VEG)
			cpai += st[0].cover_fraction * st[0].epv.proj_pai;
	}
	sd = bc[0].solad[0] + bc[0].solad[1];
	si = bc[0].solai[0] + bc[0].solai[1];
	fabd = (sd > 0.0) ? (bc[0].solad[0] * o[0].cr_fabd[0] + bc[0].solad[1] * o[0].cr_fabd[1]) / sd : o[0].cr_fabd[0];
	fabi = (si > 0.0) ? (bc[0].solai[0] * o[0].cr_fabi[0] + bc[0].solai[1] * o[0].cr_fabi[1]) / si : o[0].cr_fabi[0];
	kabs_d = site_ktop[site - 1][0] * fabd;
	kabs_i = site_ktop[site - 1][1] * fabi;
	old = stratum[0].cover_fraction * (stratum[0].Kstar_direct + stratum[0].Kstar_diffuse);
	if (cpai > ZERO) {
		stratum[0].Kstar_direct = stratum[0].epv.proj_pai * kabs_d / cpai;
		stratum[0].Kstar_diffuse = stratum[0].epv.proj_pai * kabs_i / cpai;
	}
	else {
		stratum[0].Kstar_direct = 0.0;
		stratum[0].Kstar_diffuse = 0.0;
	}
	cn_leg += patch[0].area * old;
	cn_fat += patch[0].area * stratum[0].cover_fraction * (stratum[0].Kstar_direct + stratum[0].Kstar_diffuse);
	if (stratum == overstory(patch)) {	/* once per site-day */
		cn_n++;
		cn_top += patch[0].area * (site_ktop[site - 1][0] + site_ktop[site - 1][1]);
		cn_cov += patch[0].area * o[0].cr_cover;
		cn_area += patch[0].area;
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
	if ((o[0].n_sub > 0.5) && (dayl > 1.0) && (top != NULL)) {
		/* settings daylight_substeps / leaf_energy_balance: per daylight sub-step. With the
		   leaf energy balance, transpiration = its latent heat flux (closes the energy
		   balance FATES photosynthesis saw); otherwise Penman-Monteith per sub-step with
		   that step's FATES conductance, absorbed shortwave, air temperature and VPD (the
		   overstory net longwave and aerodynamic conductance stay daylight means). The rain
		   (and wet-canopy) time is taken evenly from every sub-step. */
		int k, nk = (int) (o[0].n_sub + 0.5);
		double avail, tpm = 0.0, lam;
		rain_day = zone[0].rain_duration * dayl / 86400.0;
		if (command_line[0].demog_wetcanopy)
			rain_day += top[0].wet_canopy_time;
		avail = max(dayl - rain_day, 0.0) / (double) nk;
		for (k = 0; k < nk && k < VEG_NSUB_MAX; k++) {
			if ((o[0].sub_gc[k] > 0.0) && (top[0].ga > 0.0)) {
				rnet = o[0].sub_swabs[k] + 1000.0 * top[0].Lstar_day / dayl;
				if (rnet > 0.0) {
					rate = penman_monteith(command_line[0].verbose_flag, o[0].sub_t[k],
						zone[0].metv.pa, max(o[0].sub_vpd[k], 0.0), rnet,
						1.0 / o[0].sub_gc[k], 1.0 / top[0].ga, 2);	/* m/s */
					tpm += max(rate, 0.0) * avail;
				}
			}
			/* latent heat of vaporization (J/kg), as penman_monteith and daylight_steps */
			lam = 2.5023e6 - 2430.54 * o[0].sub_t[k];
			tf += max(o[0].sub_le[k], 0.0) / (lam * 1000.0) * avail;	/* m */
		}
		if (o[0].leb_passes > 0.5) {
			leb_sd++;
			leb_dt_sum += o[0].leb_dt;
			leb_dt_min = min(leb_dt_min, o[0].leb_dt);
			leb_dt_max = max(leb_dt_max, o[0].leb_dt);
			leb_resid_max = max(leb_resid_max, o[0].leb_resid);
			leb_pass_sum += o[0].leb_passes;
			leb_step_n += (double) nk;
			leb_t_le += tf * patch[0].area;
			leb_t_pm += tpm * patch[0].area;
		}
		else
			tf = tpm;	/* no energy balance today (option off, no aerodynamic conductance, or non-finite FATES radiation) */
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
		fprintf(fbasin, "%ld,%ld,%ld,%ld,%.6f,%.6f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.4f,%.3f,%.3e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.6f\n",
			bdate.year, bdate.month, bdate.day, b_n,
			1000.0 * b_gpp_f / b_area, 1000.0 * b_gpp_l / b_area,		/* gC/m2/day */
			1000.0 * b_tf / b_area, 1000.0 * b_tleg / b_area,		/* mm/day */
			1000.0 * b_tact / b_area, b_lai_f / b_area, b_lai_l / b_area,
			b_btran / b_area, 1000.0 * b_gc / b_area, b_sw / b_area, b_wbmax,
			b_bio / b_area, b_lit / b_area, b_fleaf / b_area, b_fcwd / b_area,
			b_rlit / b_area, b_rlitbg / b_area, 1000.0 * b_rx / b_area);	/* resp_excess gC/m2/day */
	b_area = b_gpp_f = b_gpp_l = b_tf = b_tleg = b_tact = b_lai_f = b_lai_l = 0.0;
	b_btran = b_gc = b_sw = b_wbmax = b_bio = b_lit = 0.0;
	b_fleaf = b_fcwd = b_rlit = b_rlitbg = b_rx = 0.0;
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

	if (mgmt_host_on) {
		/* slash respiration -> today's litter heterotrophic respiration (after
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
	b_rx += a * o[0].resp_excess;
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
	if (command_line[0].demog_flag == 3)
		fprintf(stderr, "FATES host N/litter (mode 3, area-weighted site means per day): uptake "
			"granted %.4f gN/m2, received by FATES %.4f; symbiotic N fixation %.5f gN/m2; litter to RHESSys %.4f gC/m2, %.5f gN/m2; "
			"FATES N budget |dN - (uptake + fixation - litter N - efflux N)| max %.3e mean %.3e kgN/m2 (%ld site-days); "
			"legacy strata C+N max change %.3e kg/m2\n",
			tot_area_days ? tot_up / tot_area_days : 0.0, tot_area_days ? tot_recv / tot_area_days : 0.0,
			tot_area_days ? tot_nfix / tot_area_days : 0.0,
			tot_area_days ? tot_litc / tot_area_days : 0.0, tot_area_days ? tot_litn / tot_area_days : 0.0,
			nb_max, nb_n ? nb_sum / nb_n : 0.0, nb_n, leg_max);
	if (tot_slfrag > 0.0)
		fprintf(stderr, "FATES host management slash_resp: %.3f kgC/m2 of slash CWD fragments respired (of %.3f kgC/m2 of "
			"CWD fragments while slash was on site; area sums over sites)\n", tot_slresp, tot_slfrag);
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
	if (cwd_host)
		fprintf(stderr, "FATES host -demog_litter_direct: %.6g kgC (area-weighted) of FATES CWD put in legacy CWD pools\n", tot_cwdhost_c);
	if (tot_wm_cwdc > 0.0)
		fprintf(stderr, "FATES host WMFire on legacy CWD (-demog_litter_direct): %.6g kgC %.6g kgN burned (area-weighted totals)\n",
			tot_wm_cwdc, tot_wm_cwdn);
	if (n_rx_host > 0)
		fprintf(stderr, "FATES host rx_fire on host pools (-demog_litter_direct): %ld site fires burned %.6g kgC %.6g kgN of "
			"legacy CWD and %.6g kgC %.6g kgN of surface litter (area-weighted totals)\n",
			n_rx_host, tot_rx_cwdc, tot_rx_cwdn, tot_rx_litc, tot_rx_litn);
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
	if (host_canopy)
		fprintf(stderr, "FATES host canopy radiation and water: %ld site-days; shortwave absorbed by the canopy %.4f of "
			"that above it (legacy strata would give %.4f); mean FATES crown cover (interception) %.4f\n",
			cn_n, cn_top > 0.0 ? cn_fat / cn_top : 0.0, cn_top > 0.0 ? cn_leg / cn_top : 0.0,
			cn_area > 0.0 ? cn_cov / cn_area : 0.0);
	if (host_grad)
		fprintf(stderr, "FATES host ground radiation: %ld site-days from the FATES patches (%ld kept legacy: no valid "
			"FATES transmittance); shortwave reaching the ground %.4f of that above the canopy (legacy strata "
			"would give %.4f)\n", gr_n, gr_skip, gr_top > 0.0 ? gr_fat / gr_top : 0.0,
			gr_top > 0.0 ? gr_leg / gr_top : 0.0);
	if (leb_sd > 0)
		fprintf(stderr, "FATES host leaf energy balance: %ld site-days; daylight leaf - air temperature mean %.3f K "
			"(site-day range %.3f to %.3f); max |S + L - H - LE| %.3e W/m2; %.2f photosynthesis passes per "
			"sub-step; transpiration from LE %.6e m3, Penman-Monteith at air temperature would be %.6e m3\n",
			leb_sd, leb_dt_sum / leb_sd, leb_dt_min, leb_dt_max, leb_resid_max,
			leb_step_n > 0.0 ? leb_pass_sum / leb_step_n : 0.0, leb_t_le, leb_t_pm);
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
	site_nh4 = site_no3 = site_nprev = site_legacy0 = NULL;
	free(site_wresp); site_wresp = NULL;
	free(site_slash); site_slash = NULL; free(site_slash_f); site_slash_f = NULL; free(site_rsv); site_rsv = NULL;
}
