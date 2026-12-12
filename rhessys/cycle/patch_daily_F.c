/*--------------------------------------------------------------*/
/* 																*/
/*				 		patch_daily_F					*/
/*																*/
/*	NAME														*/
/*	patch_daily_F 										*/
/*				 - performs cycling and output of a patch		*/
/*																*/
/*																*/
/*	SYNOPSIS													*/
/*	void patch_daily_F(								*/
/*						struct	world_object	*,				*/
/*						struct	basin_object	*,				*/
/*						struct	hillslope_object	*,			*/
/*						struct	zone_object		*,				*/
/*						struct patch_object	,					*/
/*						struct command_line_object ,			*/
/*						struct tec_entry,						*/
/*						struct date)							*/
/*																*/
/*	OPTIONS														*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	This routine performs simulation cycles on an identified	*/
/*	canopy_stata in the patch. The routine also prints out results*/
/*	where specified by current tec events files.				*/
/*																*/
/*																*/
/*	PROGRAMMER NOTES											*/
/*																*/
/*	March 4, 1997	  C.Tague 									*/
/*	baseflow moved to hillslope level 							*/
/*																*/
/*	March 9, 1997	  C.Tague 									*/
/*	moss routines only called if moss depth > 0 				*/
/*																*/
/*																*/
/*	March 13, 19987 - RAF			*/
/*	Took comments offurface_daily_F call	*/
/*	since it was under an if condition 	*/
/*	Put the comments around the if condition*/
/*																*/
/*	July 28, 1997 - C.Tague			*/
/*	removed capillary rise routines 	*/
/*											*/
/*	Sep 2 1997								*/
/*	Removed references to moss or humic layer	*/
/*	Everything is now either a stratum or soil	*/
/*							*/
/*	Sep 3 1997					*/
/*	Took out condition that strata under snowpack	*/
/*	must be at z>0					*/
/*							*/
/*	Sept 29 1997 CT   				*/
/*	unsat drainage and cap rise are now based 	*/
/*	on actual depth to water table which is		*/
/*	determined by assuming a porosity decay		*/
/*	with depth;  transpiration is now sep.		*/
/*	into sat_zone and unsat_zone trans		*/
/*							*/
/*	Oct 22 1997 CT   				*/
/*	included calculation of water balance		*/
/*							*/
/*	Oct 22 1997 CT   				*/
/*	canopy_strata sublimation now added to 		*/
/*	patch level sum of canopy evaporation		*/
/*							*/
/*	added check_zero_stores				*/
/*							*/
/*	Feb 2010 AD											*/
/*	Added detention store evaporation, including more	*/
/*	substantial updates to surface daily F				*/
/*														*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "rhessys.h"
#include "rhessys_veg.h"


#ifdef N_BUDGET
/*--------------------------------------------------------------*/
/* Debug N budget (compile with -DN_BUDGET): sums every patch N   */
/* pool at checkpoints through patch_daily_F and accumulates the  */
/* area-weighted change per step; written at exit to $NB_FILE    */
/* (default n_budget.txt). Steps should change N only by the      */
/* listed external fluxes; anything else is a leak.               */
/*--------------------------------------------------------------*/
#define NB_NSEG 17
#define NB_MAXID 200000
static double nb_acc[NB_NSEG];
static double nb_acc_plant[NB_NSEG];
static double nb_uptake = 0.0;
extern double nb_root_unmet_patch;
static double nb_root_unmet_acc = 0.0;
static double nb_ext_ndep = 0.0, nb_ext_denit = 0.0, nb_ext_gw = 0.0, nb_area_days = 0.0;
static double nb_ext_gwDON = 0.0;
static double nb_seg_out[NB_NSEG];   /* per-segment external outflow recorded in patch flux fields */
static double nb_seg_dep[NB_NSEG];   /* per-segment deposition seen at the checkpoint */
static double nb_prev_out = 0.0;
static double nb_neg_s2[NB_NSEG];   /* soil2n driven below zero during each segment */
static double nb_prev_s2 = 0.0;
static double nb_clamp[16];   /* N added by check_zero_stores, per pool */
static const char *nb_clamp_lab[16] = {"litr1n","litr2n","litr3n","litr4n","litr1n_bg","litr2n_bg","litr3n_bg","litr4n_bg",
	"soil1n","soil2n","soil3n","soil4n","nitrate","sminn","(pool was exactly 0 or positive below ZERO)","(pool was negative)"};
static void nb_clamp_acc(struct patch_object *patch)
{
	double v[14];
	int i;
	v[0] = patch[0].litter_ns.litr1n; v[1] = patch[0].litter_ns.litr2n; v[2] = patch[0].litter_ns.litr3n; v[3] = patch[0].litter_ns.litr4n;
	v[4] = patch[0].litter_ns.litr1n_bg; v[5] = patch[0].litter_ns.litr2n_bg; v[6] = patch[0].litter_ns.litr3n_bg; v[7] = patch[0].litter_ns.litr4n_bg;
	v[8] = patch[0].soil_ns.soil1n; v[9] = patch[0].soil_ns.soil2n; v[10] = patch[0].soil_ns.soil3n; v[11] = patch[0].soil_ns.soil4n;
	v[12] = patch[0].soil_ns.nitrate; v[13] = patch[0].soil_ns.sminn;
	for (i = 0; i < 14; i++) if (v[i] < ZERO) {
		nb_clamp[i] += (ZERO - v[i]) * patch[0].area;
		if (v[i] >= 0.0) nb_clamp[14] += (ZERO - v[i]) * patch[0].area; else nb_clamp[15] += (ZERO - v[i]) * patch[0].area;
	}
}
static double nb_out_fields(struct patch_object *patch)
{
	return patch[0].ndf.N_to_gw + patch[0].ndf.DON_to_gw + patch[0].ndf.denitrif
		+ patch[0].streamflow_NO3 + patch[0].streamflow_NH4 + patch[0].streamflow_DON
		+ patch[0].streamflow_sedN + patch[0].streamflow_PON;
}
double nb_ext_stream = 0.0;      /* kg N: patch exports to streams (NO3, NH4, DON, sediment PON, leaf PON), summed after routing in hillslope_daily_F.c */
double nb_ext_stream_sed = 0.0;  /* kg N: of which sediment-borne PON */
double nb_ext_gw_in = 0.0;       /* kg N: groundwater N discharged into riparian patches (-gwtoriparian) */
static double nb_prev_end[NB_MAXID];
static char nb_has_end[NB_MAXID];
static int nb_registered = 0;
static const char *nb_lab[NB_NSEG] = {
	"0 between days (hourly, routing, other patches)",
	"1 start .. before N deposition (septic, mortality, canopy daily)",
	"2 N deposition / fertilizer added to surface",
	"3 surface + hydrology + surface N to soil",
	"4 resolve competition + plant growth/allocation",
	"5 soil decomposition (update_decomp, incl. plant uptake debit)",
	"6 dissolved organic losses",
	"7 nitrification",
	"8 denitrification",
	"9 SWAPPED: root decomposition (update_decomp_root)",
	"10 after grow block .. end (rest)",
	"11 [in 3] surface_daily_F",
	"12 [in 3] update_gw_drainage",
	"13 [in 3] infiltration + surface N to soil",
	"14 [in 10] after grow block .. before check_zero_stores",
	"15 [in 10] check_zero_stores (clamps negative soil/litter pools)",
	"16 [in 10] .. before compute_sediment_detachment"};
static double nb_total(struct patch_object *patch)
{
	int i;
	double t = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		struct canopy_strata_object *s = patch[0].canopy_strata[i];
		struct nstate_struct *n = &(s[0].ns);
		t += s[0].cover_fraction * (n->npool + n->leafn + n->dead_leafn + n->live_stemn + n->dead_stemn
			+ n->live_crootn + n->dead_crootn + n->frootn + n->retransn
			+ n->leafn_transfer + n->livestemn_transfer + n->deadstemn_transfer + n->livecrootn_transfer
			+ n->deadcrootn_transfer + n->frootn_transfer + n->leafn_store + n->livestemn_store
			+ n->deadstemn_store + n->livecrootn_store + n->deadcrootn_store + n->frootn_store
			+ n->cwdn + n->cwdn_bg + s[0].NO3_stored);
	}
	t += patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n
		+ patch[0].litter_ns.litr1n_bg + patch[0].litter_ns.litr2n_bg + patch[0].litter_ns.litr3n_bg
		+ patch[0].litter_ns.litr4n_bg + patch[0].litter.NO3_stored;
	t += patch[0].soil_ns.soil1n + patch[0].soil_ns.soil2n + patch[0].soil_ns.soil3n + patch[0].soil_ns.soil4n
		+ patch[0].soil_ns.sminn + patch[0].soil_ns.nitrate + patch[0].soil_ns.DON;
	t += patch[0].surface_NO3 + patch[0].surface_NH4 + patch[0].surface_DON;
	t += patch[0].surface_sedN;   /* organic N carried with surface sediment */
	return t;
}
static double nb_plant(struct patch_object *patch)
{
	int i;
	double t = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		struct canopy_strata_object *s = patch[0].canopy_strata[i];
		struct nstate_struct *n = &(s[0].ns);
		t += s[0].cover_fraction * (n->npool + n->leafn + n->dead_leafn + n->live_stemn + n->dead_stemn
			+ n->live_crootn + n->dead_crootn + n->frootn + n->retransn
			+ n->leafn_transfer + n->livestemn_transfer + n->deadstemn_transfer + n->livecrootn_transfer
			+ n->deadcrootn_transfer + n->frootn_transfer + n->leafn_store + n->livestemn_store
			+ n->deadstemn_store + n->livecrootn_store + n->deadcrootn_store + n->frootn_store
			+ n->cwdn + n->cwdn_bg);
	}
	return t;
}
static void nb_report(void)
{
	int k;
	const char *fn = getenv("NB_FILE");
	FILE *f = fopen(fn ? fn : "n_budget.txt", "w");
	double y = (nb_area_days > 0) ? 365.0 * 1000.0 / nb_area_days : 0.0;   /* kg -> g N/m2/yr */
	if (f == NULL) return;
	fprintf(f, "step\tg_N_m2_yr\n");
	fprintf(f, "(columns: total change, plant-pool change, non-plant change)\n");
	for (k = 0; k < NB_NSEG; k++) fprintf(f, "%s\t%.6f\t%.6f\t%.6f\n", nb_lab[k], nb_acc[k] * y, nb_acc_plant[k] * y, (nb_acc[k] - nb_acc_plant[k]) * y);
	fprintf(f, "patch ndf.sminn_to_npool (uptake debited from soil)\t%.6f\n", nb_uptake * y);
	fprintf(f, "update_decomp_root immobilisation shortfall (created N)\t%.6f\n", nb_root_unmet_acc * y);
	fprintf(f, "EXTERNAL zone N deposition (NO3+NH4)\t%.6f\n", nb_ext_ndep * y);
	fprintf(f, "EXTERNAL denitrification (ndf.denitrif)\t%.6f\n", nb_ext_denit * y);
	fprintf(f, "EXTERNAL N_to_gw (ndf.N_to_gw)\t%.6f\n", nb_ext_gw * y);
	fprintf(f, "EXTERNAL DON_to_gw (ndf.DON_to_gw)\t%.6f\n", nb_ext_gwDON * y);
	fprintf(f, "EXTERNAL patch exports to streams (NO3+NH4+DON+sediment PON+leaf PON)\t%.6f\n", nb_ext_stream * y);
	fprintf(f, "  of which sediment-borne PON\t%.6f\n", nb_ext_stream_sed * y);
	fprintf(f, "EXTERNAL groundwater N into riparian patches (-gwtoriparian)\t%.6f\n", nb_ext_gw_in * y);
	for (k = 0; k < 16; k++) fprintf(f, "check_zero_stores adds to %s\t%.6f\n", nb_clamp_lab[k], nb_clamp[k] * y);
	for (k = 0; k < NB_NSEG; k++) if (nb_neg_s2[k] != 0.0) fprintf(f, "soil2n pushed below zero in seg %d\t%.6f\n", k, nb_neg_s2[k] * y);
	fprintf(f, "PER SEGMENT: change, outflow recorded in flux fields, unexplained (change + outflow - deposition in seg 2; seg 0 also + stream exports after routing)\n");
	for (k = 0; k < NB_NSEG; k++) {
		double unexpl = nb_acc[k] + nb_seg_out[k] - ((k == 2) ? nb_ext_ndep : 0.0) + ((k == 0) ? nb_ext_stream : 0.0);
		fprintf(f, "  seg %d\t%.6f\t%.6f\t%.6f\n", k, nb_acc[k] * y, nb_seg_out[k] * y, unexpl * y);
	}
	{
		double tot = 0.0;
		for (k = 0; k < NB_NSEG; k++) tot += nb_acc[k];
		fprintf(f, "TOTAL change in patch N (sum of steps)\t%.6f\n", tot * y);
		fprintf(f, "EXPECTED: deposition + gw into riparian - denitrification - N_to_gw - DON_to_gw - stream exports\t%.6f\n",
			(nb_ext_ndep + nb_ext_gw_in - nb_ext_denit - nb_ext_gw - nb_ext_gwDON - nb_ext_stream) * y);
		fprintf(f, "CLOSURE ERROR (total - expected)\t%.6f\n",
			(tot - (nb_ext_ndep + nb_ext_gw_in - nb_ext_denit - nb_ext_gw - nb_ext_gwDON - nb_ext_stream)) * y);
	}
	fclose(f);
}
#define NB_CP(k) do { { double s2 = patch[0].soil_ns.soil2n; double was = (nb_prev_s2 < 0.0) ? nb_prev_s2 : 0.0; if (s2 < was) nb_neg_s2[k] += (was - s2) * patch[0].area; nb_prev_s2 = s2; } double nb_t = nb_total(patch); double nb_p = nb_plant(patch); double nb_o = nb_out_fields(patch); nb_acc[k] += (nb_t - nb_prev) * patch[0].area; nb_acc_plant[k] += (nb_p - nb_prev_p) * patch[0].area; nb_seg_out[k] += (nb_o - nb_prev_out) * patch[0].area; nb_prev = nb_t; nb_prev_p = nb_p; nb_prev_out = nb_o; } while (0)
#else
#define NB_CP(k)
#endif

/* RHESSYS_RAD_DIAG=<patchID>: print this patch's daily canopy radiation passage to stderr
   (layers, strata inputs, light left after each layer); diagnostic only */
int rad_diag_patch(int id)
{
	static int want = -2;
	if (want == -2) { const char *e = getenv("RHESSYS_RAD_DIAG"); want = (e != NULL) ? atoi(e) : -1; }
	return (want >= 0) && (id == want);
}
void		patch_daily_F(
						  struct	world_object	*world,
						  struct	basin_object	*basin,
						  struct	hillslope_object	*hillslope,
						  struct	zone_object		*zone,
						  struct 	patch_object 	*patch,
						  struct 	command_line_object *command_line,
						  struct	tec_entry		*event,
						  struct	date 			current_date)
{
	/*------------------------------------------------------*/
	/*	Local Function Declarations.						*/
	/*------------------------------------------------------*/
	double compute_delta_water(int, double, double,	double, double, double);


	double compute_layer_field_capacity(
		int,
		int,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double);

	void canopy_stratum_daily_F(
		struct world_object *,
		struct basin_object *,
		struct hillslope_object *,
		struct zone_object *,
		struct patch_object *,
		struct layer_object *,
		struct canopy_strata_object *,
		struct canopy_strata_object *,
		struct command_line_object *,
		struct tec_entry *,
		struct date);

	void   surface_daily_F(
		struct world_object *,
		struct basin_object *,
		struct hillslope_object *,
		struct zone_object *,
		struct patch_object *,
		struct command_line_object *,
		struct tec_entry *,
		struct date);

	void	update_soil_moisture(
		int	verbose_flag,
		double	infiltration,
		double	net_inflow,
		struct	patch_object	*patch,
		struct 	command_line_object *command_line,
		struct	date 			current_date);


	double	snowpack_daily_F (
		struct date,
		int,
		struct zone_object *,
		struct patch_object *,
		struct	snowpack_object	*,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double *,
		double *,
		double *,
		double *,
		double *,
		double *,
		double,
		double,
		double,
		double,
		double,
		double,
		int);

	double	compute_infiltration(
		int,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double);

	double  compute_surface_heat_flux(
		int,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double);

	double	compute_unsat_zone_drainage(
		int,
		int,
		double,
		double,
		double,
		double,
		double,
		double);

	double  compute_radiative_fluxes(
		int,
		double *,
		double *,
		double,
		double,
		double);


		/*-------------------------------------
		double  compute_stability_correction(
		int ,
		double,
		double,
		double,
		double,
		double,
		double);
	----------------------------------------*/

	double  compute_z_final(
		int,
		double,
		double,
		double,
		double,
		double);

	int 	check_zero_stores(
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct  litter_c_object *,
		struct  litter_n_object *
		);

	int	update_decomp_root(
		struct	date,
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct  litter_c_object *,
		struct  litter_n_object *,
		struct cdayflux_patch_struct *,
		struct ndayflux_patch_struct *,
		struct patch_object *);


	int	update_decomp(
		struct	date,
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct  litter_c_object *,
		struct  litter_n_object *,
		struct cdayflux_patch_struct *,
		struct ndayflux_patch_struct *,
		struct patch_object *,
		int);

	int	update_dissolved_organic_losses(
		struct	date,
		double,
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct  litter_c_object *,
		struct  litter_n_object *,
		struct cdayflux_patch_struct *,
		struct ndayflux_patch_struct *);

	int	update_septic(
		struct	date,
		struct  patch_object   *);

	int	update_nitrif(
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct cdayflux_patch_struct *,
		struct ndayflux_patch_struct *,
		struct soil_class,
		double,
		double,
		double,
		double,
		double,
		double,
		double,
		double);

	int	update_denitrif(
		struct  soil_c_object   *,
		struct  soil_n_object   *,
		struct cdayflux_patch_struct *,
		struct ndayflux_patch_struct *,
		struct soil_class,
		double,
		double,
		double);


	int	resolve_sminn_competition(
		struct  soil_n_object   *,
		double, double,
		double, double, double,
		struct ndayflux_patch_struct *);

	void   canopy_stratum_growth(
		struct world_object *,
		struct basin_object *,
		struct hillslope_object *,
		struct zone_object *,
		struct patch_object *,
		struct canopy_strata_object *,
		struct command_line_object *,
		struct tec_entry *,
		struct date);

	int update_gw_drainage(
			struct patch_object *,
			struct hillslope_object *,
			struct zone_object *,
			struct command_line_object *,
			struct date);

	double	penman_monteith(
		int,
		double,
		double,
		double,
		double,
		double,
		double,
		int);

	double	compute_diffuse_radiative_fluxes(
		int,
		double *,
		double *,
		double,
		double,
		double,
		double,
		double,
		double);


	double	compute_direct_radiative_fluxes(
		int,
		double *,
		double *,
		double,
		double,
		double,
		double,
		double,
		double);

	double compute_toc_wind(int,
							double,
							double,
							double,
							double);

	double  compute_ra_overstory(
								 int     ,
								 double  ,
								 double  ,
								 double *,
								 double *,
								 double *,
								 double *,
								 double  ,
								 double  ,
								 double	,
								 double *,
								 double *);


	void	update_mortality(
		struct epconst_struct,
		struct cstate_struct *,
		struct cdayflux_struct *,
		struct cdayflux_patch_struct *,
		struct nstate_struct *,
		struct ndayflux_struct *,
		struct ndayflux_patch_struct *,
		struct litter_c_object *,
		struct litter_n_object *,
		int,
		struct mortality_struct);


	void    compute_shaded_kdown(
		struct  patch_object *,
        struct  zone_object  *,
        struct  command_line_object *);

	long julday( struct date);
	void	compute_Lstar(
		int,
		struct	basin_object *,
		struct	zone_object	*,
		struct	patch_object *);
	
	void treat_patch(struct patch_object *);

	void compute_sediment_detachment(
		struct patch_object *,
		struct zone_object *,
		struct command_line_object *);

	/*--------------------------------------------------------------*/
	/*  Local variable definition.                                  */
	/*--------------------------------------------------------------*/
	int	layer;
	int stratum, ch, inx;
	int	vegtype;
	int dum;
	double  pspread;
	double  biomass_removal_percent;
	double	cap_rise, tmp, wilting_point, cap_rise_to_rz_storage, cap_rise_to_unsat;
	double  rz_deficit, unsat_deficit;
	double	delta_unsat_zone_storage;
	double  infiltration, lhvap;
	double	infiltration_ini;
	double	infiltration_fin;
	double	net_inflow, theta;
	double	preday_snowpack_height;
	double	sat_zone_patch_demand;
	double	sat_zone_patch_demand_initial;
	double	available_sat_water;
	double	temp,scale;
	double	unsat_zone_patch_demand;
	double	unsat_zone_patch_demand_initial;
	double  add_field_capacity;
	double	water_above_field_cap;
	double	water_below_field_cap;
	double 	duration, irrigation;
	double	snow_melt_input;
	double  fertilizer_NO3, fertilizer_NH4;
	double	resp, transpiration_reduction_percent;
	double 	surfaceN_to_soil;
	double	FERT_TO_SOIL;
	double	pond_height;
	double tmpra, tmpga, tmpgasnow, tmpwind, tmpwindcan, tmpwindsnow, tmpustar;
	double Kup_direct_snow, Kup_diffuse_snow;
	double Kdown_direct_covered, Kdown_diffuse_covered, Kdown_direct_exposed, Kdown_diffuse_exposed;
	double Kup_direct_snow_covered, Kup_diffuse_snow_covered, Kup_direct_snow_exposed, Kup_diffuse_snow_exposed;
	double PAR_direct_covered, PAR_diffuse_covered, PAR_direct_exposed, PAR_diffuse_exposed;
	double snow_melt_covered, snow_melt_exposed;
	double 	rz_drainage,unsat_drainage;
	double prop_detention_store_infiltrated;
	double water_transfer, root_growth;
	struct	canopy_strata_object	*strata;
	struct	litter_object	*litter;
	struct  dated_sequence	clim_event;
	struct  mortality_struct mort;

	/*--------------------------------------------------------------*/
	/*	We assume the zone soil temp applies to the patch as well.	*/
	/* 	unless we are using the surface energy iteration code 	in which */
	/* 	case we use the temperature from the previous day		*/
	/*	alos for the Kdowns and PAR (for now Ldown can be kept )	*/
	/*--------------------------------------------------------------*/

#ifdef N_BUDGET
	double nb_prev = nb_total(patch);
	double nb_prev_p = nb_plant(patch);
	nb_prev_out = nb_out_fields(patch);
	nb_prev_s2 = patch[0].soil_ns.soil2n;
	if (!nb_registered) { atexit(nb_report); nb_registered = 1; }
	if (patch[0].ID >= 0 && patch[0].ID < NB_MAXID && nb_has_end[patch[0].ID])
		nb_acc[0] += (nb_prev - nb_prev_end[patch[0].ID]) * patch[0].area;
	nb_area_days += patch[0].area;
	nb_ext_ndep += (zone[0].ndep_NO3 + zone[0].ndep_NH4) * patch[0].area;
#endif
	if (command_line[0].surface_energy_flag == 0)
		patch[0].Tsoil = zone[0].metv.tsoil;

	/*--------------------------------------------------------------*/
	/*	FATES vegetation backend (-demog): hand today's boundary	*/
	/*	conditions (soil adaptor + daylight-mean forcing) to the	*/
	/*	backend. Read-only in Phase 1 (design doc 12).			*/
	/*--------------------------------------------------------------*/
	if (command_line[0].demog_flag)
		veg_host_daily(world, basin, zone, patch, command_line, current_date);


	patch[0].Kdown_direct = zone[0].Kdown_direct;
	patch[0].Kdown_diffuse = zone[0].Kdown_diffuse;
	patch[0].PAR_direct = zone[0].PAR_direct;
	patch[0].PAR_diffuse = zone[0].PAR_diffuse;
	patch[0].evaporation_surf = 0.0;
	patch[0].potential_evaporation = 0.0;
	patch[0].Ldown = zone[0].Ldown;
	patch[0].Ldown_night = zone[0].Ldown_night;
	patch[0].Ldown_day = zone[0].Ldown_day;
	patch[0].Ldown_final = 0.0;
	patch[0].Ldown_final_night = 0.0;
	patch[0].Ldown_final_day = 0.0;

	patch[0].Kstar_canopy = 0.0;
	patch[0].Kstar_canopy_final = 0.0;
	patch[0].LE_canopy = 0.0;
	patch[0].LE_canopy_final = 0.0;
	patch[0].Kdown_direct_subcanopy = 0.0;
	patch[0].Kdown_diffuse_subcanopy = 0.0;
	patch[0].Ldown_subcanopy = 0.0;

	patch[0].wind_final = 0.0;
	patch[0].windsnow_final = 0.0;
	patch[0].ustar = 0.0;
	patch[0].ustar_final = 0.0;

	patch[0].snowpack.overstory_fraction = 0.0;
	patch[0].overstory_fraction = 0.0;

	patch[0].ga = 0.0;
	patch[0].gasnow = 0.0;
	patch[0].surface_PET = 0.0;

	tmpwind = zone[0].wind;

	dum = 0;
	patch[0].Kup_direct = 0.0;
	patch[0].Kup_diffuse = 0.0;
	patch[0].Kup_direct_final = 0.0;
	patch[0].Kup_diffuse_final = 0.0;
	Kup_direct_snow = 0.0;
	Kup_diffuse_snow = 0.0;

	patch[0].Kdown_direct_bare = 0.0;

	patch[0].snowpack.sublimation = 0.0;
	patch[0].snowpack.Rnet = 0.0;
	patch[0].snowpack.Q_H = 0.0;
	patch[0].snowpack.Q_LE = 0.0;
	patch[0].snowpack.Q_rain = 0.0;
	patch[0].snowpack.Q_melt = 0.0;

	patch[0].LE_soil = 0.0;


	patch[0].snowpack.K_reflectance = 0.0;
	patch[0].snowpack.K_absorptance = 0.0;
	patch[0].snowpack.PAR_reflectance = 0.0;
	patch[0].snowpack.PAR_absorptance = 0.0;
	patch[0].snowpack.Kstar_direct = 0.0;
	patch[0].snowpack.Kstar_diffuse = 0.0;
	patch[0].snowpack.APAR_direct = 0.0;
	patch[0].snowpack.APAR_diffuse = 0.0;

	Kdown_direct_covered = 0.0;
	Kdown_diffuse_covered = 0.0;
	Kdown_direct_exposed = 0.0;
	Kdown_diffuse_exposed = 0.0;
	Kup_direct_snow_covered = 0.0;
	Kup_diffuse_snow_covered = 0.0;
	Kup_direct_snow_exposed = 0.0;
	Kup_diffuse_snow_exposed = 0.0;
	PAR_direct_covered = 0.0;
	PAR_diffuse_covered = 0.0;
	PAR_direct_exposed = 0.0;
	PAR_diffuse_exposed = 0.0;
	snow_melt_covered = 0.0;
	snow_melt_exposed = 0.0;

	patch[0].exfiltration_unsat_zone = 0.0;
	patch[0].exfiltration_sat_zone = 0.0;

	patch[0].T_canopy = zone[0].metv.tavg;
	patch[0].T_canopy_final = 0.0;


	if ( command_line[0].verbose_flag == -5 ){
	printf("\nPATCH DAILY F:");
	}

	/*--------------------------------------------------------------*/
	/*	Adjust kdown if multiscale routing is used					*/
	/*--------------------------------------------------------------*/
	if (command_line[0].multiscale_flag == 1 && patch[0].landuse_defaults[0][0].msr_shading_flag == 1) {
		compute_shaded_kdown(patch, zone, command_line);
	}

	/*--------------------------------------------------------------*/
	/*	Set the patch rain and snow throughfall equivalent to the	*/
	/*	rain and snow coming down over the zone.					*/
	/* check to see if there are base station inputs 		*/
	/*--------------------------------------------------------------*/

	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].irrigation.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].irrigation.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].irrigation.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].irrigation.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].irrigation.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				irrigation = clim_event.value;
				}
			else irrigation = 0.0;
			}
		else irrigation = patch[0].landuse_defaults[0][0].irrigation;
		}
	else irrigation = patch[0].landuse_defaults[0][0].irrigation;


	/*--------------------------------------------------------------*/
	/* allow a time series of fuel treatments 	*/
	/* treat if triggered */
	/*--------------------------------------------------------------*/

	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].fueltreatment.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].fueltreatment.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].fueltreatment.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].fueltreatment.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].fueltreatment.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				patch[0].landuse_defaults[0][0].fuel_treatment_type = clim_event.value;
				treat_patch(patch);
				}
			} 
		}
	/*--------------------------------------------------------------*/
	/*	process any daily rainfall				*/
	/*--------------------------------------------------------------*/
	patch[0].rain_throughfall = zone[0].rain + irrigation;

	patch[0].total_water_in = zone[0].rain + zone[0].snow + irrigation;
	/* the N_depo is add in patch_hourly.c in hourly */
	/* it could be washed away hourly or daily, depending on whether the precipitation data is hourly or daily */
	patch[0].NO3_throughfall = 0;


	if (command_line[0].snow_scale_flag == 1) {
		patch[0].snow_throughfall = zone[0].snow * patch[0].snow_redist_scale;
		}
	else	patch[0].snow_throughfall = zone[0].snow;

	patch[0].wind = zone[0].wind;
	patch[0].windsnow = zone[0].wind;

	patch[0].precip_with_assim += patch[0].rain_throughfall + patch[0].snow_throughfall;

	if ((patch[0].landuse_defaults[0][0].septic_water_load > ZERO)
		|| (patch[0].landuse_defaults[0][0].septic_NO3_load > ZERO)) {
		if (update_septic( current_date, patch) != 0) {
			printf("\n Error in update_septic ...exiting");
			exit(EXIT_FAILURE);
			}
		}


	patch[0].acc_year.pcp += zone[0].rain + zone[0].snow + irrigation;
	patch[0].acc_year.snowin += zone[0].snow;
	/*--------------------------------------------------------------*/
	/* if snowmelt is from another model (and input rather than computed */
	/* get that value and set it up to substitute for rhessys internal snowmelt */
	/*--------------------------------------------------------------*/
	snow_melt_input=-999.0;
	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].snow_melt_input.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].snow_melt_input.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].snow_melt_input.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].snow_melt_input.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].snow_melt_input.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				snow_melt_input = clim_event.value;
				patch[0].total_water_in += snow_melt_input;
				}
			else snow_melt_input = 0.0;
			}
		else snow_melt_input=-999.0;
	}


	/*--------------------------------------------------------------*/
	/* remove a percentage of biomass on a particular date, based   */
	/* on time series input						*/
	/*--------------------------------------------------------------*/
	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].biomass_removal_percent.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].biomass_removal_percent.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].biomass_removal_percent.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].biomass_removal_percent.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].biomass_removal_percent.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				biomass_removal_percent = clim_event.value;
				mort.mort_cpool=biomass_removal_percent;
				mort.mort_leafc=biomass_removal_percent;
				mort.mort_deadleafc=biomass_removal_percent;
				mort.mort_deadstemc=biomass_removal_percent;
				mort.mort_livestemc=biomass_removal_percent;
				mort.mort_deadcrootc=biomass_removal_percent;
				mort.mort_livecrootc=biomass_removal_percent;
				mort.mort_frootc=biomass_removal_percent;

				for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
					/*--------------------------------------------------------------*/
					/*	Cycle through the canopy strata				*/
					/*--------------------------------------------------------------*/
					for ( stratum=0 ; stratum<patch[0].layers[layer].count; stratum++ ){
					strata = patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])];
					if (command_line[0].demog_flag == 3)	/* FATES plants: TEC management is Phase 6 */
						continue;
					printf("\n Removing %f of biomass for stratum %d\n", biomass_removal_percent, strata[0].ID);
					update_mortality(strata[0].defaults[0][0].epc,
						&(strata[0].cs),
						&(strata[0].cdf),
						&(patch[0].cdf),
						&(strata[0].ns),
						&(strata[0].ndf),
						&(patch[0].ndf),
						&(patch[0].litter_cs),
						&(patch[0].litter_ns),
						2,
						mort);

					}
				}
			}
		}
	}



	/*--------------------------------------------------------------*/
	/*	Compute the stability correction factor for aero cond	*/
	/*--------------------------------------------------------------*/
	patch[0].stability_correction = 1.0;


	/*--------------------------------------------------------------*/
	/*      Determine patch SOIL heat flux.                         */
	/*      (This is ignored if there is a 0 height stratum.        */
	/*--------------------------------------------------------------*/

	patch[0].surface_heat_flux = -1 * compute_surface_heat_flux(
		command_line[0].verbose_flag,
		patch[0].snow_stored,
		patch[0].unsat_storage,
		patch[0].sat_deficit,
		zone[0].metv.tavg,
		zone[0].metv.tnightmax,
		zone[0].metv.tsoil,
		patch[0].soil_defaults[0][0].deltaz,
		patch[0].soil_defaults[0][0].min_heat_capacity,
		patch[0].soil_defaults[0][0].max_heat_capacity);



	/*--------------------------------------------------------------*/
	/*	Cycle through patch layers with height greater than the	*/
	/*	snowpack.						*/
	/*--------------------------------------------------------------*/

	/*	Calculate initial pond height		*/
	pond_height = max(0.0,-1 * patch[0].sat_deficit_z + patch[0].detention_store);


	/*--------------------------------------------------------------*/
	/* Layers above snowpack and pond */
	/*--------------------------------------------------------------*/
	if (rad_diag_patch(patch[0].ID))
		fprintf(stderr, "RADDIAG %d-%02d-%02d patch %d IN Kdir %.1f Kdif %.1f layers %d snow_h %.3f pond_h %.3f\n",
			current_date.year, current_date.month, current_date.day, patch[0].ID, patch[0].Kdown_direct,
			patch[0].Kdown_diffuse, patch[0].num_layers, patch[0].snowpack.height, pond_height);
	for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
		patch[0].snowpack.overstory_height = zone[0].base_stations[0][0].screen_height;
		if (rad_diag_patch(patch[0].ID)) {
			int k;
			fprintf(stderr, "RADDIAG   layer %d height %.3f null_cover %.3f count %d above %d\n", layer,
				patch[0].layers[layer].height, patch[0].layers[layer].null_cover, patch[0].layers[layer].count,
				(patch[0].layers[layer].height > patch[0].snowpack.height) && (patch[0].layers[layer].height > pond_height));
			for (k = 0; k < patch[0].layers[layer].count; k++) {
				struct canopy_strata_object *q = patch[0].canopy_strata[patch[0].layers[layer].strata[k]];
				fprintf(stderr, "RADDIAG     stratum %d veg %d type %d cover %.3f gap %.3f proj_lai %.3f proj_pai %.3f all_pai %.3f ext %.3f h %.3f sunlit %.3f\n",
					q[0].ID, q[0].defaults[0][0].ID, q[0].defaults[0][0].epc.veg_type, q[0].cover_fraction, q[0].gap_fraction,
					q[0].epv.proj_lai, q[0].epv.proj_pai, q[0].epv.all_pai, q[0].defaults[0][0].epc.ext_coef,
					q[0].epv.height, q[0].epv.proj_lai_sunlit);
			}
		}


		if ( (patch[0].layers[layer].height > patch[0].snowpack.height) &&
			(patch[0].layers[layer].height > pond_height) ){
			if ( command_line[0].verbose_flag == -5 ){
				printf("\n     ABOVE SNOWPACK AND POND");
			}
			patch[0].snowpack.overstory_fraction = max(patch[0].snowpack.overstory_fraction,
													   (1.0 - patch[0].layers[layer].null_cover));
			patch[0].snowpack.overstory_height = max(patch[0].snowpack.overstory_height,
													 patch[0].layers[layer].height);
			patch[0].overstory_fraction = max(patch[0].overstory_fraction,
													   (1.0 - patch[0].layers[layer].null_cover));
			patch[0].Kdown_direct_final = patch[0].layers[layer].null_cover * patch[0].Kdown_direct;
			patch[0].Kdown_diffuse_final = patch[0].layers[layer].null_cover * patch[0].Kdown_diffuse;
			patch[0].PAR_direct_final = patch[0].layers[layer].null_cover * patch[0].PAR_direct;
			patch[0].PAR_diffuse_final = patch[0].layers[layer].null_cover * patch[0].PAR_diffuse;
			patch[0].Ldown_final = patch[0].layers[layer].null_cover * patch[0].Ldown;
			patch[0].Ldown_final_night = patch[0].layers[layer].null_cover * patch[0].Ldown_night;
			patch[0].Ldown_final_day = patch[0].layers[layer].null_cover * patch[0].Ldown_day;
			patch[0].Kstar_canopy_final = patch[0].Kstar_canopy;
			patch[0].LE_canopy_final = patch[0].LE_canopy;
			patch[0].rain_throughfall_final = patch[0].layers[layer].null_cover * patch[0].rain_throughfall;
			patch[0].snow_throughfall_final = patch[0].layers[layer].null_cover * patch[0].snow_throughfall;
			patch[0].NO3_throughfall_final = patch[0].layers[layer].null_cover * patch[0].NO3_throughfall;
			patch[0].T_canopy_final = patch[0].layers[layer].null_cover * patch[0].T_canopy;
/* 			if (dum == 0) {
				patch[0].ga_final = tmpga;
				patch[0].gasnow_final = tmpgasnow;
				patch[0].wind_final = patch[0].layers[layer].null_cover * tmpwind;
				patch[0].windsnow_final = patch[0].layers[layer].null_cover * tmpwindsnow;
				patch[0].ustar_final = patch[0].layers[layer].null_cover * tmpustar;
				if ( command_line[0].verbose_flag == -5 ){
					printf("\n     ***TOP: ga=%lf gasnow=%lf wind=%lf windsnow=%lf",patch[0].ga_final, patch[0].gasnow_final, patch[0].wind_final, patch[0].windsnow_final);
				}
			} */
			//else {
			patch[0].ga_final = patch[0].layers[layer].null_cover * patch[0].ga;
			patch[0].gasnow_final = patch[0].layers[layer].null_cover * patch[0].gasnow;
			patch[0].wind_final = patch[0].layers[layer].null_cover * patch[0].wind;
			patch[0].windsnow_final = patch[0].layers[layer].null_cover * patch[0].windsnow;
			patch[0].ustar_final = patch[0].layers[layer].null_cover * patch[0].ustar;
			if ( command_line[0].verbose_flag == -5 ){
				printf("\n     ***NOT TOP: ga=%lf gasnow=%lf wind=%lf windsnow=%lf",patch[0].ga_final, patch[0].gasnow_final, patch[0].wind_final, patch[0].windsnow_final);
			}
			//}

			/*--------------------------------------------------------------*/
			/*		Cycle through the canopy strata in this layer	*/
			/*--------------------------------------------------------------*/
			for ( stratum=0 ; stratum<patch[0].layers[layer].count; stratum++ ){

					canopy_stratum_daily_F(
						world,
						basin,
						hillslope,
						zone,
						patch,
						&(patch[0].layers[layer]),
						patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])],
            					patch[0].shadow_strata[(patch[0].layers[layer].strata[stratum])],
						command_line,
						event,
						current_date );

				dum += 1;
			}
			if (rad_diag_patch(patch[0].ID))
				fprintf(stderr, "RADDIAG   after layer %d: Kdir %.1f Kdif %.1f Kstar_canopy %.1f\n", layer,
					patch[0].Kdown_direct_final, patch[0].Kdown_diffuse_final, patch[0].Kstar_canopy_final);
			patch[0].Kdown_direct = patch[0].Kdown_direct_final;
			patch[0].Kup_direct = patch[0].Kup_direct_final;
			patch[0].Kdown_diffuse = patch[0].Kdown_diffuse_final;
			patch[0].Kup_diffuse = patch[0].Kup_diffuse_final;
			patch[0].PAR_direct = patch[0].PAR_direct_final;
			patch[0].PAR_diffuse = patch[0].PAR_diffuse_final;
			patch[0].Ldown = patch[0].Ldown_final;
			patch[0].Ldown_night = patch[0].Ldown_final_night;
			patch[0].Ldown_day = patch[0].Ldown_final_day;
			patch[0].Kstar_canopy = patch[0].Kstar_canopy_final;
			patch[0].LE_canopy = patch[0].LE_canopy_final;
			patch[0].rain_throughfall = patch[0].rain_throughfall_final;
			patch[0].snow_throughfall = patch[0].snow_throughfall_final;
			patch[0].NO3_throughfall = patch[0].NO3_throughfall_final;
			patch[0].ga = patch[0].ga_final;
			patch[0].gasnow = patch[0].gasnow_final;
			patch[0].wind = patch[0].wind_final;
			patch[0].windsnow = patch[0].windsnow_final;
			patch[0].ustar = patch[0].ustar_final;
			patch[0].T_canopy = patch[0].T_canopy_final;
		}
	}

	/*--------------------------------------------------------------*/
	/*	Compute patch level long wave radiation processes.			*/
	/*--------------------------------------------------------------*/
	if (command_line[0].evap_use_longwave_flag) {
		compute_Lstar(command_line[0].verbose_flag,
					  basin,
					  zone,
					  patch);
	}


	/*--------------------------------------------------------------*/
	/*	We assume the snowpack is conceptually over the		*/
	/*	current ponded water.					*/
	/*--------------------------------------------------------------*/
	/*--------------------------------------------------------------*/
	/*	Now add the throughfall of snow	to the snowpack	 	 		*/
	/*		rain is added to the snowpack if it exists				*/
	/*		and snowpack melt allowed to occur		 				*/
	/*		this means that in rain on snow - rain is included		*/
	/*		as snowmelt												*/
	/*--------------------------------------------------------------*/
	preday_snowpack_height = patch[0].snowpack.height;
	patch[0].snowpack.water_equivalent_depth += patch[0].snow_throughfall;

	patch[0].Kdown_direct_subcanopy = patch[0].Kdown_direct;
	patch[0].Kdown_diffuse_subcanopy = patch[0].Kdown_diffuse;

	if ( command_line[0].verbose_flag == -5 ){
	printf("\n     wind=%lf windfin=%lf windsnow=%lf SWE=%lf Kstarcan=%lf Kdowndirpch=%lf Kdowndifpch=%lf detstore=%lf T_canopy=%lf",
			patch[0].wind,
			patch[0].wind_final,
			patch[0].windsnow,
			patch[0].snowpack.water_equivalent_depth,
			patch[0].Kstar_canopy/86.4,
			patch[0].Kdown_direct/86.4,
			patch[0].Kdown_diffuse/86.4,
		   patch[0].detention_store,
		   patch[0].T_canopy);
	}


	patch[0].Kdown_direct_bare = patch[0].Kdown_direct;
	patch[0].Kdown_diffuse_bare = patch[0].Kdown_diffuse;


	if ( patch[0].snowpack.water_equivalent_depth > ZERO ) {

		/*--------------------------------------------------------------*/
		/*	Calculate snowmelt 											*/
		/*--------------------------------------------------------------*/
		/*	Check to see if snowpack is above pond. If so, proceed 	*/
		/*	with snowpack daily F.  Otherwise, melt all snow and add 	*/
		/*	to rain throughfall.										*/
		/*--------------------------------------------------------------*/
		if ( patch[0].snowpack.water_equivalent_depth > pond_height ) {

			/* COVER FRACTION */
			if ((patch[0].snowpack.overstory_fraction < 1) && (patch[0].snowpack.overstory_fraction > 0)) {
				if ( command_line[0].verbose_flag == -5 ){
					printf("\nSNOWPACK WITH COVER FRACTION %lf",
						   patch[0].snowpack.overstory_fraction);
				}
				/* Separate Kdown under canopy from patch-average Kdown below canopy layers */
				/* Using zone Kdown for exposed portion */
				Kdown_direct_covered = ( patch[0].Kdown_direct - zone[0].Kdown_direct
											* (1 - patch[0].snowpack.overstory_fraction) )
											/ patch[0].snowpack.overstory_fraction;
				Kdown_diffuse_covered = ( patch[0].Kdown_diffuse - zone[0].Kdown_diffuse
											* (1 - patch[0].snowpack.overstory_fraction) )
											/ patch[0].snowpack.overstory_fraction;
				Kdown_direct_exposed = zone[0].Kdown_direct;
				Kdown_diffuse_exposed = zone[0].Kdown_diffuse;
				PAR_direct_covered = ( patch[0].PAR_direct - zone[0].PAR_direct
											* (1 - patch[0].snowpack.overstory_fraction) )
											/ patch[0].snowpack.overstory_fraction;
				PAR_diffuse_covered = ( patch[0].PAR_diffuse - zone[0].PAR_diffuse
											* (1 - patch[0].snowpack.overstory_fraction) )
											/ patch[0].snowpack.overstory_fraction;
				PAR_direct_exposed = zone[0].PAR_direct;
				PAR_diffuse_exposed = zone[0].PAR_diffuse;

				/* Lundberg 1994 reduce conductance for snow vs. rain by factor of 10 */
				snow_melt_covered = snowpack_daily_F(
						current_date,
						command_line[0].verbose_flag,
						zone,
						patch,
						&patch[0].snowpack,
						basin[0].theta_noon,
						zone[0].metv.tday,
						zone[0].e_dewpoint,
						patch[0].gasnow/10.0,
						zone[0].metv.pa,
						zone[0].cloud_fraction,
						patch[0].rain_throughfall,
						patch[0].snow_throughfall,
						&Kdown_direct_covered,
						&Kup_direct_snow_covered,
						&Kdown_diffuse_covered,
						&Kup_diffuse_snow_covered,
						&PAR_direct_covered,
						&PAR_diffuse_covered,
						patch[0].soil_defaults[0][0].maximum_snow_energy_deficit,
						patch[0].soil_defaults[0][0].snow_water_capacity,
						patch[0].soil_defaults[0][0].snow_light_ext_coef,
						patch[0].soil_defaults[0][0].snow_melt_Tcoef,
						1.0,
						patch[0].snowpack.overstory_fraction,
						0);
				snow_melt_exposed = snowpack_daily_F(
						current_date,
						command_line[0].verbose_flag,
						zone,
						patch,
						&patch[0].snowpack,
						basin[0].theta_noon,
						zone[0].metv.tday,
						zone[0].e_dewpoint,
						patch[0].gasnow/10.0,
						zone[0].metv.pa,
						zone[0].cloud_fraction,
						patch[0].rain_throughfall,
						patch[0].snow_throughfall,
						&Kdown_direct_exposed,
						&Kup_direct_snow_exposed,
						&Kdown_diffuse_exposed,
						&Kup_diffuse_snow_exposed,
						&PAR_direct_exposed,
						&PAR_diffuse_exposed,
						patch[0].soil_defaults[0][0].maximum_snow_energy_deficit,
						patch[0].soil_defaults[0][0].snow_water_capacity,
						patch[0].soil_defaults[0][0].snow_light_ext_coef,
						patch[0].soil_defaults[0][0].snow_melt_Tcoef,
						0.0,
						(1-patch[0].snowpack.overstory_fraction),
						1);

				patch[0].snow_melt = (snow_melt_covered * patch[0].snowpack.overstory_fraction)
						+ (snow_melt_exposed * (1-patch[0].snowpack.overstory_fraction));
				patch[0].Kdown_direct = (Kdown_direct_covered * patch[0].snowpack.overstory_fraction)
						+ (Kdown_direct_exposed * (1-patch[0].snowpack.overstory_fraction));
				patch[0].Kdown_diffuse = (Kdown_diffuse_covered * patch[0].snowpack.overstory_fraction)
						+ (Kdown_diffuse_exposed * (1-patch[0].snowpack.overstory_fraction));
				patch[0].PAR_direct = (PAR_direct_covered * patch[0].snowpack.overstory_fraction)
						+ (PAR_direct_exposed * (1-patch[0].snowpack.overstory_fraction));
				patch[0].PAR_diffuse = (PAR_diffuse_covered * patch[0].snowpack.overstory_fraction)
						+ (PAR_diffuse_exposed * (1-patch[0].snowpack.overstory_fraction));

			}
			/* NO COVER FRACTION */
			else {
				if ( command_line[0].verbose_flag == -5 ){
					printf("\nSNOWPACK WITHOUT COVER FRACTION %lf",
						   patch[0].snowpack.overstory_fraction);
				}
				patch[0].snow_melt = snowpack_daily_F(
					current_date,
					command_line[0].verbose_flag,
					zone,
					patch,
					&patch[0].snowpack,
					basin[0].theta_noon,
					zone[0].metv.tday,
					zone[0].e_dewpoint,
					patch[0].gasnow/10.0,
					zone[0].metv.pa,
					zone[0].cloud_fraction,
					patch[0].rain_throughfall,
					patch[0].snow_throughfall,
					&patch[0].Kdown_direct,
					&Kup_direct_snow,
					&patch[0].Kdown_diffuse,
					&Kup_diffuse_snow,
					&patch[0].PAR_direct,
					&patch[0].PAR_diffuse,
					patch[0].soil_defaults[0][0].maximum_snow_energy_deficit,
					patch[0].soil_defaults[0][0].snow_water_capacity,
					patch[0].soil_defaults[0][0].snow_light_ext_coef,
					patch[0].soil_defaults[0][0].snow_melt_Tcoef,
					patch[0].snowpack.overstory_fraction,
					1.0,
					1);
					if (patch[0].snowpack.overstory_fraction == 0) {
						Kup_direct_snow_exposed = Kup_direct_snow;
						Kup_diffuse_snow_exposed = Kup_diffuse_snow;
						}
				}

			/* FOR ALL COVER FRACTIONS */
			patch[0].Kup_direct += Kup_direct_snow_exposed * (1 - patch[0].snowpack.overstory_fraction);
			patch[0].Kup_diffuse += Kup_diffuse_snow_exposed * (1 - patch[0].snowpack.overstory_fraction);

			patch[0].snowpack.water_equivalent_depth -= patch[0].snow_melt;
			patch[0].snowpack.sublimation = min(patch[0].snowpack.sublimation, patch[0].snowpack.water_equivalent_depth);
			patch[0].snowpack.height = patch[0].snowpack.water_equivalent_depth / 0.1; /* snow density ~ 0.1 */

			if (snow_melt_input == -999.0)
				patch[0].rain_throughfall += patch[0].snow_melt;
			/*else {
				patch[0].rain_throughfall += snow_melt_input;
				patch[0].snow_melt = snow_melt_input;
			}*/
			patch[0].snow_throughfall = 0.0;
			patch[0].snowpack.water_equivalent_depth -= patch[0].snowpack.sublimation;
			/* Force turbulent fluxes to 0 under snowpack */
			patch[0].ga = 0.0;
			patch[0].wind = 0.0;
		}

		else {
			if (snow_melt_input == -999.0)
			patch[0].rain_throughfall += patch[0].snowpack.water_equivalent_depth;
			patch[0].snow_throughfall = 0.0;
			patch[0].snowpack.water_equivalent_depth = 0.0;
			patch[0].snowpack.height = 0.0;
		}
	}
	else{
		/*--------------------------------------------------------------*/
		/*	Just to create symmetrical output for snow and no snow	*/
		/*	days we do some fake calls which snowpack_daily_F does	*/
		/*--------------------------------------------------------------*/
		temp = 1;
		temp = compute_radiative_fluxes(0,&temp,&temp,1,1,1);
		temp = compute_radiative_fluxes(0,&temp,&temp,1,1,1);
		temp = compute_radiative_fluxes(0,&temp,&temp,1,1,1);
		temp = compute_radiative_fluxes(0,&temp,&temp,1,1,1);
		patch[0].snow_melt = 0.0;
		patch[0].snowpack.energy_deficit = 0.001;
		patch[0].snowpack.Kstar_direct = 0.0;
		patch[0].snowpack.Kstar_diffuse = 0.0;
		patch[0].snowpack.APAR_direct = 0.0;
		patch[0].snowpack.APAR_diffuse = 0.0;
		patch[0].snowpack.water_equivalent_depth = 0.0;
	}

	if (patch[0].snowpack.water_equivalent_depth < 0.0001) {
		if (snow_melt_input == -999.0)
		patch[0].rain_throughfall += patch[0].snowpack.water_equivalent_depth;
		patch[0].snowpack.water_equivalent_depth = 0.0;
		patch[0].snowpack.energy_deficit = 0.001;
		patch[0].snowpack.surface_age = 0.0;
		patch[0].snowpack.T = 0.0;
		patch[0].snowpack.height = 0.0;
		}

	if ( command_line[0].verbose_flag == -5 ){
		printf("\n     AFTER SNOWPACK: Kup_direct=%lf Kup_diffuse=%lf",
			   patch[0].Kup_direct/86.4,
			   patch[0].Kup_diffuse/86.4);
	}

	if (snow_melt_input  > -999.0)  {
			patch[0].rain_throughfall += snow_melt_input;
			patch[0].snow_melt = snow_melt_input;
			}

	/*--------------------------------------------------------------*/
	/*	Cycle through patch layers with height less than the	*/
	/*	snowpack but more than  0				*/
	/*	Note that the rain throughfall should equal the*/
	/*	rain and snow melt getting through the snowpack.	*/
	/*	There should be no snow_throughfall if there is a snow	*/
	/*	pack (i.e. only moss layers will have any incident	*/
	/*	snow throughfall in the loop below)			*/
	/*	We then conceptually look at it as a snowpack 		*/
	/*	"HOVERING" above any patch layers lower than its current*/
	/*	maximum height.  This is fine since if we assume that	*/
	/*	The snowpack does not transmit shortwave or par		*/
	/*	no vapour fluxes will take place anyways and only	*/
	/*	respiration will occurr which we want .			*/
	/*								*/
	/*	Patches under the snowpack but over the pond.		*/
	/*	need to use previous day (or beginning of the day)	*/
	/*	snowpack height to avoid processing some strata		*/
	/*	twice							*/
	/*--------------------------------------------------------------*/
	/* Layers below snowpack and above pond */
	/*--------------------------------------------------------------*/
	for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
		if ( (preday_snowpack_height > 0.0) && (patch[0].layers[layer].height <= preday_snowpack_height) &&
			(patch[0].layers[layer].height > pond_height) ){
			if ( command_line[0].verbose_flag == -5 ){
				printf("\n     BELOW SNOWPACK AND ABOVE POND");
			}
			patch[0].Tday_surface_offset_final = 0.0;
			patch[0].Kdown_direct_final = patch[0].layers[layer].null_cover * patch[0].Kdown_direct;
			patch[0].Kdown_diffuse_final = patch[0].layers[layer].null_cover * patch[0].Kdown_diffuse;
			patch[0].PAR_direct_final = patch[0].layers[layer].null_cover * patch[0].PAR_direct;
			patch[0].PAR_diffuse_final = patch[0].layers[layer].null_cover * patch[0].PAR_diffuse;
			patch[0].rain_throughfall_final = patch[0].layers[layer].null_cover * patch[0].rain_throughfall;
			patch[0].snow_throughfall_final = patch[0].layers[layer].null_cover * patch[0].snow_throughfall;
			patch[0].NO3_throughfall_final = patch[0].layers[layer].null_cover * patch[0].NO3_throughfall;
			patch[0].wind_final = patch[0].layers[layer].null_cover * patch[0].wind;
			patch[0].T_canopy_final = patch[0].layers[layer].null_cover * patch[0].T_canopy;
			for ( stratum=0 ;stratum<patch[0].layers[layer].count; stratum++ ){

					canopy_stratum_daily_F(
						world,
						basin,
						hillslope,
						zone,
						patch,
						&(patch[0].layers[layer]),
						patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])],
						patch[0].shadow_strata[(patch[0].layers[layer].strata[stratum])],
						command_line,
						event,
						current_date );
			}
			patch[0].Kdown_direct = patch[0].Kdown_direct_final;
			patch[0].Kdown_diffuse = patch[0].Kdown_diffuse_final;
			patch[0].PAR_direct = patch[0].PAR_direct_final;
			patch[0].PAR_diffuse = patch[0].PAR_diffuse_final;
			patch[0].rain_throughfall = patch[0].rain_throughfall_final;
			patch[0].snow_throughfall = patch[0].snow_throughfall_final;
			patch[0].NO3_throughfall = patch[0].NO3_throughfall_final;
			patch[0].Tday_surface_offset = patch[0].Tday_surface_offset_final;
			patch[0].ga = patch[0].ga_final;
			patch[0].wind = patch[0].wind_final;
			patch[0].ustar = patch[0].ustar_final;
			patch[0].T_canopy = patch[0].T_canopy_final;
		}
	}

	/*--------------------------------------------------------------*/
	/*	Layers below the pond.					*/
	/*--------------------------------------------------------------*/
	for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
		if (patch[0].layers[layer].height <= pond_height){
			if ( command_line[0].verbose_flag == -5 ){
				printf("\n     BELOW POND (INCLUDING SURFACE)");
			}
			patch[0].Tday_surface_offset_final = 0.0;
			patch[0].Kdown_direct_final = patch[0].layers[layer].null_cover * patch[0].Kdown_direct;
			patch[0].Kdown_diffuse_final = patch[0].layers[layer].null_cover * patch[0].Kdown_diffuse;
			patch[0].PAR_direct_final = patch[0].layers[layer].null_cover * patch[0].PAR_direct;
			patch[0].PAR_diffuse_final = patch[0].layers[layer].null_cover * patch[0].PAR_diffuse;
			patch[0].rain_throughfall_final = patch[0].layers[layer].null_cover * patch[0].rain_throughfall;
			patch[0].snow_throughfall_final = patch[0].layers[layer].null_cover * patch[0].snow_throughfall;
			patch[0].NO3_throughfall_final = patch[0].layers[layer].null_cover * patch[0].NO3_throughfall;
			patch[0].wind_final = patch[0].layers[layer].null_cover * patch[0].wind;
			patch[0].T_canopy_final = patch[0].layers[layer].null_cover * patch[0].T_canopy;
			for ( stratum=0 ; stratum<patch[0].layers[layer].count; stratum++ ){


					canopy_stratum_daily_F(
						world,
						basin,
						hillslope,
						zone,
						patch,
						&(patch[0].layers[layer]),
						patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])],
						patch[0].shadow_strata[(patch[0].layers[layer].strata[stratum])],
						command_line,
						event,
						current_date );
			}
			patch[0].Kdown_direct = patch[0].Kdown_direct_final;
			patch[0].Kdown_diffuse = patch[0].Kdown_diffuse_final;
			patch[0].PAR_direct = patch[0].PAR_direct_final;
			patch[0].PAR_diffuse = patch[0].PAR_diffuse_final;
			patch[0].rain_throughfall = patch[0].rain_throughfall_final;
			patch[0].snow_throughfall = patch[0].snow_throughfall_final;
			patch[0].NO3_throughfall = patch[0].NO3_throughfall_final;
			patch[0].Tday_surface_offset = patch[0].Tday_surface_offset_final;
			patch[0].ga = patch[0].ga_final;
			patch[0].wind = patch[0].wind_final;
			patch[0].ustar = patch[0].ustar_final;
			patch[0].T_canopy = patch[0].T_canopy_final;
		}
	}

	if ( command_line[0].verbose_flag == -5 ){
		printf("\n     PATCH DAILY POST LAYERS: ga=%lf Kdowndirpch=%lf Kdowndiffpch=%lf rainthru=%lf snowthru=%lf wind=%lf ustar=%lf Tcan=%lf",
			   patch[0].ga,patch[0].Kdown_direct/86.4, patch[0].Kdown_diffuse/86.4,
			   patch[0].rain_throughfall, patch[0].snow_throughfall,
			   patch[0].wind, patch[0].ustar,
			   patch[0].T_canopy);
	}

	/*--------------------------------------------------------------*/
	/*	Need to account for snow "throughfall" that is a result	*/
	/*	of leaves dropping, reducing potential interception, 	*/
	/*	and thus reducing snow storage.	This should be small	*/
	/*	enough (and generally in the fall) to ignore melting	*/
	/*	of this snow.						*/
	/*--------------------------------------------------------------*/
	patch[0].snowpack.water_equivalent_depth += patch[0].snow_throughfall;

	/*--------------------------------------------------------------*/
	/*	Do the pond energy balance now.				*/
	/*	Currently we just throw the pond in as rain.		*/
	/* 	before adding in detention store, determine input	*/
	/*	due to atm N wet dep concentration			*/
	/*--------------------------------------------------------------*/

	/*--------------------------------------------------------------*/
	/*      added in nitrogen deposition                            */
	/*	will consider N deposition as a concentration		*/
	/*	in throughfall - at moment				*/
	/*	simply added N deposition as a total flux		*/
	/*--------------------------------------------------------------*/


	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].fertilizer_NO3.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].fertilizer_NO3.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].fertilizer_NO3.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].fertilizer_NO3.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].fertilizer_NO3.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				fertilizer_NO3 = clim_event.value;
				}
			else fertilizer_NO3 = 0.0;
			}
		else fertilizer_NO3 = patch[0].landuse_defaults[0][0].fertilizer_NO3;
		}
	else fertilizer_NO3 = patch[0].landuse_defaults[0][0].fertilizer_NO3;

	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].fertilizer_NH4.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].fertilizer_NH4.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].fertilizer_NH4.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].fertilizer_NH4.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].fertilizer_NH4.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				fertilizer_NH4 = clim_event.value;
				}
			else fertilizer_NH4 = 0.0;
			}
		else fertilizer_NH4 = patch[0].landuse_defaults[0][0].fertilizer_NH4;
		}
	else fertilizer_NH4 = patch[0].landuse_defaults[0][0].fertilizer_NH4;

	/*
	if (patch[0].drainage_type == STREAM) {
		fertilizer_NO3 = 0.0;
		fertilizer_NH4 = 0.0;
		}
	*/

	patch[0].fertilizer_NO3_in = fertilizer_NO3;
	patch[0].fertilizer_NH4_in = fertilizer_NH4;

	patch[0].fertilizer_NO3 += fertilizer_NO3;
	patch[0].fertilizer_NH4 += fertilizer_NH4;
	//patch[0].surface_NO3 += zone[0].ndep_NO3;
	NB_CP(1);
	patch[0].surface_NO3 += 0.5 * patch[0].NO3_throughfall;
	/* NH4 deposition goes to the soil mineral N pool (where adsorption, nitrification
	   and uptake act); left in surface_NH4 it drained to groundwater at
	   sat_to_gw_coeff per day, bypassing the soil, and was most of stream NH4 */
	patch[0].soil_ns.sminn += zone[0].ndep_NH4;

	/*--------------------------------------------------------------*/
	/*	a certain amount of surface_N is incorporated into the */
	/*	soil each day - we used 66% based on fertilizer experiments 	*/
	/*	Agronomy Guide 1989-1990 pg 17, Penn State web site fact sheet */
	/*--------------------------------------------------------------*/
	FERT_TO_SOIL = 0.66;
	if (patch[0].fertilizer_NH4 > ZERO) {
		surfaceN_to_soil = FERT_TO_SOIL * patch[0].fertilizer_NH4;
		patch[0].fertilizer_NH4 -= surfaceN_to_soil;
		patch[0].soil_ns.sminn += surfaceN_to_soil;
		}

	if (patch[0].fertilizer_NO3 > ZERO) {
		surfaceN_to_soil = FERT_TO_SOIL * patch[0].fertilizer_NO3;
		patch[0].fertilizer_NO3 -= surfaceN_to_soil;
		patch[0].soil_ns.nitrate += surfaceN_to_soil;
		}


	/*--------------------------------------------------------------*/
	/* adjust PH using data patch level inputs			*/
	/*--------------------------------------------------------------*/
	if (patch[0].base_stations != NULL) {
		inx = patch[0].base_stations[0][0].dated_input[0].PH.inx;
		if (inx > -999) {
			clim_event = patch[0].base_stations[0][0].dated_input[0].PH.seq[inx];
			while (julday(clim_event.edate) < julday(current_date)) {
				patch[0].base_stations[0][0].dated_input[0].PH.inx += 1;
				inx = patch[0].base_stations[0][0].dated_input[0].PH.inx;
				clim_event = patch[0].base_stations[0][0].dated_input[0].PH.seq[inx];
				}
			if ((clim_event.edate.year != 0) && ( julday(clim_event.edate) == julday(current_date)) ) {
				patch[0].PH = clim_event.value;
				}
			}
		}


	/*	Add rain throughfall to detention store for infiltration	*/
	/*	and evaporation routines.									*/

	patch[0].detention_store += 0.5 * patch[0].rain_throughfall;
	patch[0].surface_NO3 += 0.5 * patch[0].NO3_throughfall;


	/* Calculate det store, litter, and bare soil evap first */

	NB_CP(2);
	surface_daily_F(
					world,
					basin,
					hillslope,
					zone,
					patch,
					command_line,
					event,
					current_date );

	if ( command_line[0].verbose_flag == -5 ){
		printf("\n     AFTER SURFACE: Kup_direct=%lf Kup_diffuse=%lf",
			   patch[0].Kup_direct/86.4,
			   patch[0].Kup_diffuse/86.4);
	}

	NB_CP(11);
	patch[0].detention_store += 0.5 * patch[0].rain_throughfall;

	/*--------------------------------------------------------------*/
	/* if there is hourly rain input, don't run the daily infiltration	*/
	/*--------------------------------------------------------------*/
	if (zone[0].hourly_rain_flag!=1) {
		/*--------------------------------------------------------------*/
		/* 	Above ground Hydrologic Processes			*/
		/* 	compute infiltration into the soil			*/
		/*	from snowmelt or rain_throughfall			*/
		/*	for now assume that all water infilatrates		*/
		/*	and some may be lost to deeper groundwater		*/
		/*--------------------------------------------------------------*/
		net_inflow = 0.0;
		duration = 0.0;
		if (patch[0].detention_store > ZERO) {
			/*------------------------------------------------------------------------*/
			/*	drainage to a deeper groundwater store				  */
			/*	move both nitrogen and water				    	*/
			/*------------------------------------------------------------------------*/
			if (command_line[0].gw_flag > 0) {
			if ( update_gw_drainage(patch,
					hillslope,
					zone,
					command_line,
					current_date) != 0) {
					fprintf(stderr,"fATAL ERROR: in update_decomp() ... Exiting\n");
					exit(EXIT_FAILURE);
				}
			}
			NB_CP(12);
			net_inflow = patch[0].detention_store;
			/*--------------------------------------------------------------*/
			/*      - if rain duration is zero, then input is from snow     */
			/*      melt  assume full daytime duration                      */
			/*--------------------------------------------------------------*/
			if (zone[0].rain_duration <= ZERO) {
				duration = zone[0].metv.dayl/(86400);
				}
			else duration = zone[0].rain_duration/(86400);

			if (patch[0].rootzone.depth > ZERO)	{
				infiltration = compute_infiltration(
					command_line[0].verbose_flag,
					patch[0].sat_deficit_z,
					patch[0].rootzone.S,
					patch[0].Ksat_vertical,
					patch[0].soil_defaults[0][0].Ksat_0_v,
					patch[0].soil_defaults[0][0].mz_v,
					patch[0].soil_defaults[0][0].porosity_0,
					patch[0].soil_defaults[0][0].porosity_decay,
					net_inflow,
					duration,
					patch[0].soil_defaults[0][0].psi_air_entry);
				}

			else {
				infiltration = compute_infiltration(
					command_line[0].verbose_flag,
					patch[0].sat_deficit_z,
					patch[0].S,
					patch[0].Ksat_vertical,
					patch[0].soil_defaults[0][0].Ksat_0_v,
					patch[0].soil_defaults[0][0].mz_v,
					patch[0].soil_defaults[0][0].porosity_0,
					patch[0].soil_defaults[0][0].porosity_decay,
					net_inflow,
					duration,
					patch[0].soil_defaults[0][0].psi_air_entry);
			}

		}
		else infiltration = 0.0;

		if (infiltration < 0.0) {
			printf("\nInfiltration %lf < 0 for %d on %ld",
				infiltration,
				patch[0].ID, current_date.day);
		}
		/*--------------------------------------------------------------*/
		/* determine fate of hold infiltration excess in detention store */
		/* infiltration excess will removed during routing portion	*/
		/*--------------------------------------------------------------*/

		infiltration = min(infiltration,patch[0].detention_store);

		/*--------------------------------------------------------------*/
		/* now take infiltration out of detention store 	*/
		/*--------------------------------------------------------------*/

		if (infiltration > ZERO)
			prop_detention_store_infiltrated = infiltration/patch[0].detention_store;

		patch[0].detention_store -= infiltration;
			/*--------------------------------------------------------------*/
			/*	Determine if the infifltration will fill up the unsat	*/
			/*	zone or not.						*/
			/*	We use the strict assumption that sat deficit is the	*/
			/*	amount of water needed to saturate the soil.		*/
			/*--------------------------------------------------------------*/

		if (infiltration > ZERO) {
			/*--------------------------------------------------------------*/
			/*	Update patch level soil moisture with final infiltration.	*/
			/*--------------------------------------------------------------*/
			update_soil_moisture(
				command_line[0].verbose_flag,
				infiltration,
				net_inflow,
				patch,
				command_line,
				current_date );
		}

		patch[0].recharge = infiltration;

		/*--------------------------------------------------------------*/
		/* added an surface N flux to surface N pool	and		*/
		/* allow infiltration of surface N				*/
		/*--------------------------------------------------------------*/
		if ((command_line[0].grow_flag > 0) && (infiltration > ZERO)) {
			patch[0].soil_ns.DON += ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_DON);
			patch[0].soil_cs.DOC += ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_DOC);
			patch[0].soil_ns.nitrate += ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_NO3);
			patch[0].surface_NO3 -= ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_NO3);
			patch[0].soil_ns.sminn += ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_NH4);
			patch[0].surface_NH4 -= ((infiltration
					/ prop_detention_store_infiltrated) * patch[0].surface_NH4);
			patch[0].surface_DOC -= ((infiltration
							/ prop_detention_store_infiltrated) * patch[0].surface_DOC);
			patch[0].surface_DON -= ((infiltration
							/ prop_detention_store_infiltrated) * patch[0].surface_DON);
				}

	} // end if hourly rain flag
	NB_CP(13);
	/*--------------------------------------------------------------*/
	/*	FATES backend (-demog): FATES transpiration; in mode 2 it	*/
	/*	replaces the strata transpiration demand summed below	*/
	/*	(design doc 12, Phase 2).				*/
	/*--------------------------------------------------------------*/
	if (command_line[0].demog_flag)
		veg_host_transpiration(zone, patch, command_line);
	/*--------------------------------------------------------------*/
	/*	Calculate patch level transpiration			*/
	/*--------------------------------------------------------------*/
	patch[0].transpiration_sat_zone = 0.0;
	patch[0].transpiration_unsat_zone = 0.0;
	patch[0].evaporation = patch[0].snowpack.sublimation;
	patch[0].PET = 0.0;
	patch[0].rain_stored = patch[0].litter.rain_stored;
	patch[0].snow_stored = 0.0;
	patch[0].ndf.plant_potential_ndemand = 0.0;
	patch[0].net_plant_psn = 0.0;
	patch[0].totalc = 0.0;
	patch[0].totaln = 0.0;
	patch[0].lai = 0.0;
	patch[0].canopy_rain_stored = 0.0;
	patch[0].canopy_snow_stored = 0.0;
	unsat_zone_patch_demand = patch[0].exfiltration_unsat_zone;
	sat_zone_patch_demand = patch[0].exfiltration_sat_zone;
	for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
		/*--------------------------------------------------------------*/
		/*	Cycle through the canopy strata in this layer		*/
		/*								*/
		/*	We assume that the stratum already has computed a	*/
		/*	unsat_zone and sat_zone transpiration demand based on	*/
		/*	its rooting depth profile.				*/
		/*--------------------------------------------------------------*/
		for ( stratum=0 ; stratum<patch[0].layers[layer].count; stratum++ ){
			strata =
				patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])];
			/*--------------------------------------------------------------*/
			/*	Add up nitrogen demand					*/
			/*--------------------------------------------------------------*/
			patch[0].ndf.plant_potential_ndemand += strata[0].cover_fraction
				* (strata[0].ndf.potential_N_uptake);
			/*--------------------------------------------------------------*/
			/*	Add up evaporation.					*/
			/*--------------------------------------------------------------*/
			patch[0].evaporation +=	strata[0].cover_fraction
				* (strata[0].evaporation +	strata[0].sublimation) ;
			/*--------------------------------------------------------------*/
			/*      Add up canopy snow and rain stored for water balance.   */
			/*--------------------------------------------------------------*/
			patch[0].rain_stored += strata->cover_fraction * strata->rain_stored ;
			patch[0].snow_stored += strata->cover_fraction * strata->snow_stored ;
			/*--------------------------------------------------------------*/
			/*	Add uptranspiration demand 				*/
			/*--------------------------------------------------------------*/
			unsat_zone_patch_demand += strata->cover_fraction
				* strata->transpiration_unsat_zone;
			sat_zone_patch_demand += strata->cover_fraction
				* strata->transpiration_sat_zone;
			if ( command_line[0].verbose_flag > 1 ) {
				printf("\n%ld %ld %ld  -334.1 ",
					current_date.year, current_date.month, current_date.day);
				printf("\n %d %f %f %f %f %f %f %f", strata->ID,
					strata->cover_fraction,	strata->evaporation,
					strata->sublimation,strata->snow_stored,strata->rain_stored,
					strata->transpiration_unsat_zone,
					strata->transpiration_sat_zone);
			}
		}
	}

			/*--------------------------------------------------------------*/
		/* add canopy evaporation and snow sublimation to PET						*/
			/*--------------------------------------------------------------*/
		patch[0].PET = patch[0].evaporation+patch[0].surface_PET;

	if ( command_line[0].verbose_flag > 1 ) {
		printf("\n%ld %ld %ld  -335.1 ",
			current_date.year, current_date.month, current_date.day);
		printf("\n %d %f %f %f %f %f %f",
			patch[0].ID, patch[0].evaporation, patch[0].evaporation_surf,
			patch[0].rain_stored, patch[0].snow_stored, unsat_zone_patch_demand,
			sat_zone_patch_demand);
	}

	if ( command_line[0].verbose_flag == -5 ){
		printf("\n***ET DEMANDS START: rzdepth=%lf rzstor=%lf rzS=%lf rzFC=%lf rzpotsat=%lf unsatstor=%lf FC=%lf WP=%lf\n***                  S=%lf satdefz_preday=%lf satdefz=%lf satdef=%lf exfil_unsat=%lf exfil_sat=%lf unsatdemand=%lf satdemand=%lf",
			   patch[0].rootzone.depth,
			   patch[0].rz_storage,
			   patch[0].rootzone.S,
			   patch[0].rootzone.field_capacity,
			   patch[0].rootzone.potential_sat,
			   patch[0].unsat_storage,
			   patch[0].field_capacity,
			   patch[0].wilting_point,
			   patch[0].S,
			   patch[0].preday_sat_deficit_z,
			   patch[0].sat_deficit_z,
			   patch[0].sat_deficit,
			   patch[0].exfiltration_unsat_zone,
			   patch[0].exfiltration_sat_zone,
			   unsat_zone_patch_demand,
			   sat_zone_patch_demand);
	}


	/*--------------------------------------------------------------*/
	/* 	Fulfill transpiration demands				*/
	/*--------------------------------------------------------------*/
	/*--------------------------------------------------------------*/
	/*	Remember the transpiration demands.			*/
	/*--------------------------------------------------------------*/
	unsat_zone_patch_demand_initial = unsat_zone_patch_demand;
	sat_zone_patch_demand_initial = sat_zone_patch_demand;
	/*--------------------------------------------------------------*/
	/*	Figure out how much of the demand for unsat and sat zone*/
	/*	is met by supply from the zone.				*/
	/*	Update the storages while we are at it.			*/
	/*	We do not allow excess unsat storage demand beyond 	*/
	/*	current storage and what is available through cap rise. */
	/*	  Sat zone demand is not strictly limited here,		*/
	/*	although it is limited previously in 			*/
	/*	previously by rooting depth/ sat_deficit_z) 		*/
	/*								*/
	/*	this follows because					*/
	/*	ii) if the sat_zone demand is high it is because the	*/
	/*		water table is high - which means there will 	*/
	/*		is no problem meeting the sat_zone demand	*/
	/*	iii) if the unsat_zone demand is high the end of day	*/
	/*		cap rise will fill up the the unsat zone anyways*/
	/*		(note however that demands over field capacity	*/
	/*		of the unsat zone will not even be satisfied 	*/
	/*		by cap rise but thats too bad).			*/
	/*								*/
	/*	Note that the demands were decided based on 		*/
	/*	water table depths BEFORE infiltration and may bias	*/
	/*	demands on unsat zone.  However given that infiltration	*/
	/*	is big during a rain and demand small during rain it	*/
	/*	 is likely not a big deal.				*/
	/*--------------------------------------------------------------*/

	/*-------------------------------------------------------------------------*/
	/*	Compute current actual depth to water table				*/
	/*-------------------------------------------------------------------------*/
	patch[0].sat_deficit_z = compute_z_final(
		command_line[0].verbose_flag,
		patch[0].soil_defaults[0][0].porosity_0,
		patch[0].soil_defaults[0][0].porosity_decay,
		patch[0].soil_defaults[0][0].soil_depth,
		0.0,
		-1.0 * patch[0].sat_deficit);


	available_sat_water = min((compute_delta_water(
			0,
			patch[0].soil_defaults[0][0].porosity_0,
			patch[0].soil_defaults[0][0].porosity_decay,
			patch[0].soil_defaults[0][0].soil_depth,
			patch[0].rootzone.depth,
			patch[0].sat_deficit_z)), sat_zone_patch_demand);

	available_sat_water = max(available_sat_water, 0.0);

	temp = patch[0].sat_deficit_z;
	patch[0].sat_deficit_z = compute_z_final(
		command_line[0].verbose_flag,
		patch[0].soil_defaults[0][0].porosity_0,
		patch[0].soil_defaults[0][0].porosity_decay,
		patch[0].soil_defaults[0][0].soil_depth,
		0.0,
		-1.0 * (patch[0].sat_deficit+available_sat_water));

	/* to prevent instability if available sat water is close to soil depth  don't allow its use */
	if ((patch[0].soil_defaults[0][0].soil_depth - patch[0].sat_deficit_z) < ZERO) {
			patch[0].sat_deficit_z = temp;
			available_sat_water = 0.0;
	}


	patch[0].sat_deficit += available_sat_water;
	sat_zone_patch_demand -= available_sat_water;


		/*--------------------------------------------------------------*/
		/* 	leave behind field capacity			*/
		/*	if sat deficit has been lowered			*/
		/*	this should be an interactive process, we will use 	*/
		/*	0th order approximation					*/
		/* 	we do not do this once sat def is below 0.9 soil depth	*/
		/*     we use 0.9 to prevent numerical instability		*/
		/*--------------------------------------------------------------*/
		if (available_sat_water > ZERO) {
	       		add_field_capacity = compute_layer_field_capacity(
				command_line[0].verbose_flag,
				patch[0].soil_defaults[0][0].theta_psi_curve,
				patch[0].soil_defaults[0][0].psi_air_entry,
				patch[0].soil_defaults[0][0].pore_size_index,
				patch[0].soil_defaults[0][0].p3,
				patch[0].soil_defaults[0][0].p4,
				patch[0].soil_defaults[0][0].porosity_0,
				patch[0].soil_defaults[0][0].porosity_decay,
				patch[0].sat_deficit_z,
				patch[0].sat_deficit_z,
				temp);
			add_field_capacity = max(add_field_capacity, 0.0);
			patch[0].sat_deficit += add_field_capacity;
			if ((patch[0].sat_deficit_z > patch[0].rootzone.depth) && (patch[0].preday_sat_deficit_z > patch[0].rootzone.depth))
				patch[0].unsat_storage += add_field_capacity;

			else if ((patch[0].sat_deficit_z <= patch[0].rootzone.depth) && (patch[0].preday_sat_deficit_z <= patch[0].rootzone.depth))
				patch[0].rz_storage += add_field_capacity;
			else  {
				patch[0].rz_storage += add_field_capacity * (patch[0].rootzone.depth -patch[0].preday_sat_deficit_z)
					/ (patch[0].sat_deficit_z -patch[0].preday_sat_deficit_z);
				patch[0].unsat_storage += add_field_capacity * (patch[0].sat_deficit_z - patch[0].rootzone.depth)
					/ (patch[0].sat_deficit_z -patch[0].preday_sat_deficit_z);
			}
		}

	/*--------------------------------------------------------------*/
	/*	See how much of  unsat zone demand can be 		*/
	/*	met and still field capacity. 				*/
	/*--------------------------------------------------------------*/
    if (patch[0].rootzone.depth > ZERO ) { /* VEG CASE */
		water_above_field_cap = max((patch[0].rz_storage - patch[0].rootzone.field_capacity), 0);
		water_above_field_cap = min(unsat_zone_patch_demand, water_above_field_cap);
		patch[0].rz_storage -= water_above_field_cap;
		unsat_zone_patch_demand -= water_above_field_cap;
	}
	else { /* NO VEG CASE (NEED TO CHECK THIS) */
		water_above_field_cap = max((patch[0].unsat_storage - patch[0].field_capacity), 0);
		water_above_field_cap = min(unsat_zone_patch_demand, water_above_field_cap);
		patch[0].unsat_storage -= water_above_field_cap;
		unsat_zone_patch_demand -= water_above_field_cap;
	}

	/*--------------------------------------------------------------*/
	/*	compute new field capacity				*/
	/*--------------------------------------------------------------*/

	if (patch[0].rootzone.depth > ZERO ) { /* VEG CASE */
		if (patch[0].sat_deficit_z < patch[0].rootzone.depth)  {
			patch[0].rootzone.field_capacity = compute_layer_field_capacity(
				command_line[0].verbose_flag,
				patch[0].soil_defaults[0][0].theta_psi_curve,
				patch[0].soil_defaults[0][0].psi_air_entry,
				patch[0].soil_defaults[0][0].pore_size_index,
				patch[0].soil_defaults[0][0].p3,
				patch[0].soil_defaults[0][0].p4,
				patch[0].soil_defaults[0][0].porosity_0,
				patch[0].soil_defaults[0][0].porosity_decay,
				patch[0].sat_deficit_z,
				patch[0].rootzone.depth, 0.0);

			patch[0].field_capacity = 0.0;
			}
		else  {
			patch[0].rootzone.field_capacity = compute_layer_field_capacity(
				command_line[0].verbose_flag,
				patch[0].soil_defaults[0][0].theta_psi_curve,
				patch[0].soil_defaults[0][0].psi_air_entry,
				patch[0].soil_defaults[0][0].pore_size_index,
				patch[0].soil_defaults[0][0].p3,
				patch[0].soil_defaults[0][0].p4,
				patch[0].soil_defaults[0][0].porosity_0,
				patch[0].soil_defaults[0][0].porosity_decay,
				patch[0].sat_deficit_z,
				patch[0].rootzone.depth, 0.0);

			patch[0].field_capacity = compute_layer_field_capacity(
				command_line[0].verbose_flag,
				patch[0].soil_defaults[0][0].theta_psi_curve,
				patch[0].soil_defaults[0][0].psi_air_entry,
				patch[0].soil_defaults[0][0].pore_size_index,
				patch[0].soil_defaults[0][0].p3,
				patch[0].soil_defaults[0][0].p4,
				patch[0].soil_defaults[0][0].porosity_0,
				patch[0].soil_defaults[0][0].porosity_decay,
				patch[0].sat_deficit_z,
				patch[0].sat_deficit_z, 0.0) - patch[0].rootzone.field_capacity;
			}

		if (patch[0].sat_deficit_z > patch[0].rootzone.depth)
				water_below_field_cap = patch[0].rootzone.field_capacity - patch[0].rz_storage;
		else
			water_below_field_cap = patch[0].rootzone.field_capacity - patch[0].rz_storage - (patch[0].rootzone.potential_sat-patch[0].sat_deficit);
		} /* END VEG CASE */

	else  { /* NO VEG CASE (NEED TO CHECK THIS) */
			patch[0].field_capacity = compute_layer_field_capacity(
			   command_line[0].verbose_flag,
			   patch[0].soil_defaults[0][0].theta_psi_curve,
			   patch[0].soil_defaults[0][0].psi_air_entry,
			   patch[0].soil_defaults[0][0].pore_size_index,
			   patch[0].soil_defaults[0][0].p3,
			   patch[0].soil_defaults[0][0].p4,
			   patch[0].soil_defaults[0][0].porosity_0,
			   patch[0].soil_defaults[0][0].porosity_decay,
			   patch[0].sat_deficit_z,
			   patch[0].sat_deficit_z, 0.0);

		water_below_field_cap = patch[0].field_capacity - patch[0].unsat_storage;
		} /* END NO VEG CASE */



	/*--------------------------------------------------------------*/
	/*	fill the leftover demand with cap rise.			*/
	/*	first fill unsat storage (if unsat below rooting zone exists */
	/*     fill to field capacity with cap_rise */
	/*     then allow water to move to rooting zone storage */
	/*--------------------------------------------------------------*/
 	if (patch[0].sat_deficit_z >= patch[0].rootzone.depth ){
  		unsat_deficit = patch[0].field_capacity-patch[0].unsat_storage;
		unsat_deficit = max(0.0, unsat_deficit);
        	if (patch[0].rootzone.potential_sat > patch[0].rz_storage)
			rz_deficit = patch[0].rootzone.potential_sat - patch[0].rz_storage;
		else  rz_deficit=0;
	}
   	else {
       		 unsat_deficit = 0.0;
        	if (patch[0].sat_deficit > patch[0].rz_storage){
			rz_deficit = patch[0].sat_deficit - patch[0].rz_storage;
		}
		else  {rz_deficit=0.0;}
    	}

	cap_rise_to_unsat = min(patch[0].potential_cap_rise, unsat_deficit);
	patch[0].unsat_storage += cap_rise_to_unsat;
	cap_rise_to_rz_storage = min(patch[0].potential_cap_rise-cap_rise_to_unsat, unsat_zone_patch_demand);
	cap_rise_to_rz_storage = min(rz_deficit, cap_rise_to_rz_storage);
	patch[0].rz_storage += cap_rise_to_rz_storage;

	patch[0].cap_rise = (cap_rise_to_unsat + cap_rise_to_rz_storage);
	patch[0].potential_cap_rise -= patch[0].cap_rise;
	patch[0].sat_deficit += patch[0].cap_rise;

	/*--------------------------------------------------------------*/
	/*	Now supply the remaining demand with water left in	*/
	/*	the unsat zone.  We are going below field cap now!!	*/
	/*	First guess at change in sat storage to meet demand.	*/
	/*--------------------------------------------------------------*/
	delta_unsat_zone_storage = min(unsat_zone_patch_demand, patch[0].rz_storage);
	if ((patch[0].rz_storage > ZERO) && (patch[0].sat_deficit > ZERO) && (patch[0].psi_max_veg < 0)) {

		patch[0].wilting_point = exp(-1.0*log(-1.0*100.0*patch[0].psi_max_veg/patch[0].soil_defaults[0][0].psi_air_entry)
									 * patch[0].soil_defaults[0][0].pore_size_index);
		patch[0].wilting_point *= (min(patch[0].sat_deficit, patch[0].rootzone.potential_sat));
		delta_unsat_zone_storage = min(patch[0].rz_storage-patch[0].wilting_point, delta_unsat_zone_storage);
		delta_unsat_zone_storage = max(delta_unsat_zone_storage, 0.0);
		}
	else {
		patch[0].wilting_point = 0;
		}


	patch[0].rz_storage -= delta_unsat_zone_storage;
	unsat_zone_patch_demand -= delta_unsat_zone_storage;

	/*--------------------------------------------------------------*/
	/* move nitrogen with cap rise 					*/
	/* we don't do this yet as we do not movve nitrate from unsat to sat stores */
	/*--------------------------------------------------------------*/
 	available_sat_water = compute_delta_water(
                command_line[0].verbose_flag,
                patch[0].soil_defaults[0][0].porosity_0,
                patch[0].soil_defaults[0][0].porosity_decay,
                patch[0].soil_defaults[0][0].soil_depth,
                patch[0].soil_defaults[0][0].soil_depth, patch[0].sat_deficit_z);

	/*--------------------------------------------------------------*/
	/* 	Resolve plant uptake and soil microbial N demands	*/
	/*--------------------------------------------------------------*/
	if (command_line[0].grow_flag > 0)  {
		NB_CP(3);
		/* FATES mode 3: plant N demand = FATES RD uptake capacity */
		if (command_line[0].demog_flag)
			veg_host_ndemand(patch, command_line);
		/* -demog_nneed: plant-priority competition, -demog_ncomp: competition-only plant demand (host);
		   otherwise RHESSys's */
		if (!((command_line[0].demog_flag == 3) && (command_line[0].demog_nneed || (command_line[0].demog_ncomp > 1.0) || (command_line[0].demog_ncomp_need > 0.0))
		      && veg_host_sminn_competition(patch, command_line)))
                resolve_sminn_competition(&(patch[0].soil_ns),patch[0].surface_NO3,
                        patch[0].surface_NH4,
                        patch[0].rootzone.depth,
                        patch[0].soil_defaults[0][0].active_zone_z,
                        patch[0].soil_defaults[0][0].N_decay_rate,
                        &(patch[0].ndf));
		/* FATES mode 3: the granted plant uptake goes to FATES */
		if (command_line[0].demog_flag)
			veg_host_nuptake(patch, command_line);
	}
	/* N-competition diagnostic (output only): RHESSYS_NCOMP_DIAG=<patch ID>
	   writes ncomp_diag.csv (that patch + area-weighted daily means over all patches) */
	{
		void ncomp_diag(struct patch_object *, struct date);
		ncomp_diag(patch, current_date);
	}
	/*--------------------------------------------------------------*/
	/*	Reduce the stratum actual transpiration and compute 	*/
	/*	final N-uptake and daily allocation as a function 	*/
	/*	of available C and N (if growth flag is on)		*/
	/* 	we reduce carbon flux by current water use efficiency 	*/
	/*--------------------------------------------------------------*/

	patch[0].trans_reduc_perc = 1.0;
	transpiration_reduction_percent = 1.0;

	if (patch[0].rootzone.depth > ZERO ) {
	if (( unsat_zone_patch_demand_initial + sat_zone_patch_demand_initial) > ZERO)
		transpiration_reduction_percent = (1.0-(unsat_zone_patch_demand + sat_zone_patch_demand)/(unsat_zone_patch_demand_initial + sat_zone_patch_demand_initial));
	else
		transpiration_reduction_percent = 1.0;
	}

	transpiration_reduction_percent = max(transpiration_reduction_percent, 0);
	transpiration_reduction_percent = min(transpiration_reduction_percent, 1.0);

	if ( command_line[0].verbose_flag == -5 ){
		printf("\n***START: exfil_unsat=%lf exfil_sat=%lf unsatdemand_ini=%lf unsatdemand=%lf satdemand_ini=%lf satdemand=%lf",
			   patch[0].exfiltration_unsat_zone,
			   patch[0].exfiltration_sat_zone,
			   unsat_zone_patch_demand_initial,
			   unsat_zone_patch_demand,
			   sat_zone_patch_demand_initial,
			   sat_zone_patch_demand);
	}


	if ( unsat_zone_patch_demand_initial > ZERO ){
		patch[0].exfiltration_unsat_zone = patch[0].exfiltration_unsat_zone
			* (1 - unsat_zone_patch_demand / unsat_zone_patch_demand_initial );
		patch[0].transpiration_unsat_zone = patch[0].transpiration_unsat_zone
			* (1 - unsat_zone_patch_demand / unsat_zone_patch_demand_initial );
		if ( command_line[0].verbose_flag == -5 ){
			printf("\n***CASE1 TRIGGERED: exfil_unsat=%lf demand_ini=%lf demand=%lf",patch[0].exfiltration_unsat_zone,unsat_zone_patch_demand_initial,unsat_zone_patch_demand);
			}
		}
	if ( sat_zone_patch_demand_initial > ZERO ) {
		patch[0].exfiltration_sat_zone = patch[0].exfiltration_sat_zone
			* (1 - sat_zone_patch_demand /  sat_zone_patch_demand_initial );
		patch[0].transpiration_sat_zone = patch[0].transpiration_sat_zone
			* (1 - sat_zone_patch_demand /  sat_zone_patch_demand_initial );
		if ( command_line[0].verbose_flag == -5 ){
			printf("\n***CASE2 TRIGGERED: exfil_sat=%lf demand_ini=%lf demand=%lf",patch[0].exfiltration_sat_zone,sat_zone_patch_demand_initial,sat_zone_patch_demand);
		}
		}

	patch[0].trans_reduc_perc = transpiration_reduction_percent;

	/*--------------------------------------------------------------*/
	/* add soil evap to PET																					*/
	/* not needed as PET included above 				*/
	/*--------------------------------------------------------------*/
	/* patch[0].PET += (patch[0].exfiltration_sat_zone + patch[0].exfiltration_unsat_zone); */

	/*--------------------------------------------------------------*/
	/* in order to restrict denitri/nitrific on non-veg patches type */
	/* 	tag vegtype							*/
	/*--------------------------------------------------------------*/
    patch[0].rootzone.depth = 0.0;

	if (command_line[0].firespread_flag == 1)
	{
		// before adding stratum layer transpirations
		patch[0].fire.understory_et = patch[0].fire_defaults[0][0].ndays_average * patch[0].fire.understory_et;
		patch[0].fire.understory_pet = patch[0].fire_defaults[0][0].ndays_average * patch[0].fire.understory_pet;
	}

	vegtype = 0;
  patch[0].target_status = 1;

	for ( layer=0 ; layer<patch[0].num_layers; layer++ ){
		for ( stratum=0 ; stratum < patch[0].layers[layer].count; stratum++ ){
			strata =
				patch[0].canopy_strata[(patch[0].layers[layer].strata[stratum])];

	    if(command_line[0].vegspinup_flag > 0){
        if (strata->target.met == 0)
          patch[0].target_status = 0;
        }
			  if ( (strata[0].defaults[0][0].epc.veg_type != NON_VEG) ){

			   	/* FATES mode 3: legacy plant C is an inert shadow (FATES grows the plants) */
			   	if ((transpiration_reduction_percent < 1.0) && (command_line[0].demog_flag != 3)) {



			  /* note that if availc is less than zero respiration was transfered to mr_deficit (and any photosynthesis cdf.psn_to_cpool */
                         /* check for that and if that is the case, reduces cdf.psn_to_cpool contribution to cs.mr_deficit (its a deficit so a negative */
                        /* contribution */
                                  if (strata->cs.availc > -ZERO) {
                                        strata->cs.availc = (strata->cs.availc + strata->cdf.total_mr)  * transpiration_reduction_percent - strata->cdf.total_mr;
                                        strata->cs.availc = max(0, strata->cs.availc);
                                                }
                                  else {if (strata->cs.mr_deficit > ZERO)
                                                strata->cs.mr_deficit -= strata->cdf.psn_to_cpool*(1-transpiration_reduction_percent); }


				  strata->cdf.psn_to_cpool = strata->cdf.psn_to_cpool  * transpiration_reduction_percent;
				  strata->gs_sunlit *= transpiration_reduction_percent;
				  strata->gs_shade *= transpiration_reduction_percent;
				  strata->mult_conductance.LWP *= transpiration_reduction_percent;
				  strata->ndf.potential_N_uptake *= transpiration_reduction_percent;
				}

				vegtype=1;
				if (command_line[0].demog_flag != 3)	/* FATES mode 3: FATES grows the plants */
				canopy_stratum_growth(
					world,
					basin,
					hillslope,
					zone,
					patch,
					strata,
					command_line,
					event,
					current_date );
			}
			else {
				if ( strata->phen.annual_allocation == 1){
					strata->cdf.leafc_store_to_leafc_transfer =
						strata->cs.leafc_store;
					strata->cs.leafc_transfer +=
						strata->cdf.leafc_store_to_leafc_transfer;
					strata->cs.leafc_store -=
						strata->cdf.leafc_store_to_leafc_transfer;
					strata->ndf.leafn_store_to_leafn_transfer =
						strata->ns.leafn_store;
					strata->ns.leafn_transfer +=
						strata->ndf.leafn_store_to_leafn_transfer;
					strata->ns.leafn_store -=
						strata->ndf.leafn_store_to_leafn_transfer;
				}
			}
			if ( unsat_zone_patch_demand_initial > 0.0 )
				strata->transpiration_unsat_zone = strata->transpiration_unsat_zone
				*(1-unsat_zone_patch_demand/unsat_zone_patch_demand_initial);
			if ( sat_zone_patch_demand_initial > 0.0 )
				strata->transpiration_sat_zone = strata->transpiration_sat_zone
				*(1 - sat_zone_patch_demand / sat_zone_patch_demand_initial );
			patch[0].transpiration_unsat_zone += strata->cover_fraction
				* strata->transpiration_unsat_zone;
			patch[0].transpiration_sat_zone += strata->cover_fraction
				* strata->transpiration_sat_zone;
			patch[0].PET += strata->cover_fraction * strata->PET;
			patch[0].totalc += strata->cover_fraction * strata->cs.totalc;
			patch[0].totaln += strata->cover_fraction * strata->ns.totaln;
			patch[0].net_plant_psn += strata->cover_fraction *	strata->cs.net_psn;
			strata->acc_year.gpsn += strata->cs.net_psn;
			patch[0].lai += strata->cover_fraction * strata->epv.proj_lai;
			patch[0].rootzone.depth = max(patch[0].rootzone.depth,strata->rootzone.depth);
			patch[0].canopy_rain_stored += strata->cover_fraction *	strata->rain_stored;
			patch[0].canopy_snow_stored += strata->cover_fraction *	strata->snow_stored;

			if (command_line[0].firespread_flag == 1)
			{
				// add transpirations if is understory layer
				if (strata[0].epv.height <= patch[0].soil_defaults[0][0].understory_height_thresh ) 
				{
					patch[0].fire.understory_et += strata->cover_fraction * (strata[0].transpiration_sat_zone + strata[0].transpiration_unsat_zone) ;
					patch[0].fire.understory_pet += strata->cover_fraction * (strata[0].PET);
				}
			}

		} // end stratum layer iteration
	}

	if (command_line[0].firespread_flag == 1)
	{
		// after adding in strata transpirations
		patch[0].fire.understory_et = patch[0].fire.understory_et/(patch[0].fire_defaults[0][0].ndays_average + 1);
		patch[0].fire.understory_pet = patch[0].fire.understory_pet/(patch[0].fire_defaults[0][0].ndays_average + 1);
	}


	/*--------------------------------------------------------------*/
	/* move water associated with root growth 			*/
	/* if roots go into sat zone the transfer happens automatically */
	/* when water sources for transpiration are computed 		*/
	/*--------------------------------------------------------------*/
	/*--------------------------------------------------------------*/
	/* if roots grow move water from unsat to rz storage		*/
	/*--------------------------------------------------------------*/
	root_growth = patch[0].rootzone.depth - patch[0].rootzone.preday_depth;
	if ((root_growth > ZERO) && (patch[0].sat_deficit_z > patch[0].rootzone.preday_depth) && (patch[0].sat_deficit_z > ZERO)) {
			water_transfer = patch[0].unsat_storage * root_growth / patch[0].sat_deficit_z;
			patch[0].rz_storage += water_transfer;
			patch[0].unsat_storage -= water_transfer;
			}

	/*--------------------------------------------------------------*/
	/* if roots grow (grow is negative ) move water from  rz storage to unsat		*/
	/*--------------------------------------------------------------*/
	if ((root_growth < -ZERO) && (patch[0].sat_deficit_z > patch[0].rootzone.preday_depth) && (patch[0].sat_deficit_z > ZERO)) {
			water_transfer = patch[0].rz_storage * root_growth / patch[0].sat_deficit_z;
			patch[0].rz_storage += water_transfer;
			patch[0].unsat_storage -= water_transfer;
			}

	/* printf("\n ID %d, growth from %lf to %lf  water_transfer %lf, rz %lf", patch[0].ID, patch[0].rootzone.preday_depth, patch[0].rootzone.depth,
		water_transfer, patch[0].rz_storage); */

	/*-------------------------------------------------------------------------*/
	/*	Compute current actual depth to water table				*/
	/*------------------------------------------------------------------------*/
	patch[0].sat_deficit_z = compute_z_final(
		command_line[0].verbose_flag,
		patch[0].soil_defaults[0][0].porosity_0,
		patch[0].soil_defaults[0][0].porosity_decay,
		patch[0].soil_defaults[0][0].soil_depth,
		0.0,
		-1.0 * patch[0].sat_deficit);

	/*--------------------------------------------------------------*/
	/*      Recompute patch soil moisture storage                   */
	/*--------------------------------------------------------------*/
	if (patch[0].sat_deficit < ZERO) {
		patch[0].S = 1.0;
		patch[0].rootzone.S = 1.0;
		rz_drainage = 0.0;
		unsat_drainage = 0.0;
	}
	else if (patch[0].sat_deficit_z > patch[0].rootzone.depth)  {		/* Constant vertical profile of soil porosity */
		/*-------------------------------------------------------*/
		/*	soil drainage and storage update	     	 */
		/*-------------------------------------------------------*/

		patch[0].rootzone.S = min(patch[0].rz_storage / patch[0].rootzone.potential_sat, 1.0);
		rz_drainage = compute_unsat_zone_drainage(
			command_line[0].verbose_flag,
			patch[0].soil_defaults[0][0].theta_psi_curve,
			patch[0].soil_defaults[0][0].pore_size_index,
			patch[0].rootzone.S,
			patch[0].soil_defaults[0][0].mz_v,
			patch[0].rootzone.depth,
			patch[0].soil_defaults[0][0].Ksat_0_v / 2,
			patch[0].rz_storage - patch[0].rootzone.field_capacity);


		patch[0].rz_storage -=  rz_drainage;
		patch[0].unsat_storage +=  rz_drainage;

		patch[0].S = patch[0].unsat_storage / (patch[0].sat_deficit - patch[0].rootzone.potential_sat);
		patch[0].rootzone.S = min(patch[0].rz_storage / patch[0].rootzone.potential_sat, 1.0);
		unsat_drainage = compute_unsat_zone_drainage(
			command_line[0].verbose_flag,
			patch[0].soil_defaults[0][0].theta_psi_curve,
			patch[0].soil_defaults[0][0].pore_size_index,
			patch[0].S,
			patch[0].soil_defaults[0][0].mz_v,
			patch[0].sat_deficit_z,
			patch[0].soil_defaults[0][0].Ksat_0_v / 2,
			patch[0].unsat_storage - patch[0].field_capacity);

		patch[0].unsat_storage -=  unsat_drainage;
		patch[0].sat_deficit -=  unsat_drainage;
	}
	else  {
		patch[0].rz_storage += patch[0].unsat_storage;	/* transfer left water in unsat storage to rootzone layer */
		patch[0].unsat_storage = 0.0;

		patch[0].S = min(patch[0].rz_storage / patch[0].sat_deficit, 1.0);
		rz_drainage = compute_unsat_zone_drainage(
			command_line[0].verbose_flag,
			patch[0].soil_defaults[0][0].theta_psi_curve,
			patch[0].soil_defaults[0][0].pore_size_index,
			patch[0].S,
			patch[0].soil_defaults[0][0].mz_v,
			patch[0].sat_deficit_z,
			patch[0].soil_defaults[0][0].Ksat_0_v / 2,
			patch[0].rz_storage - patch[0].rootzone.field_capacity);

		unsat_drainage = 0.0;

		patch[0].rz_storage -=  rz_drainage;
		patch[0].sat_deficit -=  rz_drainage;
	}
	patch[0].unsat_drainage += unsat_drainage;
	patch[0].rz_drainage += rz_drainage;
	patch[0].hourly_unsat_drainage += unsat_drainage;
	patch[0].hourly_rz_drainage += rz_drainage;

	/*--------------------------------------------------------------*/
	/*	percolation from the bottom of the saturated zone to the	*/
	/*	hillslope groundwater store (soil_percolation_rate > 0):	*/
	/*	q = rate (h / soil_depth)^exp Ksat_vertical, h = saturated	*/
	/*	thickness, at most half the saturated-zone water. It takes	*/
	/*	the NO3 of the saturated zone (soil nitrate on its		*/
	/*	exponential N_decay profile, share q / saturated water)	*/
	/*	and soil DOM at the soil-water concentration (DOC capped	*/
	/*	by gw_DOC_recharge_max, or reduced by subsoil sorption	*/
	/*	with gw_DOC_sorb_frac; DON in proportion), as N_to_gw,	*/
	/*	DON_to_gw and DOC_to_gw. Daily time step only.		*/
	/*--------------------------------------------------------------*/
	if ((command_line[0].gw_flag > 0) && (zone[0].hourly_rain_flag != 1)
			&& (patch[0].soil_defaults[0][0].soil_percolation_rate > 0.0)
			&& (patch[0].soil_defaults[0][0].soil_depth > ZERO)) {
		struct soil_default *sd = patch[0].soil_defaults[0];
		double zwt = compute_z_final(command_line[0].verbose_flag, sd->porosity_0, sd->porosity_decay,
			sd->soil_depth, 0.0, -1.0 * patch[0].sat_deficit);
		double h = sd->soil_depth - zwt;
		double sat_water = sd->soil_water_cap - patch[0].sat_deficit;
		if ((h > ZERO) && (sat_water > ZERO)) {
			double q = sd->soil_percolation_rate * pow(min(1.0, h / sd->soil_depth), sd->soil_percolation_exp) * patch[0].Ksat_vertical;
			q = min(q, 0.5 * sat_water);
			if (q > ZERO) {
				double f = q / sat_water;
				double soil_water = sd->soil_water_cap - patch[0].sat_deficit + patch[0].rz_storage + patch[0].unsat_storage;
				/* nitrate in the saturated zone (profile exp(-N_decay z) over the soil depth) */
				if (patch[0].soil_ns.nitrate > ZERO) {
					double d = sd->N_decay_rate, zb = sd->soil_depth, frac_sat;
					if (d > ZERO) frac_sat = (exp(-d * zwt) - exp(-d * zb)) / (1.0 - exp(-d * zb));
					else frac_sat = h / zb;
					frac_sat = max(0.0, min(1.0, frac_sat));
					double no3 = f * frac_sat * patch[0].soil_ns.nitrate;
					hillslope[0].gw.NO3 += no3 * patch[0].area / hillslope[0].area;
					patch[0].ndf.N_to_gw += no3;
					patch[0].soil_ns.nitrate -= no3;
				}
				/* soil DOM at the soil-water concentration, DOC capped */
				if (soil_water > ZERO) {
					double fd = min(1.0, q / soil_water);
					double doc = (patch[0].soil_cs.DOC > ZERO) ? fd * patch[0].soil_cs.DOC : 0.0;
					double don = (patch[0].soil_ns.DON > ZERO) ? fd * patch[0].soil_ns.DON : 0.0;
					if ((sd->gw_DOC_sorb_frac >= 0.0) && (doc > ZERO)) {
						/* subsoil sorption, initial-mass isotherm (mg C/L = g/m3; q in m) */
						double c = doc / q * 1000.0;
						if (c > sd->gw_DOC_null_conc) {
							double doc_new = (c - sd->gw_DOC_sorb_frac * (c - sd->gw_DOC_null_conc)) * q / 1000.0;
							don *= doc_new / doc; doc = doc_new;
						}
					}
					else if ((sd->gw_DOC_recharge_max > 0.0) && (doc > ZERO)) {
						double doc_max = sd->gw_DOC_recharge_max * q / 1000.0;
						if (doc > doc_max) { don *= doc_max / doc; doc = doc_max; }
					}
					if (doc > 0.0) {
						hillslope[0].gw.DOC += doc * patch[0].area / hillslope[0].area;
						patch[0].cdf.DOC_to_gw += doc;
						patch[0].soil_cs.DOC -= doc;
					}
					if (don > 0.0) {
						hillslope[0].gw.DON += don * patch[0].area / hillslope[0].area;
						patch[0].ndf.DON_to_gw += don;
						patch[0].soil_ns.DON -= don;
					}
				}
				patch[0].sat_deficit += q;
				hillslope[0].gw.storage += q * patch[0].area / hillslope[0].area;
				patch[0].gw_drainage += q;
			}
		}
	}
	/* ---------------------------------------------- */
	/*     Final rootzone saturation calculation      */
	/* ---------------------------------------------- */
	if (patch[0].sat_deficit > patch[0].rootzone.potential_sat)
		patch[0].rootzone.S = min(patch[0].rz_storage / patch[0].rootzone.potential_sat, 1.0);
	else
		patch[0].rootzone.S = min((patch[0].rz_storage + patch[0].rootzone.potential_sat - patch[0].sat_deficit)
			/ patch[0].rootzone.potential_sat, 1.0);
	/*-----------------------------------------------------*/
	/*  re-Compute potential saturation for rootzone layer   */
	/*-----------------------------------------------------*/
	if (patch[0].rootzone.depth > ZERO)
		patch[0].rootzone.potential_sat = compute_delta_water(
		command_line[0].verbose_flag,
		patch[0].soil_defaults[0][0].porosity_0,
		patch[0].soil_defaults[0][0].porosity_decay,
		patch[0].soil_defaults[0][0].soil_depth,
		patch[0].rootzone.depth, 0.0);

	patch[0].delta_snowpack = patch[0].snowpack.water_depth
		+ patch[0].snowpack.water_equivalent_depth - patch[0].preday_snowpack;
	patch[0].delta_rain_stored = patch[0].rain_stored
		- patch[0].preday_rain_stored;
	patch[0].delta_snow_stored = patch[0].snow_stored
		- patch[0].preday_snow_stored;

	/*------------------------------------------------------------------------*/
	/*	Compute current actual depth to water table				*/
	/*------------------------------------------------------------------------*/
	patch[0].sat_deficit_z = compute_z_final(
		command_line[0].verbose_flag,
		patch[0].soil_defaults[0][0].porosity_0,
		patch[0].soil_defaults[0][0].porosity_decay,
		patch[0].soil_defaults[0][0].soil_depth,
		0.0,
		-1.0 * patch[0].sat_deficit);

	theta = patch[0].rootzone.S;
	patch[0].theta_std = (patch[0].soil_defaults[0][0].theta_mean_std_p2*theta*theta +
				patch[0].soil_defaults[0][0].theta_mean_std_p1*theta);
	/*-------------------------------------------------------------------------*/
	/*	finalized soil and litter decomposition					*/
	/* 	and any septic losses							*/
	/*------------------------------------------------------------------------*/


	// put the update decomp of under ground litter before update_decomp

	//debug
	/*if(patch[0].soil_ns.nitrate!=patch[0].soil_ns.nitrate ||
	  patch[0].soil_ns.nitrate<ZERO || patch[0].soil_ns.sminn!=patch[0].soil_ns.sminn ||
	  patch[0].soil_ns.sminn<ZERO || patch[0].soil_ns.DON!=patch[0].soil_ns.DON||patch[0].soil_ns.DON<ZERO ||
	  patch[0].soil_cs.DOC!=patch[0].soil_cs.DOC||patch[0].soil_cs.DOC<ZERO) */
	  /*printf("patch daily F5 N balance issue [%d,%d]{%e,%e,%e,%e}\n",
          patch[0].ID,
          patch[0].drainage_type,
          patch[0].soil_ns.nitrate,patch[0].soil_ns.sminn,patch[0].soil_cs.DOC
          );*/


	if ((command_line[0].grow_flag > 0) && (vegtype == 1)) {


		NB_CP(4);
		if ( update_decomp_root( //to make sure update root decomposition first, because everything will add to soil in update_decomp
			current_date,
			&(patch[0].soil_cs),
			&(patch[0].soil_ns),
			&(patch[0].litter_cs),
			&(patch[0].litter_ns),
			&(patch[0].cdf),
			&(patch[0].ndf),
			patch) != 0){
			fprintf(stderr,"fATAL ERROR: in update_decomp() ... Exiting\n");
			exit(EXIT_FAILURE);
		}


		NB_CP(9);
#ifdef N_BUDGET
		nb_root_unmet_acc += nb_root_unmet_patch * patch[0].area;
		nb_root_unmet_patch = 0.0;
#endif
		if ( update_decomp(
			current_date,
			&(patch[0].soil_cs),
			&(patch[0].soil_ns),
			&(patch[0].litter_cs),
			&(patch[0].litter_ns),
			&(patch[0].cdf),
			&(patch[0].ndf),
			patch,
			command_line[0].verbose_flag) != 0){
			fprintf(stderr,"fATAL ERROR: in update_decomp() ... Exiting\n");
			exit(EXIT_FAILURE);
		}

		//debug
	/*	if(patch[0].soil_ns.nitrate!=patch[0].soil_ns.nitrate ||
     patch[0].soil_ns.nitrate<ZERO || patch[0].soil_ns.sminn!=patch[0].soil_ns.sminn ||
     patch[0].soil_ns.sminn<ZERO || patch[0].soil_ns.DON!=patch[0].soil_ns.DON||patch[0].soil_ns.DON<ZERO ||
     patch[0].soil_cs.DOC!=patch[0].soil_cs.DOC||patch[0].soil_cs.DOC<ZERO )
		  printf("patch daily F6 update_decomp N balance issue [%d,%d]{%e,%e,%e,%e}\n",
           patch[0].ID,
           patch[0].drainage_type,
           patch[0].soil_ns.nitrate,patch[0].soil_ns.sminn,patch[0].soil_cs.DOC,
           patch[0].soil_ns.DON); */


		NB_CP(5);
		if (patch[0].soil_defaults[0][0].DON_production_rate > ZERO) {
			if ( update_dissolved_organic_losses(
				current_date,
				patch[0].soil_defaults[0][0].DON_production_rate,
				&(patch[0].soil_cs),
				&(patch[0].soil_ns),
				&(patch[0].litter_cs),
				&(patch[0].litter_ns),
				&(patch[0].cdf),
				&(patch[0].ndf)) != 0){
				fprintf(stderr,"fATAL ERROR: in update_decomp() ... Exiting\n");
				exit(EXIT_FAILURE);
			}
		patch[0].surface_DOC += (patch[0].cdf.do_litr1c_loss +
				patch[0].cdf.do_litr2c_loss + patch[0].cdf.do_litr3c_loss + patch[0].cdf.do_litr4c_loss);

		patch[0].surface_DON += (patch[0].ndf.do_litr1n_loss + patch[0].ndf.do_litr2n_loss + patch[0].ndf.do_litr3n_loss +
				 patch[0].ndf.do_litr4n_loss);

		}
		//debug
 /*		if(patch[0].soil_ns.nitrate!=patch[0].soil_ns.nitrate ||
     patch[0].soil_ns.nitrate<0 ||
     patch[0].soil_ns.sminn!=patch[0].soil_ns.sminn ||
     patch[0].soil_ns.sminn<0 ||
     patch[0].soil_ns.DON!=patch[0].soil_ns.DON ||
     patch[0].soil_ns.DON<0 ||
     patch[0].soil_cs.DOC!=patch[0].soil_cs.DOC ||
     patch[0].soil_cs.DOC<0)
     printf("patch daily F7 DOM decomp [%d,%d]{%e,%e,%e,%e}\n",
                      patch[0].ID, patch[0].drainage_type,
                      patch[0].soil_ns.nitrate,
                      patch[0].soil_ns.sminn,
                      patch[0].soil_cs.DOC,
                      patch[0].soil_ns.DON
                     ); */

		NB_CP(6);
		if ( update_nitrif(
			&(patch[0].soil_cs),
			&(patch[0].soil_ns),
			&(patch[0].cdf),
			&(patch[0].ndf),
			patch[0].soil_defaults[0][0].soil_type,
			patch[0].PH,
			patch[0].rootzone.S,
			patch[0].Tsoil,
			patch[0].soil_defaults[0][0].porosity_0,
			0.25,
			patch[0].soil_defaults[0][0].nitrif_proportion,
			patch[0].soil_defaults[0][0].nitrif_NH4_coef, patch[0].theta_std) != 0){
			fprintf(stderr,"fATAL ERROR: in update_nitrific() ... Exiting\n");
			exit(EXIT_FAILURE);
		}

		//debug
 /*		if(patch[0].soil_ns.nitrate!=patch[0].soil_ns.nitrate ||
     patch[0].soil_ns.nitrate<0 ||
     patch[0].soil_ns.sminn!=patch[0].soil_ns.sminn ||
     patch[0].soil_ns.sminn<0 ||
     patch[0].soil_ns.DON!=patch[0].soil_ns.DON ||
     patch[0].soil_ns.DON<0 ||
     patch[0].soil_cs.DOC!=patch[0].soil_cs.DOC ||
     patch[0].soil_cs.DOC<0)
     printf("patch daily F8 update nitrate [%d,%d]{%e,%e,%e,%e}\n",
                      patch[0].ID, patch[0].drainage_type,
                      patch[0].soil_ns.nitrate,
                      patch[0].soil_ns.sminn,
                      patch[0].soil_cs.DOC,
                      patch[0].soil_ns.DON); */


		NB_CP(7);
		if ( update_denitrif(
			&(patch[0].soil_cs),
			&(patch[0].soil_ns),
			&(patch[0].cdf),
			&(patch[0].ndf),
			patch[0].soil_defaults[0][0].soil_type,
			patch[0].rootzone.S, patch[0].theta_std,
			/* -demog_denit_hot (FATES mode 3, 2026-11-13): saturation hot spots (Wexler et al. 2014 PNAS; Morse et al.
			   2015): denitrif_proportion x a factor ramped 1 -> mult as the root-zone saturation rises S0 -> S1 */
			patch[0].soil_defaults[0][0].denitrif_proportion * ((rhessys_dh_mult == 1.0) ? 1.0 :
				1.0 + (rhessys_dh_mult - 1.0) * min(1.0, max(0.0, (patch[0].rootzone.S - rhessys_dh_s0)
				/ (rhessys_dh_s1 - rhessys_dh_s0))))) != 0){
			fprintf(stderr,"fATAL ERROR: in update_denitrif() ... Exiting\n");
			exit(EXIT_FAILURE);
		}

		// check the update debug
	/*	if(patch[0].soil_ns.nitrate!=patch[0].soil_ns.nitrate ||
     patch[0].soil_ns.nitrate<0 ||
     patch[0].soil_ns.sminn!=patch[0].soil_ns.sminn ||
     patch[0].soil_ns.sminn<0 ||
     patch[0].soil_ns.DON!=patch[0].soil_ns.DON ||
     patch[0].soil_ns.DON<0 ||
     patch[0].soil_cs.DOC!=patch[0].soil_cs.DOC ||
     patch[0].soil_cs.DOC<0 )
		  printf("patch daily F9 after denitrif [%d]{%e,%e,%e,%e}\n",
           patch[0].ID,
           patch[0].soil_ns.nitrate,
           patch[0].soil_ns.sminn,
           patch[0].soil_cs.DOC,
           patch[0].soil_ns.DON
		  ); */


		NB_CP(8);
#ifdef N_BUDGET
		nb_ext_denit += patch[0].ndf.denitrif * patch[0].area;
		nb_uptake += patch[0].ndf.sminn_to_npool * patch[0].area;
#endif
	} //line 2150 grow


	/* track variables for snow assimilation  */
	if (patch[0].snowpack.water_equivalent_depth > ZERO) {
		basin[0].snowpack.energy_deficit += patch[0].snowpack.energy_deficit * patch[0].area;
		basin[0].snowpack.surface_age += patch[0].snowpack.surface_age * patch[0].area;
		basin[0].snowpack.T += patch[0].snowpack.T * patch[0].area;
		basin[0].area_withsnow += patch[0].area;
		}

	/* track variables for fire spread */
	if (command_line[0].firespread_flag == 1) {
		patch[0].fire.et = (patch[0].fire_defaults[0][0].ndays_average*patch[0].fire.et  +
		(patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone
		+ patch[0].evaporation + patch[0].evaporation_surf
		+ patch[0].exfiltration_unsat_zone + patch[0].exfiltration_sat_zone))/
		(patch[0].fire_defaults[0][0].ndays_average + 1);

		patch[0].fire.pet = (patch[0].fire_defaults[0][0].ndays_average*patch[0].fire.pet
				+ patch[0].PET) /
		(patch[0].fire_defaults[0][0].ndays_average + 1);

		}



	patch[0].soil_cs.totalc = ((patch[0].soil_cs.soil1c)
		+ (patch[0].soil_cs.soil2c) +	(patch[0].soil_cs.soil3c)
		+ (patch[0].soil_cs.soil4c));
	patch[0].litter_cs.totalc = ((patch[0].litter_cs.litr1c)
		+ (patch[0].litter_cs.litr2c) +	(patch[0].litter_cs.litr3c)
		+ (patch[0].litter_cs.litr4c));
	// consider the below ground litter pool
	patch[0].totalc += ((patch[0].soil_cs.totalc) + (patch[0].litter_cs.litr1c)
		+ (patch[0].litter_cs.litr2c) + (patch[0].litter_cs.litr3c)
		+ (patch[0].litter_cs.litr4c) + (patch[0].litter_cs.litr1c_bg)
		+ (patch[0].litter_cs.litr2c_bg) + (patch[0].litter_cs.litr3c_bg)
		+ (patch[0].litter_cs.litr4c_bg));

	patch[0].soil_ns.totaln = ((patch[0].soil_ns.soil1n)
		+ (patch[0].soil_ns.soil2n) + (patch[0].soil_ns.soil3n)
		+ (patch[0].soil_ns.soil4n) + (patch[0].soil_ns.nitrate)
		+ (patch[0].soil_ns.sminn));
	patch[0].litter_ns.totaln = ((patch[0].litter_ns.litr1n)
		+ (patch[0].litter_ns.litr2n) +	(patch[0].litter_ns.litr3n)
		+ (patch[0].litter_ns.litr4n));

    //consider the below ground litter pool
 	patch[0].totaln += (patch[0].soil_ns.totaln + (patch[0].litter_ns.litr1n)
		+ (patch[0].litter_ns.litr2n) + (patch[0].litter_ns.litr3n)
		+ (patch[0].litter_ns.litr4n) + (patch[0].litter_ns.litr1n_bg)
		+ (patch[0].litter_ns.litr2n_bg) + (patch[0].litter_ns.litr3n_bg)
		+ (patch[0].litter_ns.litr4n_bg));

	patch[0].nitrogen_balance = patch[0].preday_totaln - patch[0].totaln - patch[0].ndf.N_to_gw
		+ zone[0].ndep_NO3 + zone[0].ndep_NH4 - patch[0].ndf.denitrif + fertilizer_NO3 + fertilizer_NH4;

	/*resp =  (patch[0].cdf.litr1c_hr + patch[0].cdf.litr2c_hr
		+ patch[0].cdf.litr4c_hr + patch[0].cdf.soil1c_hr
		+ patch[0].cdf.soil2c_hr + patch[0].cdf.soil3c_hr
		+ patch[0].cdf.soil4c_hr);*/
    // consider the below ground litter
 	resp =  (patch[0].cdf.litr1c_hr + patch[0].cdf.litr2c_hr
		+ patch[0].cdf.litr4c_hr + patch[0].cdf.soil1c_hr
		+ patch[0].cdf.soil2c_hr + patch[0].cdf.soil3c_hr
		+ patch[0].cdf.soil4c_hr + patch[0].cdf.litr1c_hr_bg + patch[0].cdf.litr2c_hr_bg
		+ patch[0].cdf.litr4c_hr_bg );

	/*patch[0].carbon_balance = patch[0].preday_totalc + patch[0].net_plant_psn
		- patch[0].totalc - (patch[0].cdf.litr1c_hr + patch[0].cdf.litr2c_hr
		+ patch[0].cdf.litr4c_hr + patch[0].cdf.soil1c_hr
		+ patch[0].cdf.soil2c_hr + patch[0].cdf.soil3c_hr
		+ patch[0].cdf.soil4c_hr); */
		patch[0].carbon_balance = patch[0].preday_totalc + patch[0].net_plant_psn
		- patch[0].totalc - resp;

		//TO DO
		/*if ((patch[0].carbon_balance > 0.00000001)||
		(patch[0].carbon_balance < -0.00000001)){
		printf("\n Carbon Balance is not zero, which is %12.8f on %ld %ld %ld for patch %d preday totalc %lf, psn %lf, totalc %lf, res %lf",
			patch[0].carbon_balance,
			current_date.day,
			current_date.month,
			current_date.year,
			patch[0].ID, patch[0].preday_totalc, patch[0].net_plant_psn, patch[0].totalc, resp);} */

	if (command_line[0].snow_scale_flag == 1)

	  patch[0].water_balance = zone[0].rain + zone[0].snow*patch[0].snow_redist_scale
		+ patch[0].preday_detention_store
		+ irrigation
		+ patch[0].landuse_defaults[0][0].septic_water_load
		+ zone[0].rain_hourly_total - ( patch[0].gw_drainage
		+ patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone
		+ patch[0].evaporation + patch[0].evaporation_surf
		+ patch[0].exfiltration_unsat_zone + patch[0].exfiltration_sat_zone)
		- (patch[0].rz_storage - patch[0].preday_rz_storage)
		- (patch[0].unsat_storage - patch[0].preday_unsat_storage)
		- (patch[0].preday_sat_deficit - patch[0].sat_deficit)
		- patch[0].delta_snowpack - patch[0].delta_rain_stored
		- patch[0].delta_snow_stored - patch[0].detention_store;

	else
	  patch[0].water_balance = zone[0].rain + zone[0].snow
		+ patch[0].preday_detention_store
		+ irrigation
		+ patch[0].landuse_defaults[0][0].septic_water_load
		+ zone[0].rain_hourly_total - ( patch[0].gw_drainage
		+ patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone
		+ patch[0].evaporation + patch[0].evaporation_surf
		+ patch[0].exfiltration_unsat_zone + patch[0].exfiltration_sat_zone)
		- (patch[0].rz_storage - patch[0].preday_rz_storage)
		- (patch[0].unsat_storage - patch[0].preday_unsat_storage)
		- (patch[0].preday_sat_deficit - patch[0].sat_deficit)
		- patch[0].delta_snowpack - patch[0].delta_rain_stored
		- patch[0].delta_snow_stored - patch[0].detention_store;

	/* FATES backend (-demog): legacy vs FATES comparison, diagnostics */
	if (command_line[0].demog_flag)
		veg_host_daily_end(zone, patch, command_line, current_date);

	/*
	if ((patch[0].water_balance > 0.00000001)||
		(patch[0].water_balance < -0.00000001)){
		printf("\n Water Balance is %12.8f on %ld %ld %ld for patch %d of type %d",
			patch[0].water_balance,
			current_date.day,
			current_date.month,
			current_date.year,
			patch[0].ID,
			patch[0].drainage_type);
		printf("\nRain %lf %lf, dt %lf, rh %lf, T %lf %lf, E %lf ES %lf, Ex %lf %lf, RZ %lf %lf, US %lf %lf, SD %lf %lf, S %lf, RS %lf (%lf %lf), SS %lf, DT %lf",
		 zone[0].rain , zone[0].snow , patch[0].preday_detention_store ,
		 zone[0].rain_hourly_total ,
		 patch[0].transpiration_sat_zone , patch[0].transpiration_unsat_zone
		, patch[0].evaporation , patch[0].evaporation_surf
		, patch[0].exfiltration_unsat_zone , patch[0].exfiltration_sat_zone
		, patch[0].rz_storage , patch[0].preday_rz_storage
		, patch[0].unsat_storage , patch[0].preday_unsat_storage
		, patch[0].preday_sat_deficit , patch[0].sat_deficit
		, patch[0].delta_snowpack , patch[0].delta_rain_stored
		, patch[0].preday_rain_stored, patch[0].rain_stored
		, patch[0].delta_snow_stored , patch[0].detention_store);

	}

	*/

	/* Calculate LE for surface evap */
	/* soil&litter&detstore evap x latent heat vaporization x water density */
	patch[0].LE_soil = (patch[0].evaporation_surf + patch[0].exfiltration_sat_zone
						+ patch[0].exfiltration_unsat_zone)
						* (2.5023e6 - 2430.54 * zone[0].metv.tday) / 1000 * 1000;


	/*---------------------------------------------------------------------*/
	/*	get rid of any negative soil or litter stores			*/
	/*---------------------------------------------------------------------*/

	NB_CP(14);
#ifdef N_BUDGET
	if (command_line[0].grow_flag > 0) nb_clamp_acc(patch);
#endif
	if (command_line[0].grow_flag > 0)
		ch = check_zero_stores(
			&(patch[0].soil_cs),
			&(patch[0].soil_ns),
			&(patch[0].litter_cs),
			&(patch[0].litter_ns));
	NB_CP(15);

	if ( command_line[0].verbose_flag > 1 ) {
		printf("\n%ld %ld %ld  -335.2 ",
			current_date.year, current_date.month, current_date.day);
		printf("\n   %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f ",
			infiltration,
			patch[0].snowpack.water_equivalent_depth,
			patch[0].infiltration_excess,
			patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone,
			patch[0].unsat_drainage,
			patch[0].unsat_storage,
			patch[0].cap_rise,
			patch[0].sat_deficit);
		printf("\n%ld %ld %ld  -335.3 ",
			current_date.year, current_date.month, current_date.day);
		printf("\n   %8.5f, %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f",
			zone[0].rain + zone[0].snow,
			patch[0].infiltration_excess,
			patch[0].transpiration_sat_zone + patch[0].transpiration_unsat_zone,
			patch[0].evaporation + patch[0].exfiltration_sat_zone
			+ patch[0].exfiltration_unsat_zone,
			(patch[0].unsat_storage - patch[0].preday_unsat_storage),
			(patch[0].preday_sat_deficit - patch[0].sat_deficit),
			patch[0].delta_snowpack,
			patch[0].delta_rain_stored + patch[0].delta_snow_stored);
	}
if ( command_line[0].verbose_flag == -5 ){
	printf("\n***END PATCH DAILY: exfil_unsat=%lf",patch[0].exfiltration_unsat_zone);
}

	/*--------------------------------------------------------------*/
	/* Compute daily sediment detachment and transport capacity.    */
	/*--------------------------------------------------------------*/
	NB_CP(16);
	compute_sediment_detachment(patch, zone, command_line);

#ifdef N_BUDGET
	NB_CP(10);
	nb_ext_gw += patch[0].ndf.N_to_gw * patch[0].area;
	nb_ext_gwDON += patch[0].ndf.DON_to_gw * patch[0].area;
	if (patch[0].ID >= 0 && patch[0].ID < NB_MAXID) { nb_prev_end[patch[0].ID] = nb_prev; nb_has_end[patch[0].ID] = 1; }
#endif
	{
		void ncomp_eod(struct patch_object *, struct date);
		void ncomp_patchyr(struct patch_object *, struct zone_object *, struct date);
		ncomp_eod(patch, current_date);
		ncomp_patchyr(patch, zone, current_date);
	}
	return;
} /*end patch_daily_F.c*/

/*--------------------------------------------------------------------------*/
/* ncomp_diag: daily N competition terms (potential immobilization by        */
/* decomposition transfer, mineralization, plant demand and uptake, litter   */
/* pools). Enabled only by the environment variable RHESSYS_NCOMP_DIAG       */
/* (= patch ID to log alone); writes ncomp_diag.csv in the run directory.    */
/* Output only: no model state is touched.                                   */
/*--------------------------------------------------------------------------*/
#define NCD_N 49
void ncomp_diag(struct patch_object *patch, struct date d)
{
	static int init = 0, pid = -1;
	static FILE *f = NULL;
	static long ld = -1;
	static double acc[NCD_N], area = 0.0;
	static int ly = 0, lm = 0, lday = 0;
	double v[NCD_N];
	long day;
	int k;
	struct ndayflux_patch_struct *n;
	if (!init) {
		char *e = getenv("RHESSYS_NCOMP_DIAG");
		init = 1;
		if (e == NULL) return;
		pid = atoi(e);
		f = fopen("ncomp_diag.csv", "w");
		if (f == NULL) return;
		fprintf(f, "year,month,day,scope,potential_immob,imm_l1s1,imm_l2s2,imm_l3l2,imm_l4s3,imm_s1s2,imm_s2s3,"
			"imm_s3s4,imm_l1s1_bg,imm_l2s2_bg,imm_l3l2_bg,imm_l4s3_bg,mineralized,plant_demand,plant_uptake,"
			"fract_immob,litr1c,litr2c,litr3c,litr4c,litr_bg_c,cn_litr34,"
			"in_leaf,in_froot,in_cwd,in_mort_leaf,in_mort_froot,"
			"fates_leaf,fates_seed,fates_agcwd,fates_froot,fates_bgcwd,"
			"out_decomp_sur,out_decomp_bg,pot_decomp_sur,pot_decomp_bg,w_scalar,t_scalar,litr_sur_c,"
			"inN_leaf,inN_froot,inN_cwd,fatesN_leaf,fatesN_seed,fatesN_agcwd,fatesN_froot,fatesN_bgcwd,"
			"litr_sur_n,litr_bg_n\n");
	}
	if (f == NULL) return;
	n = &(patch[0].ndf);
	v[0] = n->potential_immob;
	v[1] = max(n->pmnf_l1s1, 0.0); v[2] = max(n->pmnf_l2s2, 0.0); v[3] = max(n->pmnf_l3l2, 0.0);
	v[4] = max(n->pmnf_l4s3, 0.0); v[5] = max(n->pmnf_s1s2, 0.0); v[6] = max(n->pmnf_s2s3, 0.0);
	v[7] = max(n->pmnf_s3s4, 0.0);
	v[8] = max(n->pmnf_l1s1_bg, 0.0); v[9] = max(n->pmnf_l2s2_bg, 0.0); v[10] = max(n->pmnf_l3l2_bg, 0.0);
	v[11] = max(n->pmnf_l4s3_bg, 0.0);
	v[12] = n->mineralized; v[13] = n->plant_potential_ndemand; v[14] = n->plant_avail_uptake;
	v[15] = patch[0].soil_ns.fract_potential_immob;
	v[16] = patch[0].litter_cs.litr1c; v[17] = patch[0].litter_cs.litr2c;
	v[18] = patch[0].litter_cs.litr3c; v[19] = patch[0].litter_cs.litr4c;
	v[20] = patch[0].litter_cs.litr1c_bg + patch[0].litter_cs.litr2c_bg + patch[0].litter_cs.litr3c_bg
		+ patch[0].litter_cs.litr4c_bg;
	v[21] = (patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n > 0.0) ?
		(v[18] + v[19]) / (patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n) : 0.0;
	{
		struct cdayflux_patch_struct *c = &(patch[0].cdf);
		double src[10];
		v[22] = c->leafc_to_litr1c + c->leafc_to_litr2c + c->leafc_to_litr3c + c->leafc_to_litr4c;
		v[23] = c->frootc_to_litr1c_bg + c->frootc_to_litr2c_bg + c->frootc_to_litr3c_bg + c->frootc_to_litr4c_bg;
		v[24] = c->cwdc_to_litr2c + c->cwdc_to_litr3c + c->cwdc_to_litr4c
			+ c->cwdc_to_litr2c_bg + c->cwdc_to_litr3c_bg + c->cwdc_to_litr4c_bg;
		v[25] = c->m_leafc_to_litr1c + c->m_leafc_to_litr2c + c->m_leafc_to_litr3c + c->m_leafc_to_litr4c;
		v[26] = c->m_frootc_to_litr1c_bg + c->m_frootc_to_litr2c_bg + c->m_frootc_to_litr3c_bg + c->m_frootc_to_litr4c_bg;
		veg_host_litter_src(patch, src);			/* gC/m2/day -> kg */
		for (k = 0; k < 5; k++) v[27 + k] = src[k] / 1000.0;
		v[32] = c->litr1c_to_soil1c + c->litr2c_to_soil2c + c->litr4c_to_soil3c
			+ c->litr1c_hr + c->litr2c_hr + c->litr3c_hr + c->litr4c_hr
			+ c->do_litr1c_loss + c->do_litr2c_loss + c->do_litr3c_loss + c->do_litr4c_loss;
		v[33] = c->litr1c_to_soil1c_bg + c->litr2c_to_soil2c_bg + c->litr4c_to_soil3c_bg
			+ c->litr1c_hr_bg + c->litr2c_hr_bg + c->litr3c_hr_bg + c->litr4c_hr_bg
			+ c->do_litr1c_loss_bg + c->do_litr2c_loss_bg + c->do_litr3c_loss_bg + c->do_litr4c_loss_bg;
		v[34] = c->plitr1c_loss + c->plitr2c_loss + c->plitr3c_loss + c->plitr4c_loss;
		v[35] = c->plitr1c_loss_bg + c->plitr2c_loss_bg + c->plitr3c_loss_bg + c->plitr4c_loss_bg;
		v[36] = c->decomp_w_scalar; v[37] = c->decomp_t_scalar;
		v[38] = v[16] + v[17] + v[18] + v[19];
		{
			struct ndayflux_patch_struct *nn = &(patch[0].ndf);
			v[39] = nn->leafn_to_litr1n + nn->leafn_to_litr2n + nn->leafn_to_litr3n + nn->leafn_to_litr4n
				+ nn->m_leafn_to_litr1n + nn->m_leafn_to_litr2n + nn->m_leafn_to_litr3n + nn->m_leafn_to_litr4n;
			v[40] = nn->frootn_to_litr1n_bg + nn->frootn_to_litr2n_bg + nn->frootn_to_litr3n_bg + nn->frootn_to_litr4n_bg
				+ nn->m_frootn_to_litr1n_bg + nn->m_frootn_to_litr2n_bg + nn->m_frootn_to_litr3n_bg + nn->m_frootn_to_litr4n_bg;
			v[41] = nn->cwdn_to_litr2n + nn->cwdn_to_litr3n + nn->cwdn_to_litr4n
				+ nn->cwdn_to_litr2n_bg + nn->cwdn_to_litr3n_bg + nn->cwdn_to_litr4n_bg;
		}
		for (k = 0; k < 5; k++) v[42 + k] = src[5 + k] / 1000.0;
		v[47] = patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n;
		v[48] = patch[0].litter_ns.litr1n_bg + patch[0].litter_ns.litr2n_bg + patch[0].litter_ns.litr3n_bg + patch[0].litter_ns.litr4n_bg;
	}
	day = d.year * 10000 + d.month * 100 + d.day;
	if ((ld >= 0) && (day != ld) && (area > 0.0)) {		/* flush yesterday's basin mean */
		fprintf(f, "%d,%d,%d,basin_mean", ly, lm, lday);
		for (k = 0; k < NCD_N; k++) fprintf(f, ",%.6e", acc[k] / area);
		fprintf(f, "\n");
		for (k = 0; k < NCD_N; k++) acc[k] = 0.0;
		area = 0.0;
	}
	ld = day; ly = (int) d.year; lm = (int) d.month; lday = (int) d.day;
	if (patch[0].ID == pid) {
		fprintf(f, "%d,%d,%d,patch%d", ly, lm, lday, pid);
		for (k = 0; k < NCD_N; k++) fprintf(f, ",%.6e", v[k]);
		fprintf(f, "\n");
	}
	if (patch[0].canopy_strata != NULL && patch[0].num_canopy_strata > 0 &&
	    patch[0].canopy_strata[0][0].defaults[0][0].epc.veg_type != NON_VEG) {
		for (k = 0; k < NCD_N; k++) acc[k] += patch[0].area * v[k];
		area += patch[0].area;
	}
}

/*--------------------------------------------------------------------------*/
/* ncomp_eod: end-of-day N loss terms (RHESSYS_NCOMP_DIAG=<patch ID>):      */
/* denitrification and its drivers (update_denitrif: soil-pool heterotrophic */
/* respiration, nitrate, root-zone saturation), nitrification, leaching,    */
/* litter + soil respiration. Writes ncomp_eod.csv; output only.             */
/*--------------------------------------------------------------------------*/
#define NCE_N 12
void ncomp_eod(struct patch_object *patch, struct date d)
{
	static int init = 0, pid = -1;
	static FILE *f = NULL;
	static long ld = -1;
	static double acc[NCE_N], area = 0.0;
	static int ly = 0, lm = 0, lday = 0;
	double v[NCE_N];
	long day;
	int k;
	struct cdayflux_patch_struct *c = &(patch[0].cdf);
	if (!init) {
		char *e = getenv("RHESSYS_NCOMP_DIAG");
		init = 1;
		if (e == NULL) return;
		pid = atoi(e);
		f = fopen("ncomp_eod.csv", "w");
		if (f == NULL) return;
		fprintf(f, "year,month,day,scope,denitrif,nitrif,nitrate,sminn,rz_S,theta_std,soil_hr,litter_hr,"
			"N_to_gw,mineralized_net,plant_uptake,Tsoil\n");
	}
	if (f == NULL) return;
	v[0] = patch[0].ndf.denitrif; v[1] = patch[0].ndf.sminn_to_nitrate;
	v[2] = patch[0].soil_ns.nitrate; v[3] = patch[0].soil_ns.sminn;
	v[4] = patch[0].rootzone.S; v[5] = patch[0].theta_std;
	v[6] = c->soil1c_hr + c->soil2c_hr + c->soil3c_hr + c->soil4c_hr;
	v[7] = c->litr1c_hr + c->litr2c_hr + c->litr3c_hr + c->litr4c_hr
		+ c->litr1c_hr_bg + c->litr2c_hr_bg + c->litr3c_hr_bg + c->litr4c_hr_bg;
	v[8] = patch[0].ndf.N_to_gw; v[9] = patch[0].ndf.net_mineralized + patch[0].ndf.net_mineralized_bg;
	v[10] = patch[0].ndf.sminn_to_npool; v[11] = patch[0].Tsoil;
	day = d.year * 10000 + d.month * 100 + d.day;
	if ((ld >= 0) && (day != ld) && (area > 0.0)) {
		fprintf(f, "%d,%d,%d,basin_mean", ly, lm, lday);
		for (k = 0; k < NCE_N; k++) fprintf(f, ",%.6e", acc[k] / area);
		fprintf(f, "\n");
		for (k = 0; k < NCE_N; k++) acc[k] = 0.0;
		area = 0.0;
	}
	ld = day; ly = (int) d.year; lm = (int) d.month; lday = (int) d.day;
	if (patch[0].ID == pid) {
		fprintf(f, "%d,%d,%d,patch%d", ly, lm, lday, pid);
		for (k = 0; k < NCE_N; k++) fprintf(f, ",%.6e", v[k]);
		fprintf(f, "\n");
	}
	if (patch[0].canopy_strata != NULL && patch[0].num_canopy_strata > 0 &&
	    patch[0].canopy_strata[0][0].defaults[0][0].epc.veg_type != NON_VEG) {
		for (k = 0; k < NCE_N; k++) acc[k] += patch[0].area * v[k];
		area += patch[0].area;
	}
}

/*--------------------------------------------------------------------------*/
/* ncomp_patchyr: per-patch annual N-competition summary (2026-11-10, user:  */
/* give soil microbes legacy-like N demand during decomposition - find where */
/* FATES and legacy microbial demand differ). Enabled only by the environment */
/* variable RHESSYS_NCOMP_PATCHYR (any value); writes ncomp_patchyr.csv, one  */
/* line per patch and calendar year (written when the patch sees a new year). */
/* Sums are kg/m2/yr, pools kg/m2. Output only: no model state is touched.    */
/* Each patch updates only its own slot; slot creation and file writes are    */
/* serialized (patch_daily_F runs inside basin_daily_F's OpenMP loop).        */
/*--------------------------------------------------------------------------*/
#define NPY_N 22
#define NPY_CAP 65536
struct npy_slot { int id; int year; int days; double a[NPY_N]; };
static double npy_totaln(struct patch_object *patch)
{
	int i;
	double t = 0.0;
	for (i = 0; i < patch[0].num_canopy_strata; i++) {
		struct canopy_strata_object *s = patch[0].canopy_strata[i];
		struct nstate_struct *n = &(s[0].ns);
		t += s[0].cover_fraction * (n->npool + n->leafn + n->dead_leafn + n->live_stemn + n->dead_stemn
			+ n->live_crootn + n->dead_crootn + n->frootn + n->retransn
			+ n->leafn_transfer + n->livestemn_transfer + n->deadstemn_transfer + n->livecrootn_transfer
			+ n->deadcrootn_transfer + n->frootn_transfer + n->leafn_store + n->livestemn_store
			+ n->deadstemn_store + n->livecrootn_store + n->deadcrootn_store + n->frootn_store
			+ n->cwdn + n->cwdn_bg + s[0].NO3_stored);
	}
	t += patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n
		+ patch[0].litter_ns.litr1n_bg + patch[0].litter_ns.litr2n_bg + patch[0].litter_ns.litr3n_bg
		+ patch[0].litter_ns.litr4n_bg + patch[0].litter.NO3_stored;
	t += patch[0].soil_ns.soil1n + patch[0].soil_ns.soil2n + patch[0].soil_ns.soil3n + patch[0].soil_ns.soil4n
		+ patch[0].soil_ns.sminn + patch[0].soil_ns.nitrate + patch[0].soil_ns.DON;
	t += patch[0].surface_NO3 + patch[0].surface_NH4 + patch[0].surface_DON + patch[0].surface_sedN;
	return t;
}
void ncomp_patchyr(struct patch_object *patch, struct zone_object *zone, struct date d)
{
	static int init = 0;
	static FILE *f = NULL;
	static struct npy_slot *tab = NULL;
	struct npy_slot *s = NULL;
	struct ndayflux_patch_struct *n = &(patch[0].ndf);
	struct cdayflux_patch_struct *c = &(patch[0].cdf);
	double v[NPY_N], src[10];
	unsigned int h;
	int k, i;
	if (!init) {
		#pragma omp critical(npy_io)
		{
			if (!init) {
				if (getenv("RHESSYS_NCOMP_PATCHYR") != NULL) {
					/* value "1" -> ncomp_patchyr.csv in the working directory, else the value is the file path */
					const char *pv = getenv("RHESSYS_NCOMP_PATCHYR");
					f = fopen((strcmp(pv, "1") == 0) ? "ncomp_patchyr.csv" : pv, "w");
					tab = (struct npy_slot *) calloc(NPY_CAP, sizeof(struct npy_slot));
					if (f != NULL && tab != NULL) {
						for (i = 0; i < NPY_CAP; i++) tab[i].id = -1;
						fprintf(f, "patchID,year,days,area,soil_depth,mineralized,potential_immob,immob_act,"
							"plant_uptake,nitrif,denitrif,N_to_gw,litC_in_leaf,litC_in_froot,litC_in_cwd,"
							"litC_in_fates,litN_in,nlim_days,nitrate_mean,sminn_mean,"
							"litter_c_end,litter_n_end,soil_c_end,soil_n_end,strata_cwdc_end,"
							"ndep,DON_to_gw,PON_to_stream,nfix,total_n_end,rz_S_mean,sat_def_mean\n");
					} else f = NULL;
				}
				init = 1;
			}
		}
	}
	if (f == NULL) return;
	if (patch[0].canopy_strata == NULL || patch[0].num_canopy_strata <= 0 ||
	    patch[0].canopy_strata[0][0].defaults[0][0].epc.veg_type == NON_VEG) return;
	h = ((unsigned int) patch[0].ID * 2654435761u) % NPY_CAP;
	for (i = 0; i < NPY_CAP; i++) {
		k = (h + i) % NPY_CAP;
		if (tab[k].id == patch[0].ID) { s = &tab[k]; break; }
		if (tab[k].id == -1) {
			#pragma omp critical(npy_io)
			{
				if (tab[k].id == -1) { tab[k].id = patch[0].ID; tab[k].year = (int) d.year; }
			}
			if (tab[k].id == patch[0].ID) { s = &tab[k]; break; }
		}
	}
	if (s == NULL) return;
	if (s->year != (int) d.year && s->days > 0) {
		double sc = 0.0, sn = 0.0, cw = 0.0;
		struct soil_c_object *scs = &(patch[0].soil_cs);
		struct soil_n_object *sns = &(patch[0].soil_ns);
		sc = scs->soil1c + scs->soil2c + scs->soil3c + scs->soil4c;
		sn = sns->soil1n + sns->soil2n + sns->soil3n + sns->soil4n;
		for (i = 0; i < patch[0].num_canopy_strata; i++) cw += patch[0].canopy_strata[i][0].cs.cwdc;
		#pragma omp critical(npy_io)
		{
			fprintf(f, "%d,%d,%d,%.6e,%.4f", s->id, s->year, s->days, patch[0].area,
				patch[0].soil_defaults[0][0].soil_depth);
			for (k = 0; k < 13; k++) fprintf(f, ",%.6e", s->a[k]);
			fprintf(f, ",%.6e,%.6e", s->a[15] / s->days, s->a[16] / s->days);
			fprintf(f, ",%.6e,%.6e,%.6e,%.6e,%.6e",
				patch[0].litter_cs.litr1c + patch[0].litter_cs.litr2c + patch[0].litter_cs.litr3c + patch[0].litter_cs.litr4c
				+ patch[0].litter_cs.litr1c_bg + patch[0].litter_cs.litr2c_bg + patch[0].litter_cs.litr3c_bg + patch[0].litter_cs.litr4c_bg,
				patch[0].litter_ns.litr1n + patch[0].litter_ns.litr2n + patch[0].litter_ns.litr3n + patch[0].litter_ns.litr4n
				+ patch[0].litter_ns.litr1n_bg + patch[0].litter_ns.litr2n_bg + patch[0].litter_ns.litr3n_bg + patch[0].litter_ns.litr4n_bg,
				sc, sn, cw);
			fprintf(f, ",%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", s->a[17], s->a[18], s->a[19], s->a[20],
				npy_totaln(patch), s->a[13] / s->days, s->a[14] / s->days);
		}
		for (k = 0; k < NPY_N; k++) s->a[k] = 0.0;
		s->days = 0;
	}
	s->year = (int) d.year;
	v[0] = n->mineralized; v[1] = n->potential_immob;
	v[2] = n->potential_immob * patch[0].soil_ns.fract_potential_immob;
	v[3] = n->sminn_to_npool; v[4] = n->sminn_to_nitrate; v[5] = n->denitrif; v[6] = n->N_to_gw;
	v[7] = c->leafc_to_litr1c + c->leafc_to_litr2c + c->leafc_to_litr3c + c->leafc_to_litr4c
		+ c->m_leafc_to_litr1c + c->m_leafc_to_litr2c + c->m_leafc_to_litr3c + c->m_leafc_to_litr4c;
	v[8] = c->frootc_to_litr1c_bg + c->frootc_to_litr2c_bg + c->frootc_to_litr3c_bg + c->frootc_to_litr4c_bg
		+ c->m_frootc_to_litr1c_bg + c->m_frootc_to_litr2c_bg + c->m_frootc_to_litr3c_bg + c->m_frootc_to_litr4c_bg;
	v[9] = c->cwdc_to_litr2c + c->cwdc_to_litr3c + c->cwdc_to_litr4c
		+ c->cwdc_to_litr2c_bg + c->cwdc_to_litr3c_bg + c->cwdc_to_litr4c_bg;
	veg_host_litter_src(patch, src);			/* gC or gN /m2/day */
	v[10] = 0.0; for (k = 0; k < 5; k++) v[10] += src[k] / 1000.0;
	v[11] = n->leafn_to_litr1n + n->leafn_to_litr2n + n->leafn_to_litr3n + n->leafn_to_litr4n
		+ n->m_leafn_to_litr1n + n->m_leafn_to_litr2n + n->m_leafn_to_litr3n + n->m_leafn_to_litr4n
		+ n->frootn_to_litr1n_bg + n->frootn_to_litr2n_bg + n->frootn_to_litr3n_bg + n->frootn_to_litr4n_bg
		+ n->m_frootn_to_litr1n_bg + n->m_frootn_to_litr2n_bg + n->m_frootn_to_litr3n_bg + n->m_frootn_to_litr4n_bg
		+ n->cwdn_to_litr2n + n->cwdn_to_litr3n + n->cwdn_to_litr4n
		+ n->cwdn_to_litr2n_bg + n->cwdn_to_litr3n_bg + n->cwdn_to_litr4n_bg;
	for (k = 5; k < 10; k++) v[11] += src[k] / 1000.0;
	v[12] = (n->potential_immob > 0.0 && patch[0].soil_ns.fract_potential_immob < 1.0) ? 1.0 : 0.0;
	v[13] = patch[0].soil_ns.nitrate; v[14] = patch[0].soil_ns.sminn;
	/* slots: 0-12 summed as listed in the header (nlim_days = slot 12); 13/14 means */
	for (k = 0; k < 13; k++) s->a[k] += v[k];
	s->a[15] += v[13]; s->a[16] += v[14];
	s->a[17] += zone[0].ndep_NO3 + zone[0].ndep_NH4; s->a[18] += n->DON_to_gw;
	s->a[19] += patch[0].streamflow_PON; s->a[20] += n->nfix_to_sminn;
	s->a[13] += patch[0].rootzone.S; s->a[14] += patch[0].sat_deficit;
	s->days++;
}
