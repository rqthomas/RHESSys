/*--------------------------------------------------------------*/
/* 								*/
/*								*/
/*	resolve_sminn_competition				*/
/*								*/
/*	NAME							*/
/*		resolve_sminn_competition			*/
/*								*/
/*	SYNOPSIS						*/
/*	int resolve_sminn_competition(				*/
/*   			    struct  soil_n_object   *ns_soil,	*/
/*     			    struct ndayflux_patch_struct *ndf)  */
/*								*/
/*	returns:						*/
/*								*/
/*	OPTIONS							*/
/*								*/
/*	DESCRIPTION						*/
/*								*/
/*								*/
/*	PROGRAMMER NOTES					*/
/*								*/
/*								*/
/*              modified from Peter Thornton (1998)             */
/*                      dynamic - 1d-bgc ver4.0                 */
/*		plant uptake under limiting nitrogen is 	*/
/*		now a function of root density			*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "rhessys.h"
#include "phys_constants.h"
/* FATES-only switches (construct_command_line.c sets them; defaults leave legacy unchanged) */
double rhessys_lit_rf_mult = 1.0;	/* -demog_mic_rf */
int rhessys_mic_first = 0;		/* -demog_mic_first */
double rhessys_nit_k = -1.0;
double rhessys_ad_f3 = 1.0, rhessys_ad_f4 = 1.0;
double rhessys_dh_mult = 1.0, rhessys_dh_s0 = 0.9, rhessys_dh_s1 = 1.0;	/* -demog_denit_hot */	/* -demog_ad (accelerated soil3 / soil4 decomposition) */		/* -demog_nit_k (1/day; < 0 = RHESSys nitrification) */

int resolve_sminn_competition(
							  struct  soil_n_object   *ns_soil,
							  double surface_NO3,
							  double surface_NH4,
							  double rooting_depth,
							  double active_zone_z,
							  double N_decay_rate,
							  struct ndayflux_patch_struct *ndf)
{
	/*------------------------------------------------------*/
	/*	Local Function Declarations.						*/
	/*------------------------------------------------------*/
	
	/*------------------------------------------------------*/
	/*	Local Variable Definition. 							*/
	/*------------------------------------------------------*/
	double sum_ndemand, sum_avail, sum_avail_plant;
	double actual_immob, actual_uptake, perc_inroot, actual_immob_inroot;
	/*--------------------------------------------------------------*/
	/* compare the combined decomposition immobilization and plant*/
	/*growth N demands against the available soil mineral N pool. */
	/*--------------------------------------------------------------*/
	sum_ndemand = ndf->plant_potential_ndemand + ndf->potential_immob;
	sum_avail = max(ns_soil->sminn + ns_soil->nitrate + ndf->mineralized, 0.0);

	if (sum_ndemand > ZERO) {
	/*--------------------------------------------------------------*/
	/* limit available N for plants by rooting depth		*/
	/* for really small rooting depths this can be problematic	*/
	/* for now provide a minimum access				*/
	/* Also allow immobiliation to use entire active zone 		*/
	/*--------------------------------------------------------------*/
	perc_inroot = (1.0-exp(-N_decay_rate * rooting_depth)) /
			(1.0 - exp(-N_decay_rate * active_zone_z));
	perc_inroot = min(perc_inroot,1.0);
	if (rooting_depth > ZERO)
		perc_inroot = max(0.1, perc_inroot);


	sum_avail_plant = perc_inroot * sum_avail;

	if (sum_ndemand <= sum_avail_plant){
	/* N availability is not limiting immobilization or plant
		uptake, and both can proceed at their potential rates */
		actual_immob = ndf->potential_immob;
		ns_soil->nlimit = 0;
		ns_soil->fract_potential_immob = 1.0;
		ns_soil->fract_potential_uptake = 1.0;
		ndf->plant_avail_uptake = ndf->plant_potential_ndemand;
	}
	else{
	/* N availability can not satisfy the sum of immobiliation and
	plant growth demands, so these two demands compete for available
		soil mineral N */
		ns_soil->nlimit = 1;
		if (rhessys_mic_first) {
		/* -demog_mic_first: microbes are served first, from the N outside the root zone and then
		   from the root zone; plants get what is left in the root zone */
			double outside = sum_avail - sum_avail_plant;
			double immob = min(ndf->potential_immob, sum_avail);
			actual_immob_inroot = max(0.0, immob - outside);
			actual_uptake = max(0.0, min(ndf->plant_potential_ndemand, sum_avail_plant - actual_immob_inroot));
		}
		else {
		actual_immob_inroot = (sum_avail_plant) * (ndf->potential_immob/sum_ndemand);
		actual_uptake = sum_avail_plant - actual_immob_inroot;
		}
		if (ndf->potential_immob == 0)
			ns_soil->fract_potential_immob = 0.0;
		else { 
			actual_immob =  actual_immob_inroot + sum_avail-sum_avail_plant;
			ns_soil->fract_potential_immob = min(1.0,actual_immob/ndf->potential_immob);
			}
		if (ndf->plant_potential_ndemand == 0) {
			ns_soil->fract_potential_uptake = 0.0;
			ndf->plant_avail_uptake = actual_uptake;
		}
		else {
			ns_soil->fract_potential_uptake = actual_uptake
				/ ndf->plant_potential_ndemand;
			ndf->plant_avail_uptake = actual_uptake;
		}
	}

	}  
/* no demand case */	
	else { 
		ns_soil->nlimit = 0;
		ns_soil->fract_potential_immob = 1.0;
		ns_soil->fract_potential_uptake = 1.0;
		ndf->plant_avail_uptake = ndf->plant_potential_ndemand;
		}
	return(0);
} /* end resolve_sminn_competition.c */

