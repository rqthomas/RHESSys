/*--------------------------------------------------------------*/
/* 																*/
/*					output_stream_routing						*/
/*																*/
/*	output_stream_routing - creates output files objects.		*/
/*																*/
/*	NAME														*/
/*	output_stream_routing - outputs current contents of streamflow routing.			*/
/*																*/
/*	SYNOPSIS													*/
/*	void	output_stream_routing( int routing_flag,										*/	
/*					struct	basin_object	*basin,				*/
/*					struct	date	date,  						*/
/*					FILE 	*outfile)							*/
/*																*/
/*	OPTIONS														*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	outputs streamflow routing results according to commandline			*/
/*	specifications to specific files							*/
/*																*/
/*	PROGRAMMER NOTES											*/
/*																*/
/*	We only permit one fileset per spatial modelling level.     */
/*	Each fileset has one file for each timestep.  				*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include "rhessys.h"

void	output_stream_routing(			
					 struct	stream_network_object  *stream_network,
					 struct command_line_object *command_line,
					 struct	date	date,
					 FILE *outfile)
{
	/*--------------------------------------------------------------*/
	/*      Output streamflow routing results.			*/
	/*	Columns: day month year reach_ID Qout(m3/day)		*/
	/*	         lateral_input(m3/day) Qin(m3/day)		*/
	/*	         water_depth(m) reservoir_storage(ha-m)		*/
	/*	Grow mode (-g): NO3_out NH4_out DON_out DOC_out		*/
	/*	         sediment_out lateral_NO3 lateral_NH4		*/
	/*	         lateral_DON lateral_DOC lateral_sediment	*/
	/*	Else: sediment_out lateral_sediment			*/
	/*	Then: POC_out PON_out lateral_POC lateral_PON		*/
	/*	         lateral_POC_labile lateral_PON_labile		*/
	/*	         lateral_POC_sed lateral_PON_sed		*/
	/*	Loads kg/day (N as N, C as C); lateral_* = from lateral	*/
	/*	input patches and neighbour hillslopes; lateral_POC/PON	*/
	/*	= leaf litter (stream_litter_overhang) + eroded soil	*/
	/*	organic matter (lateral_POC/PON_sed); lateral_POC/PON_labile	*/
	/*	= the litr1 part of the leaf litter			*/
	/*	With -strbgc: benthic_POC benthic_PON benthic_sed (kg),	*/
	/*	         POC_deposit POC_entrain sed_deposit sed_entrain	*/
	/*	         Frag_C Frag_N DOM_dec_C N_mineral stream_CO2	*/
	/*	         stream_denitrif stream_nitrif (kg/day), H_L	*/
	/*	         (m/day), w_wet (m), DOCr_out DONr_out		*/
	/*	         lateral_DOCr lateral_DONr DOMr_dec_C (kg/day),	*/
	/*	         benthic_FPOC benthic_FPON (kg), FPOM_prod_C	*/
	/*	         Bed_resp_C CPOC_out CPON_out (kg/day),		*/
	/*	         benthic_SPOC (kg), SPOC_out (kg/day),		*/
	/*	         benthic_SPON (kg), SPON_out (kg/day)		*/
	/*	With -strtemp: T_mean T_lat T_up T_gw T_sub (C;		*/
	/*	         -9999 = no flow), shade (0-1), pai_rip (m2/m2),	*/
	/*	         H_sw H_lw H_evap H_sens (kJ/m2/day),		*/
	/*	         Q_lat_gw Q_lat_sub (m3/day)			*/
	/*--------------------------------------------------------------*/
	if (command_line[0].grow_flag > 0)
		fprintf(outfile, "%ld %ld %ld %d %lf %lf %lf %lf %lf %e %e %e %e %e %e %e %e %e %e",
			date.day,
			date.month,
			date.year,
			stream_network[0].reach_ID,
			stream_network[0].Qout * 86400,
			stream_network[0].previous_lateral_input * stream_network[0].length * 86400,
			stream_network[0].previous_Qin * 86400,
			stream_network[0].water_depth,
			stream_network[0].reservoir.initial_storage/10000,
			stream_network[0].NO3_out, stream_network[0].NH4_out,
			stream_network[0].DON_out, stream_network[0].DOC_out,
			stream_network[0].sediment_out,
			stream_network[0].lateral_NO3, stream_network[0].lateral_NH4,
			stream_network[0].lateral_DON, stream_network[0].lateral_DOC,
			stream_network[0].lateral_sediment);
	else
		fprintf(outfile, "%ld %ld %ld %d %lf %lf %lf %lf %lf %lf %lf",
			date.day,
			date.month,
			date.year,
			stream_network[0].reach_ID,
			stream_network[0].Qout * 86400,
			stream_network[0].previous_lateral_input * stream_network[0].length * 86400,
			stream_network[0].previous_Qin * 86400,
			stream_network[0].water_depth,
			stream_network[0].reservoir.initial_storage/10000,
			stream_network[0].sediment_out,
			stream_network[0].lateral_sediment);
	fprintf(outfile, " %e %e %e %e %e %e %e %e",
		stream_network[0].POC_out, stream_network[0].PON_out,
		stream_network[0].lateral_POC, stream_network[0].lateral_PON,
		stream_network[0].lateral_POC_labile, stream_network[0].lateral_PON_labile,
		stream_network[0].lateral_POC_sed, stream_network[0].lateral_PON_sed);
	/* in-stream processing (-strbgc): streambed stores kg, fluxes kg/day, H_L m/day, w_wet m;
	   DOC_out/DON_out above are the labile pool, DOCr_out/DONr_out the refractory pool */
	if (command_line[0].stream_bgc_flag == 1)
		fprintf(outfile, " %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %f %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e",
			stream_network[0].benthic_POC, stream_network[0].benthic_PON, stream_network[0].benthic_sed,
			stream_network[0].POC_deposit, stream_network[0].POC_entrain,
			stream_network[0].sed_deposit, stream_network[0].sed_entrain,
			stream_network[0].Frag_C, stream_network[0].Frag_N,
			stream_network[0].DOM_dec_C, stream_network[0].N_mineral,
			stream_network[0].stream_CO2, stream_network[0].stream_denitrif, stream_network[0].stream_nitrif,
			stream_network[0].H_L, stream_network[0].w_wet,
			stream_network[0].DOCr_out, stream_network[0].DONr_out,
			stream_network[0].lateral_DOCr, stream_network[0].lateral_DONr,
			stream_network[0].DOMr_dec_C,
			stream_network[0].benthic_FPOC, stream_network[0].benthic_FPON,
			stream_network[0].FPOM_prod_C, stream_network[0].Bed_resp_C,
			stream_network[0].CPOC_out, stream_network[0].CPON_out,
			stream_network[0].benthic_SPOC, stream_network[0].SPOC_out,
			stream_network[0].benthic_SPON, stream_network[0].SPON_out);
	/* stream temperature (-strtemp): C, 0-1, m2/m2, kJ/m2/day, m3/day */
	if (command_line[0].stream_temp_flag == 1)
		fprintf(outfile, " %f %f %f %f %f %f %f %f %f %f %f %e %e",
			stream_network[0].T_mean,
			stream_network[0].T_lat, stream_network[0].T_up,
			stream_network[0].T_gw, stream_network[0].T_sub,
			stream_network[0].shade, stream_network[0].pai_rip,
			stream_network[0].H_sw, stream_network[0].H_lw, stream_network[0].H_evap,
			stream_network[0].H_sens,
			stream_network[0].Q_lat_gw, stream_network[0].Q_lat_sub);
	fprintf(outfile, "\n");
	return;
} /*end output_stream_routing*/
