/*--------------------------------------------------------------*/
/* 																*/
/*					output_stream_routing_state					*/
/*																*/
/*	output_stream_routing_state - appends the stream reach		*/
/*	routing state to a world state file.						*/
/*																*/
/*	SYNOPSIS													*/
/*	void	output_stream_routing_state(						*/
/*					struct	world_object	*world,				*/
/*					FILE	*outfile)							*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	Writes the values compute_stream_routing carries from one	*/
/*	day to the next, so a restart from the state file matches	*/
/*	a continuous run.  The block follows all basins:			*/
/*																*/
/*	stream_routing_state										*/
/*	<n>  num_stream_state_basins								*/
/*	  <ID> basin_ID												*/
/*	  <n>  num_stream_reaches									*/
/*	  reach_ID initial_flow previous_lateral_input water_depth	*/
/*	           reservoir_storage Qout previous_Qin   (one line per reach) */
/*								*/
/*	then, per basin, the optional blocks of the stream options	*/
/*	that are on (same header lines, one record per reach):	*/
/*	stream_benthic_state  reach_ID POC PON sed FPOC FPON SPOC SPON (-strbgc) */
/*	stream_hold_state  reach_ID NO3 NH4 DON DOC DONr DOCr (-strbgc) */
/*	stream_temperature_state  reach_ID T_mean T_gw_mem T_sub_mem (-strtemp) */
/*																*/
/*	Read back by read_stream_routing_state.						*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include "rhessys.h"

void	output_stream_routing_state(
									struct	world_object	*world,
									FILE	*outfile)
{
	/*--------------------------------------------------------------*/
	/*	Local variable definition.									*/
	/*--------------------------------------------------------------*/
	int b, i, num_basins;
	struct stream_list_object *stream_list;
	struct stream_network_object *reach;

	num_basins = 0;
	for (b=0; b < world[0].num_basin_files; b++)
		if (world[0].basins[b][0].stream_list.stream_network != NULL) num_basins++;

	fprintf(outfile, "\nstream_routing_state");
	fprintf(outfile, "\n%-30d %s", num_basins, "num_stream_state_basins");
	for (b=0; b < world[0].num_basin_files; b++) {
		stream_list = &(world[0].basins[b][0].stream_list);
		if (stream_list->stream_network == NULL) continue;
		fprintf(outfile, "\n   %-30d %s", world[0].basins[b][0].ID, "basin_ID");
		fprintf(outfile, "\n   %-30d %s", stream_list->num_reaches, "num_stream_reaches");
		for (i=0; i < stream_list->num_reaches; i++) {
			reach = &(stream_list->stream_network[i]);
			fprintf(outfile, "\n   %d %.17g %.17g %.17g %.17g %.17g %.17g",
				reach->reach_ID,
				reach->initial_flow,
				reach->previous_lateral_input,
				reach->water_depth,
				(reach->reservoir_ID != 0) ? reach->reservoir.initial_storage : 0.0,
				reach->Qout,
				reach->previous_Qin);
		}
	}
	/* streambed stores (-strbgc only) */
	for (b=0; b < world[0].num_basin_files; b++) {
		stream_list = &(world[0].basins[b][0].stream_list);
		if ((stream_list->stream_network == NULL) || (stream_list->bgc_flag != 1)) continue;
		fprintf(outfile, "\nstream_benthic_state");
		fprintf(outfile, "\n   %-30d %s", world[0].basins[b][0].ID, "basin_ID");
		fprintf(outfile, "\n   %-30d %s", stream_list->num_reaches, "num_stream_reaches");
		for (i=0; i < stream_list->num_reaches; i++) {
			reach = &(stream_list->stream_network[i]);
			/* reach_ID, streambed leaf POC, PON, sediment, FPOM C, FPOM N, sediment-bound soil OM C, N (kg) */
			fprintf(outfile, "\n   %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g", reach->reach_ID,
				reach->benthic_POC, reach->benthic_PON, reach->benthic_sed, reach->benthic_FPOC, reach->benthic_FPON,
				reach->benthic_SPOC, reach->benthic_SPON);
		}
	}
	/* dissolved loads held in dry reaches (-strbgc only): reach_ID NO3 NH4 DON DOC DONr DOCr (kg) */
	for (b=0; b < world[0].num_basin_files; b++) {
		stream_list = &(world[0].basins[b][0].stream_list);
		if ((stream_list->stream_network == NULL) || (stream_list->bgc_flag != 1)) continue;
		fprintf(outfile, "\nstream_hold_state");
		fprintf(outfile, "\n   %-30d %s", world[0].basins[b][0].ID, "basin_ID");
		fprintf(outfile, "\n   %-30d %s", stream_list->num_reaches, "num_stream_reaches");
		for (i=0; i < stream_list->num_reaches; i++) {
			reach = &(stream_list->stream_network[i]);
			fprintf(outfile, "\n   %d %.17g %.17g %.17g %.17g %.17g %.17g", reach->reach_ID,
				reach->hold_NO3, reach->hold_NH4, reach->hold_DON, reach->hold_DOC, reach->hold_DONr, reach->hold_DOCr);
		}
	}
	/* stream temperature (-strtemp only): reach_ID T_mean T_gw_mem T_sub_mem; the restart
	   needs only the running means (T_mean is the last day's value, for reference) */
	for (b=0; b < world[0].num_basin_files; b++) {
		stream_list = &(world[0].basins[b][0].stream_list);
		if ((stream_list->stream_network == NULL) || (stream_list->temp_flag != 1)) continue;
		fprintf(outfile, "\nstream_temperature_state");
		fprintf(outfile, "\n   %-30d %s", world[0].basins[b][0].ID, "basin_ID");
		fprintf(outfile, "\n   %-30d %s", stream_list->num_reaches, "num_stream_reaches");
		for (i=0; i < stream_list->num_reaches; i++) {
			reach = &(stream_list->stream_network[i]);
			fprintf(outfile, "\n   %d %.17g %.17g %.17g", reach->reach_ID,
				reach->T_mean, reach->T_gw_mem, reach->T_sub_mem);
		}
	}
	fprintf(outfile, "\n");
	return;
} /*end output_stream_routing_state*/
