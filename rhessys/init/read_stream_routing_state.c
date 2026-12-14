/*--------------------------------------------------------------*/
/* 																*/
/*					read_stream_routing_state					*/
/*																*/
/*	read_stream_routing_state - restores stream reach routing	*/
/*	state from the end of a world state file.					*/
/*																*/
/*	SYNOPSIS													*/
/*	void	read_stream_routing_state(							*/
/*					struct	world_object	*world,				*/
/*					FILE	*world_file)						*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	Called after all basins are constructed.  Looks for the		*/
/*	stream_routing_state block written by						*/
/*	output_stream_routing_state; if the file has none (a cold	*/
/*	start) the reaches keep their initial values.			*/
/*	Reaches are matched by basin_ID and reach_ID.				*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <string.h>
#include "rhessys.h"

/* one reach record of an optional stream block: reach_ID and exactly n values; any other layout is fatal */
static void read_reach_record(FILE *f, char *block, char *layout, int rec, int n, int *reach_ID, double *v)
{
	char line[4096], *ptr;
	int used, k;
	double extra;
	if ((fgets(line, sizeof(line), f) == NULL) || (sscanf(line, "%d%n", reach_ID, &used) != 1)) k = -1;
	else {
		ptr = line + used;
		for (k = 0; k < n; k++) {
			if (sscanf(ptr, "%lf%n", &v[k], &used) != 1) break;
			ptr += used;
		}
		if ((k == n) && (sscanf(ptr, "%lf", &extra) == 1)) k = n + 1;
	}
	if (k != n) {
		fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, %s record %d is not \"%s\" (%d values)\n",
			block, rec, layout, n + 1);
		exit(EXIT_FAILURE);
	}
}

/* basin header of an optional stream block; returns the basin's stream list, or NULL if the basin has none */
static struct stream_list_object *read_block_header(struct world_object *world, FILE *f, char *block, int *num_reaches)
{
	int	read_record(FILE *, char *);
	char	record[MAXSTR];
	int b, basin_ID;
	struct stream_list_object *stream_list = NULL;
	if ((fscanf(f, "%d", &basin_ID) != 1) || (read_record(f, record), fscanf(f, "%d", num_reaches) != 1)) {
		fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, bad %s header\n", block);
		exit(EXIT_FAILURE);
	}
	read_record(f, record);
	for (b=0; b < world[0].num_basin_files; b++)
		if (world[0].basins[b][0].ID == basin_ID) stream_list = &(world[0].basins[b][0].stream_list);
	if ((stream_list != NULL) && (stream_list->stream_network == NULL)) stream_list = NULL;
	return(stream_list);
}

/* the reach of a stream list with this ID, or NULL */
static struct stream_network_object *find_reach(struct stream_list_object *stream_list, int reach_ID)
{
	int k;
	if (stream_list == NULL) return(NULL);
	for (k=0; k < stream_list->num_reaches; k++)
		if (stream_list->stream_network[k].reach_ID == reach_ID) return(&(stream_list->stream_network[k]));
	return(NULL);
}

void	read_stream_routing_state(
								  struct	world_object	*world,
								  FILE	*world_file)
{
	/*--------------------------------------------------------------*/
	/*	Local function definition.									*/
	/*--------------------------------------------------------------*/
	int	read_record(FILE *, char *);
	/*--------------------------------------------------------------*/
	/*	Local variable definition.									*/
	/*--------------------------------------------------------------*/
	int b, i, k, s, num_basins, basin_ID, num_reaches, reach_ID, num_restored, num_missing;
	double initial_flow, previous_lateral_input, water_depth, reservoir_storage, Qout, previous_Qin;
	char	token[MAXSTR];
	char	record[MAXSTR];
	struct stream_list_object *stream_list;
	struct stream_network_object *reach;

	/*--------------------------------------------------------------*/
	/*	find the block; a cold-start worldfile has none				*/
	/*--------------------------------------------------------------*/
	while (fscanf(world_file, "%s", token) == 1) {
		if (strcmp(token, "stream_routing_state") == 0) break;
	}
	if (feof(world_file) || strcmp(token, "stream_routing_state") != 0) {
		printf("\nNo stream_routing_state in worldfile; stream reaches start empty\n");
		return;
	}

	if (fscanf(world_file, "%d", &num_basins) != 1) {
		fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, cannot read num_stream_state_basins\n");
		exit(EXIT_FAILURE);
	}
	read_record(world_file, record);

	for (s=0; s < num_basins; s++) {
		if (fscanf(world_file, "%d", &basin_ID) != 1) {
			fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, cannot read basin_ID\n");
			exit(EXIT_FAILURE);
		}
		read_record(world_file, record);
		if (fscanf(world_file, "%d", &num_reaches) != 1) {
			fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, cannot read num_stream_reaches\n");
			exit(EXIT_FAILURE);
		}
		read_record(world_file, record);

		stream_list = NULL;
		for (b=0; b < world[0].num_basin_files; b++)
			if (world[0].basins[b][0].ID == basin_ID) stream_list = &(world[0].basins[b][0].stream_list);
		if ((stream_list != NULL) && (stream_list->stream_network == NULL)) stream_list = NULL;
		if (stream_list == NULL)
			fprintf(stderr, "WARNING: stream_routing_state for basin %d ignored (no stream network)\n", basin_ID);

		num_restored = 0;
		num_missing = 0;
		for (i=0; i < num_reaches; i++) {
			if (fscanf(world_file, "%d %lf %lf %lf %lf %lf %lf", &reach_ID,
				&initial_flow, &previous_lateral_input, &water_depth,
				&reservoir_storage, &Qout, &previous_Qin) != 7) {
				fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, bad reach record %d of basin %d\n",
					i, basin_ID);
				exit(EXIT_FAILURE);
			}
			if (stream_list == NULL) continue;
			reach = NULL;
			for (k=0; k < stream_list->num_reaches; k++)
				if (stream_list->stream_network[k].reach_ID == reach_ID) {
					reach = &(stream_list->stream_network[k]);
					break;
				}
			if (reach == NULL) {
				num_missing++;
				continue;
			}
			reach->initial_flow = initial_flow;
			reach->previous_lateral_input = previous_lateral_input;
			reach->water_depth = water_depth;
			if (reach->reservoir_ID != 0) reach->reservoir.initial_storage = reservoir_storage;
			reach->Qout = Qout;
			reach->previous_Qin = previous_Qin;
			num_restored++;
		}
		if (stream_list != NULL) {
			printf("\nStream routing state restored for %d of %d reaches in basin %d\n",
				num_restored, stream_list->num_reaches, basin_ID);
			if ((num_missing > 0) || (num_restored != stream_list->num_reaches))
				fprintf(stderr, "WARNING: stream_routing_state does not match the stream table "
					"(%d saved reaches not found, %d reaches start empty)\n",
					num_missing, stream_list->num_reaches - num_restored);
		}
	}
	/*--------------------------------------------------------------*/
	/*	optional blocks after the routing block, one per basin and	*/
	/*	in any order, for the stream options that are on:		*/
	/*	stream_benthic_state and stream_hold_state (-strbgc),	*/
	/*	stream_temperature_state				*/
	/*	(-strtemp). Blocks of options that				*/
	/*	are off are read and ignored.					*/
	/*--------------------------------------------------------------*/
	{
		int found_t = 0, found_b = 0, nt;
		double v[8];
		while (fscanf(world_file, "%s", token) == 1) {
			if (strcmp(token, "stream_benthic_state") == 0) {
				/* streambed stores (kg): leaves POC/PON, sediment, FPOM C/N, sediment-bound soil OM C/N */
				stream_list = read_block_header(world, world_file, token, &num_reaches);
				if ((stream_list != NULL) && (stream_list->bgc_flag != 1)) stream_list = NULL;
				for (i=0; i < num_reaches; i++) {
					read_reach_record(world_file, "stream_benthic_state", "reach_ID POC PON sed FPOC FPON SPOC SPON",
						i, 7, &reach_ID, v);
					if ((reach = find_reach(stream_list, reach_ID)) == NULL) continue;
					reach->benthic_POC = v[0]; reach->benthic_PON = v[1]; reach->benthic_sed = v[2];
					reach->benthic_FPOC = v[3]; reach->benthic_FPON = v[4];
					reach->benthic_SPOC = v[5]; reach->benthic_SPON = v[6];
				}
				if (stream_list != NULL) found_b++;
			}
			if (strcmp(token, "stream_hold_state") == 0) {
				/* dissolved loads held in a dry reach (kg); no block = nothing held */
				stream_list = read_block_header(world, world_file, token, &num_reaches);
				if ((stream_list != NULL) && (stream_list->bgc_flag != 1)) stream_list = NULL;
				for (i=0; i < num_reaches; i++) {
					read_reach_record(world_file, "stream_hold_state", "reach_ID NO3 NH4 DON DOC DONr DOCr",
						i, 6, &reach_ID, v);
					if ((reach = find_reach(stream_list, reach_ID)) == NULL) continue;
					reach->hold_NO3 = v[0]; reach->hold_NH4 = v[1]; reach->hold_DON = v[2];
					reach->hold_DOC = v[3]; reach->hold_DONr = v[4]; reach->hold_DOCr = v[5];
				}
			}
			if (strcmp(token, "stream_temperature_state") == 0) {
				stream_list = read_block_header(world, world_file, token, &num_reaches);
				if ((stream_list != NULL) && (stream_list->temp_flag != 1)) stream_list = NULL;
				nt = 0;
				for (i=0; i < num_reaches; i++) {
					read_reach_record(world_file, "stream_temperature_state", "reach_ID T_mean T_gw_mem T_sub_mem",
						i, 3, &reach_ID, v);
					if ((reach = find_reach(stream_list, reach_ID)) == NULL) continue;
					reach->T_mean = v[0]; reach->T_gw_mem = v[1]; reach->T_sub_mem = v[2];
					nt++;
				}
				if (stream_list != NULL) {
					found_t++;
					if (nt != stream_list->num_reaches)
						fprintf(stderr, "WARNING: stream_temperature_state restored %d of %d reaches; the rest start at stream_T_init\n",
							nt, stream_list->num_reaches);
				}
			}
		}
		for (b=0; b < world[0].num_basin_files; b++)
			if ((world[0].basins[b][0].stream_list.bgc_flag == 1) && (found_b == 0))
				fprintf(stderr, "WARNING: no stream_benthic_state in worldfile; streambed stores start empty\n");
		if (found_b > 0) printf("\nStreambed (benthic) stores restored for %d basin(s)\n", found_b);
		for (b=0; b < world[0].num_basin_files; b++)
			if ((world[0].basins[b][0].stream_list.temp_flag == 1) && (found_t == 0))
				fprintf(stderr, "WARNING: no stream_temperature_state in worldfile; stream temperatures start at stream_T_init\n");
		if (found_t > 0) printf("\nStream temperature state restored for %d basin(s)\n", found_t);
	}
	return;
} /*end read_stream_routing_state*/
