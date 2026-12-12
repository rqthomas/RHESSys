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
/*	output_stream_routing_state; if the file has none (an older	*/
/*	worldfile) the reaches keep their cold-start values.		*/
/*	Reaches are matched by basin_ID and reach_ID.				*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <string.h>
#include "rhessys.h"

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
	/*	find the block; an older worldfile has none					*/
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
	/*	in any order: in-stream processing stores (-strbgc,		*/
	/*	stream_benthic_state) and stream temperature (-strtemp,		*/
	/*	stream_temperature_state)					*/
	/*--------------------------------------------------------------*/
	{
		int found = 0, found_t = 0, nt;
		double Tw, Tg, Ts;
		double bPOC, bPON, wc[11];
		char line[1024];
		int nwc;
		while (fscanf(world_file, "%s", token) == 1) {
			if (strcmp(token, "stream_temperature_state") == 0) {
				/* reach_ID T_mean T_gw_mem T_sub_mem (older states: T_water) */
				if ((fscanf(world_file, "%d", &basin_ID) != 1)) break;
				read_record(world_file, record);
				if (fscanf(world_file, "%d", &num_reaches) != 1) break;
				read_record(world_file, record);
				stream_list = NULL;
				for (b=0; b < world[0].num_basin_files; b++)
					if (world[0].basins[b][0].ID == basin_ID) stream_list = &(world[0].basins[b][0].stream_list);
				nt = 0;
				for (i=0; i < num_reaches; i++) {
					if (fscanf(world_file, "%d %lf %lf %lf", &reach_ID, &Tw, &Tg, &Ts) != 4) {
						fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, bad stream_temperature_state record %d\n", i);
						exit(EXIT_FAILURE);
					}
					if ((stream_list == NULL) || (stream_list->stream_network == NULL) || (stream_list->temp_flag != 1)) continue;
					for (k=0; k < stream_list->num_reaches; k++)
						if (stream_list->stream_network[k].reach_ID == reach_ID) {
							stream_list->stream_network[k].T_mean = Tw;
							stream_list->stream_network[k].T_gw_mem = Tg;
							stream_list->stream_network[k].T_sub_mem = Ts;
							nt++;
							break;
						}
				}
				if ((stream_list != NULL) && (stream_list->temp_flag == 1)) {
					found_t++;
					if (nt != stream_list->num_reaches)
						fprintf(stderr, "WARNING: stream_temperature_state restored %d of %d reaches; the rest start at stream_T_init\n",
							nt, stream_list->num_reaches);
				}
				continue;
			}
			if (strcmp(token, "stream_benthic_state") != 0) continue;
			found++;
			if ((fscanf(world_file, "%d", &basin_ID) != 1)) break;
			read_record(world_file, record);
			if (fscanf(world_file, "%d", &num_reaches) != 1) break;
			read_record(world_file, record);
			stream_list = NULL;
			for (b=0; b < world[0].num_basin_files; b++)
				if (world[0].basins[b][0].ID == basin_ID) stream_list = &(world[0].basins[b][0].stream_list);
			for (i=0; i < num_reaches; i++) {
				if (fscanf(world_file, "%d %lf %lf", &reach_ID, &bPOC, &bPON) != 3) {
					fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, bad stream_benthic_state record %d\n", i);
					exit(EXIT_FAILURE);
				}
				/* water-column stores follow on the same line (state files from
				   2026-10-08 on); older records have only the streambed store */
				/* 8 values from 2026-11-06 on (+ refractory wc_DONr, wc_DOCr); 6-value records leave them empty */
				/* 9th value from 2026-11-06 on: lag_water (kinematic-wave lag water in the solute store) */
				wc[0] = wc[1] = wc[2] = wc[3] = wc[4] = wc[5] = wc[6] = wc[7] = wc[8] = wc[9] = wc[10] = 0.0;
				if (fgets(line, sizeof(line), world_file) != NULL)
					nwc = sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &wc[0], &wc[1], &wc[2], &wc[3], &wc[4], &wc[5], &wc[6], &wc[7], &wc[8], &wc[9], &wc[10]);
				else nwc = 0;
				/* 10th-11th values from 2026-12-07 on, only for reaches holding benthic algae: alg_C alg_N (kg) */
				if ((nwc != 6) && (nwc != 8) && (nwc != 9) && (nwc != 11) && (nwc > 0)) {
					fprintf(stderr, "FATAL ERROR: in read_stream_routing_state, stream_benthic_state record %d has %d water-column values (expected 6, 8, 9 or 11)\n", i, nwc);
					exit(EXIT_FAILURE);
				}
				if ((stream_list == NULL) || (stream_list->stream_network == NULL)) continue;
				for (k=0; k < stream_list->num_reaches; k++)
					if (stream_list->stream_network[k].reach_ID == reach_ID) {
						stream_list->stream_network[k].benthic_POC = bPOC;
						stream_list->stream_network[k].benthic_PON = bPON;
						stream_list->stream_network[k].wc_NO3 = wc[0];
						stream_list->stream_network[k].wc_NH4 = wc[1];
						stream_list->stream_network[k].wc_DON = wc[2];
						stream_list->stream_network[k].wc_DOC = wc[3];
						stream_list->stream_network[k].wc_POC = wc[4];
						stream_list->stream_network[k].wc_PON = wc[5];
						stream_list->stream_network[k].wc_DONr = wc[6];
						stream_list->stream_network[k].wc_DOCr = wc[7];
						stream_list->stream_network[k].lag_water = wc[8];
						stream_list->stream_network[k].alg_C = wc[9];
						stream_list->stream_network[k].alg_N = wc[10];
						break;
					}
			}
		}
		for (b=0; b < world[0].num_basin_files; b++)
			if ((world[0].basins[b][0].stream_list.bgc_flag == 1) && (found == 0))
				fprintf(stderr, "WARNING: no stream_benthic_state in worldfile; streambed stores start empty\n");
		if (found > 0) printf("\nStreambed (benthic) stores restored for %d basin(s)\n", found);
		for (b=0; b < world[0].num_basin_files; b++)
			if ((world[0].basins[b][0].stream_list.temp_flag == 1) && (found_t == 0))
				fprintf(stderr, "WARNING: no stream_temperature_state in worldfile; stream temperatures start at stream_T_init\n");
		if (found_t > 0) printf("\nStream temperature state restored for %d basin(s)\n", found_t);
	}
	return;
} /*end read_stream_routing_state*/
