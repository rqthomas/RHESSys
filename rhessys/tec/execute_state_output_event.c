/*--------------------------------------------------------------*/
/* 																*/
/*					execute_state_output_event					*/
/*																*/
/*	execute_state_output_event - outputs state data			*/
/*																*/
/*	NAME														*/
/*	execute_state_output_event - outputs state data 	.		*/
/*																*/
/*	SYNOPSIS													*/
/*	void	execute_state_output_event(						*/
/*					struct	world_object	*world,				*/
/*					struct	date	current_date,				*/
/*					struct	date	end_date,				*/
/*					struct	command_line_object *command_line)	*/
/*																*/
/*																*/
/*	OPTIONS														*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	outputs current world state - in worldfile format			*/
/*																*/
/*	PROGRAMMER NOTES											*/
/*																*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include "rhessys.h"
#include "rhessys_veg.h"

void	execute_state_output_event(
								   struct	world_object	*world,
								   struct	date	current_date,
								   struct	date	end_date,
								   struct	command_line_object *command_line)
{
    /* Unused parameters retained for interface compatibility: end_date. */
    (void)end_date;
	/*--------------------------------------------------------------*/
	/*	Local function definition.									*/
	/*--------------------------------------------------------------*/
	void output_basin_state(
		struct	basin_object *,
		struct	date,
		struct	command_line_object *,
		FILE	*);
	void output_stream_routing_state(
		struct	world_object *,
		FILE	*);
	/*--------------------------------------------------------------*/
	/*	Local variable definition.									*/
	/*--------------------------------------------------------------*/
	/* Cleanup note: removed unused local loop index i. */
	int b;
	FILE	*outfile;
	char	filename[MAXSTR+100];
	char	ext[20];
	char	par[10];
	/*--------------------------------------------------------------*/
	/*	Try to open the world file in read mode.					*/
	/*--------------------------------------------------------------*/
	/*--------------------------------------------------------------*/
	/*	A tec event at day D hour H runs before hour H of day D. At	*/
	/*	hour 1 that is before anything of day D (the end of day D-1),	*/
	/*	the only point where all pools belong to the same moment; a	*/
	/*	restart from it with -st Y M D 1 reproduces a continuous run.	*/
	/*	At any other hour, day D's daily_I step (phenology,		*/
	/*	litterfall) and part of its hours have run but not its	*/
	/*	daily_F step (soil BGC, stream routing): such a state cannot	*/
	/*	be restarted exactly.						*/
	/*--------------------------------------------------------------*/
	if (current_date.hour != 1)
		fprintf(stderr, "WARNING: output_current_state at hour %ld of %ld-%ld-%ld: the state is taken partway through the "
			"day and a restart from it will not match a continuous run. For an exact restart write it at hour 1 "
			"(%ld %ld %ld 1 output_current_state, the end of the previous day) and restart with -st %ld %ld %ld 1.\n",
			current_date.hour, current_date.year, current_date.month, current_date.day,
			current_date.year, current_date.month, current_date.day,
			current_date.year, current_date.month, current_date.day);
	sprintf(ext,".Y%4ldM%ldD%ldH%ld",current_date.year,
		current_date.month,
		current_date.day,
		current_date.hour);

	strcpy(filename, command_line[0].world_filename);
	if (command_line[0].parallel_flag > 0) {
		sprintf(par, "%d", command_line[0].parallel_flag);
		strcat(filename, par);
	}
	strcat(filename, ext);
	strcat(filename, ".state");

	/*--------------------------------------------------------------*/
	/*	open output file											*/
	/*--------------------------------------------------------------*/
	if ( ( outfile = fopen(filename, "w")) == NULL ){
		fprintf(stderr,"FATAL ERROR: in execute_state_output_event.\n");
		exit(EXIT_FAILURE);
	}

	fprintf(outfile, "\n%-30d %s", world[0].ID,
		"world_ID");
	fprintf(outfile, "\n%-30d %s", world[0].num_basin_files,
		"num_basins");
	/*--------------------------------------------------------------*/
	/*	output basins												*/
	/*--------------------------------------------------------------*/
	for (b=0; b < world[0].num_basin_files; ++ b ) {
        printf("output basin state ...\n");
		output_basin_state(world[0].basins[b], current_date, command_line, outfile);
        printf("output basin state finished\n");
	}
	/*--------------------------------------------------------------*/
	/*	stream reach state, after all basins (-str)		*/
	/*--------------------------------------------------------------*/
	if (command_line[0].stream_routing_flag == 1)
		output_stream_routing_state(world, outfile);
	fclose(outfile);
    printf("output basin state file closed\n");
	/* FATES backend (-demog): its restart next to the state file */
	if (command_line[0].demog_flag)
		veg_host_write_restart(filename);
	return;
} /*end execute_state_output_event*/
