/*--------------------------------------------------------------*/
/* 																*/
/*					construct_stream_routing_topology					*/
/*																*/
/*	construct_stream_routing_topology.c - creates a patch object		*/
/*																*/
/*	NAME														*/
/*	construct_stream_routing_topology.c - creates a patch object		*/
/*																*/
/*	SYNOPSIS													*/
/*	struct stream_routing_list_object construct_stream_routing_topology( 		*/
/*							struct basin_object *basin)			*/
/*																*/
/* 																*/
/*																*/
/*	OPTIONS														*/
/*																*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*  reads stream_routing topology from input file						*/
/*	creates neighbourhood structure for each patch in the basin */
/*	returns a list giving order for patch-level stream_routing			*/
/*																*/
/*																*/
/*																*/
/*	PROGRAMMER NOTES											*/
/*																*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "rhessys.h"

struct stream_list_object construct_stream_routing_topology(
					  		  char *stream_filename,
							  struct basin_object *basin,
							  struct command_line_object *command_line)
													  
{
	/*--------------------------------------------------------------*/
	/*	Local function definition.									*/
	/*--------------------------------------------------------------*/
	struct patch_object *find_patch(int, int, int, struct basin_object *);
	struct hillslope_object *find_hillslope_in_basin(int, struct basin_object *);
	int assign_neighbours (struct neighbour_object *,
		int,
		struct basin_object *,
		FILE *);
	
	void *alloc(size_t, char *, char *);

	
	/*--------------------------------------------------------------*/
	/*	Local variable definition.									*/
	/*--------------------------------------------------------------*/
	struct patch_object *find_patch(int, int, int, struct basin_object *);
	struct hillslope_object *find_hillslope_in_basin(int, struct basin_object *);
	int assign_neighbours (struct neighbour_object *,
						   int,
						   struct basin_object *,
						   FILE *);
	
	void *alloc(size_t, char *, char *);
	
	
	/*--------------------------------------------------------------*/
	/*      Local variable definition.                                                                      */
	/*--------------------------------------------------------------*/
	int i, j, num_reaches,m,k,num_reservoir,reach_ID,reservoir_ID,flag_min_flow_storage;
	int hillID, patchID, zoneID;
	int neighbour_hill_num,neighbour_hill_count_0,neighbour_hill_count_1;    
	double month_max_storage[12],min_storage, min_outflow;
	FILE *stream_file;	
	FILE *reservoir_file;
	
	struct stream_list_object stream_list;
	struct stream_network_object *stream_network;
    	struct stream_network_object *stream_network_ini;
	struct hillslope_object *hillslope;
	
	
	

	
	/*--------------------------------------------------------------*/
	/*  Try to open the stream file in read mode.                    */
	/*--------------------------------------------------------------*/
	if ( (stream_file = fopen(stream_filename,"r")) == NULL ){
		fprintf(stderr,"FATAL ERROR:  Cannot open stream file %s\n",
				stream_filename);
		exit(0);
	} /*end if*/
	
	
	fscanf(stream_file,"%d",&num_reaches);
	stream_list.num_reaches = num_reaches;
	
	/*--------------------------------------------------------------*/
	/* allocate stream network					*/
	/*--------------------------------------------------------------*/
	
	stream_network_ini = (struct stream_network_object *)alloc(
							   num_reaches * sizeof(struct stream_network_object), " streamlist",
							   "construct_stream_routing_topography");
	stream_network = (struct stream_network_object *)alloc(
							  num_reaches * sizeof(struct stream_network_object), " streamlist",
							  "construct_stream_routing_topography");
	
	
	/*--------------------------------------------------------------*/
	/*      Read  each reach record.                                */
	/*--------------------------------------------------------------*/
	for (i=0; i< num_reaches; ++i) {
		neighbour_hill_num=0;
		neighbour_hill_count_0=0;
		neighbour_hill_count_1=0;
		stream_network_ini[i].reservoir_ID=0;
		fscanf(stream_file,"%d %lf %lf %lf %lf %lf %lf %d",
			   &(stream_network_ini[i].reach_ID),
			   &(stream_network_ini[i].top_width),
			   &(stream_network_ini[i].bottom_width),
			   &(stream_network_ini[i].max_height),
			   &(stream_network_ini[i].stream_slope),
			   &(stream_network_ini[i].manning),
			   &(stream_network_ini[i].length),
			   &(stream_network_ini[i].num_lateral_inputs));
		
	
		/* initializations */
		stream_network_ini[i].initial_flow=0.0;
		stream_network_ini[i].water_depth=0.0;
		stream_network_ini[i].reservoir.initial_storage=0.0;
		stream_network_ini[i].previous_lateral_input=0.0;
		stream_network_ini[i].previous_Qin=0.0;
		stream_network_ini[i].Qin=0.0;
		stream_network_ini[i].Qout=0.0;
		stream_network_ini[i].NO3_in=0.0;
		stream_network_ini[i].NH4_in=0.0;
		stream_network_ini[i].DON_in=0.0;
		stream_network_ini[i].DOC_in=0.0;
		stream_network_ini[i].NO3_out=0.0;
		stream_network_ini[i].NH4_out=0.0;
		stream_network_ini[i].DON_out=0.0;
		stream_network_ini[i].DOC_out=0.0;
		stream_network_ini[i].lateral_NO3=0.0;
		stream_network_ini[i].lateral_NH4=0.0;
		stream_network_ini[i].lateral_DON=0.0;
		stream_network_ini[i].lateral_DOC=0.0;
		stream_network_ini[i].sediment_in=0.0;
		stream_network_ini[i].sediment_out=0.0;
		stream_network_ini[i].lateral_sediment=0.0;
		stream_network_ini[i].POC_in=0.0; stream_network_ini[i].POC_out=0.0;
		stream_network_ini[i].PON_in=0.0; stream_network_ini[i].PON_out=0.0;
		stream_network_ini[i].lateral_POC=0.0; stream_network_ini[i].lateral_PON=0.0;
		stream_network_ini[i].lateral_POC_labile=0.0; stream_network_ini[i].lateral_PON_labile=0.0;
		stream_network_ini[i].benthic_POC=0.0; stream_network_ini[i].benthic_PON=0.0;
		stream_network_ini[i].wc_NO3=0.0; stream_network_ini[i].wc_NH4=0.0; stream_network_ini[i].wc_DON=0.0;
		stream_network_ini[i].wc_DOC=0.0; stream_network_ini[i].wc_POC=0.0; stream_network_ini[i].wc_PON=0.0;
		stream_network_ini[i].V_water=0.0;
		stream_network_ini[i].DOCr_in=0.0; stream_network_ini[i].DONr_in=0.0;
		stream_network_ini[i].DOCr_out=0.0; stream_network_ini[i].DONr_out=0.0;
		stream_network_ini[i].lateral_DOCr=0.0; stream_network_ini[i].lateral_DONr=0.0;
		stream_network_ini[i].wc_DOCr=0.0; stream_network_ini[i].wc_DONr=0.0;
		stream_network_ini[i].DOMr_dec_C=0.0; stream_network_ini[i].w_wet=stream_network_ini[i].bottom_width;
		stream_network_ini[i].lag_water=0.0;
		stream_network_ini[i].lateral_POC_sed=0.0; stream_network_ini[i].lateral_PON_sed=0.0;
		stream_network_ini[i].POC_deposit=0.0; stream_network_ini[i].POC_entrain=0.0;
		stream_network_ini[i].Frag_C=0.0; stream_network_ini[i].Frag_N=0.0;
		stream_network_ini[i].DOM_dec_C=0.0; stream_network_ini[i].N_mineral=0.0;
		stream_network_ini[i].N_immob=0.0; stream_network_ini[i].N_limit=1.0;
		stream_network_ini[i].stream_CO2=0.0; stream_network_ini[i].stream_denitrif=0.0; stream_network_ini[i].stream_nitrif=0.0;
		stream_network_ini[i].Bed_mic_C=0.0; stream_network_ini[i].Bed_N_mineral=0.0;
		stream_network_ini[i].Bed_N_immob=0.0; stream_network_ini[i].Bed_N_limit=1.0;
		stream_network_ini[i].light_surf=0.0; stream_network_ini[i].Kdown_open=0.0;
		stream_network_ini[i].alg_C=0.0; stream_network_ini[i].alg_N=0.0;
		stream_network_ini[i].alg_GPP=0.0; stream_network_ini[i].alg_N_uptake=0.0; stream_network_ini[i].alg_resp=0.0;
		stream_network_ini[i].alg_death_C=0.0; stream_network_ini[i].alg_scour_C=0.0;
		stream_network_ini[i].alg_PAR=0.0; stream_network_ini[i].alg_fL=0.0; stream_network_ini[i].alg_fN=0.0;
		/* stream temperature (-strtemp): cold start, overwritten from the state file */
		{
			struct stream_temp_defaults *tp = command_line[0].stream_temp;
			stream_network_ini[i].T_sub_mem = (tp != NULL) ? tp->T_init : 0.0;
			stream_network_ini[i].T_gw_mem = (tp != NULL) ? tp->T_gw_init : 0.0;
			stream_network_ini[i].T_mean = stream_network_ini[i].T_sub_mem;
			stream_network_ini[i].T_gw = stream_network_ini[i].T_sub = 0.0;
			stream_network_ini[i].heat_in = 0.0;
			stream_network_ini[i].T_lat = stream_network_ini[i].T_up = -9999.0;
			stream_network_ini[i].Q_lat_gw = stream_network_ini[i].Q_lat_sub = 0.0;
			stream_network_ini[i].shade = stream_network_ini[i].pai_rip = 0.0;
			stream_network_ini[i].H_sw = stream_network_ini[i].H_lw = stream_network_ini[i].H_evap = 0.0;
			stream_network_ini[i].H_sens = 0.0;
			stream_network_ini[i].temp_is_lake = 0;
			stream_network_ini[i].temp_zone = NULL;
		}
		/* bankfull discharge (m3/day): Manning on the trapezoid of the stream table */
		{
			double tw = stream_network_ini[i].top_width, bw = stream_network_ini[i].bottom_width;
			double hh = stream_network_ini[i].max_height, n = stream_network_ini[i].manning;
			double sl = (stream_network_ini[i].stream_slope > 0.0) ? stream_network_ini[i].stream_slope : 0.01;
			double A = 0.5 * (tw + bw) * hh;
			double P = bw + 2.0 * sqrt(hh * hh + 0.25 * (tw - bw) * (tw - bw));
			stream_network_ini[i].Q_bf = ((A > 0.0) && (P > 0.0) && (n > 0.0))
				? A * pow(A / P, 2.0 / 3.0) * sqrt(sl) / n * 86400.0 : 0.0;
		}
	
		/*find neighbouring hillslopes by reach_ID, one hill ID is reach_ID-1, another is reach_ID*/
		
		
		if(stream_network_ini[i].num_lateral_inputs != 0){
			stream_network_ini[i].lateral_inputs = (struct patch_object **)alloc(
				stream_network_ini[i].num_lateral_inputs * sizeof(struct patch_object *), "patch list",
			    "construct_stream_routing_topography");
			
			
			for (j=0; j< stream_network_ini[i].num_lateral_inputs; ++j) {
				fscanf(stream_file,"%d %d %d", &patchID, &zoneID, &hillID);
				stream_network_ini[i].lateral_inputs[j] = find_patch(patchID, zoneID, hillID, basin);
				if(hillID==stream_network_ini[i].reach_ID-1) neighbour_hill_count_0=1;
				if(hillID==stream_network_ini[i].reach_ID) neighbour_hill_count_1=1;
				
			}
			/* leaf litterfall into the channel: each stream-side patch of this reach sends
			   overhang x channel area / total patch area of its litterfall to the stream */
			{
				double a_patches = 0.0, a_channel, frac;
				for (j=0; j< stream_network_ini[i].num_lateral_inputs; ++j)
					if (stream_network_ini[i].lateral_inputs[j] != NULL)
						a_patches += stream_network_ini[i].lateral_inputs[j][0].area;
				a_channel = stream_network_ini[i].top_width * stream_network_ini[i].length;
				for (j=0; j< stream_network_ini[i].num_lateral_inputs; ++j) {
					struct patch_object *p = stream_network_ini[i].lateral_inputs[j];
					if ((p == NULL) || (a_patches <= 0.0)) continue;
					frac = p[0].landuse_defaults[0][0].stream_litter_overhang * a_channel / a_patches;
					frac = (frac > 1.0) ? 1.0 : frac;
					if (frac > p[0].stream_litter_frac) p[0].stream_litter_frac = frac;
				}
			}
		}
		neighbour_hill_num=neighbour_hill_count_0+neighbour_hill_count_1;
		
		stream_network_ini[i].neighbour_hill = (struct hillslope_object **)alloc(
																			 neighbour_hill_num * sizeof(struct hillslope_object *), "hillslope list",
																			 "construct_stream_routing_topography");
		if(neighbour_hill_num==2){
			stream_network_ini[i].neighbour_hill[0] = find_hillslope_in_basin(stream_network_ini[i].reach_ID-1,basin);
			stream_network_ini[i].neighbour_hill[1] = find_hillslope_in_basin(stream_network_ini[i].reach_ID,basin);
		}
		else if(neighbour_hill_count_0==1)stream_network_ini[i].neighbour_hill[0] = find_hillslope_in_basin(stream_network_ini[i].reach_ID-1,basin);
		else if(neighbour_hill_count_1==1)stream_network_ini[i].neighbour_hill[0] = find_hillslope_in_basin(stream_network_ini[i].reach_ID,basin);
		/* a reach with no hillslope IDs reach_ID-1 / reach_ID among its patches (e.g. a lake
		   part split off a reach at the reservoir edge) gets no hillslope groundwater; the list
		   is empty, so do not write into it (was an out-of-bounds write) */
        hillslope = (neighbour_hill_num > 0) ? stream_network_ini[i].neighbour_hill[0] : NULL;
        stream_network_ini[i].num_neighbour_hills=neighbour_hill_num;
		
		fscanf(stream_file,"%d",&(stream_network_ini[i].num_upstream_neighbours));
		
		if(stream_network_ini[i].num_upstream_neighbours != 0){
			stream_network_ini[i].upstream_neighbours = (int *)alloc(
																	 stream_network_ini[i].num_upstream_neighbours * sizeof(int *),"upstream_neighbours","construct_stream_routing_topography");
			
			for (j=0; j< stream_network_ini[i].num_upstream_neighbours; ++j) {
				fscanf(stream_file,"%d",&(stream_network_ini[i].upstream_neighbours[j]));
								
			}
		}
		fscanf(stream_file,"%d",&(stream_network_ini[i].num_downstream_neighbours));
			
		if(stream_network_ini[i].num_downstream_neighbours != 0){
			stream_network_ini[i].downstream_neighbours = (int *)alloc(
																	   stream_network_ini[i].num_downstream_neighbours * sizeof(int *),"upstream_neighbours","construct_stream_routing_topography");
			
			
			for (j=0; j< stream_network_ini[i].num_downstream_neighbours; ++j) {
				fscanf(stream_file,"%d",&(stream_network_ini[i].downstream_neighbours[j]));
							
			}
		}
	}
	
	// see if this fixes resource leak
	fclose(stream_file);

	/*--------------------------------------------------------------*/
	/*   code to search the outlet reach*/
	/*--------------------------------------------------------------*/
	for (i=0; i< num_reaches; ++i) {
		if(stream_network_ini[i].num_downstream_neighbours==0){
			stream_network[num_reaches-1]=stream_network_ini[i];

			break;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*   code to sort the stream_network from upstream to downstream */
	/*--------------------------------------------------------------*/
	
	m=num_reaches-2;
	for(i=num_reaches-1;i>=0;--i){
		for (j=0; j< stream_network[i].num_upstream_neighbours; ++j) {
			for(k=0; k< num_reaches; ++k){
				
				if(stream_network[i].upstream_neighbours[j]==stream_network_ini[k].reach_ID){
					stream_network[m]=stream_network_ini[k];
					m=m-1;
					break;
				}
			}
		} 
	}
		
        /*--------------------------------------------------------------*/
        /*   code to construct reservoir                                */
        /*--------------------------------------------------------------*/
        if ( command_line[0].reservoir_operation_flag == 1 ){
          if ( (reservoir_file = fopen(command_line[0].reservoir_operation_filename,"r")) == NULL ){
		        fprintf(stderr,"FATAL ERROR:  Cannot open reservoir file %s\n",
				command_line[0].reservoir_operation_filename);
		   exit(0);
	      } /*end if*/
	      fscanf(reservoir_file,"%d",&num_reservoir);
			
	  for(i=0;i<num_reservoir;i++){
	      	fscanf(reservoir_file,"%d %d %d %lf %lf",
			&reach_ID,&reservoir_ID,&flag_min_flow_storage, &min_storage, &min_outflow);
	 	for(j=0;j<12;j++){
			fscanf(reservoir_file,"%lf",&month_max_storage[j]);
							  }
	      	for(k=0;k<num_reaches;k++)
		   if(stream_network[k].reach_ID==reach_ID){
			stream_network[k].reservoir_ID=reservoir_ID;
                  	stream_network[k].reservoir.reservoir_ID=reservoir_ID;
                  	stream_network[k].reservoir.flag_min_flow_storage=flag_min_flow_storage;
                  	stream_network[k].reservoir.min_storage=min_storage*10000.0;
                  	stream_network[k].reservoir.min_outflow=min_outflow;
		  	stream_network[k].reservoir.initial_storage=min_storage*10000.0;
		 printf("%d %d %lf %lf\n",
			stream_network[k].reach_ID,stream_network[k].reservoir.reservoir_ID,
			stream_network[k].reservoir.min_storage,stream_network[k].reservoir.min_outflow);
		  	for(j=0;j<12;j++){
		      		stream_network[k].reservoir.month_max_storage[j]=month_max_storage[j]*10000.0;
		  	} /* end monthly storage assignment */
		}/*end reach search*/
	} /* end reservoir */
	// close goes here i think
	fclose(reservoir_file);

	} /* end reservoir flag */

        /*--------------------------------------------------------------*/
        /*   code to construct stream_list                              */
        /*--------------------------------------------------------------*/
		
        /*--------------------------------------------------------------*/
        /*   stream temperature: lake reaches and                       */
        /*   the zone used for met when a reach has no lateral patches  */
        /*--------------------------------------------------------------*/
        if (command_line[0].stream_temp_flag == 1) {
		int stream_temp_is_lake(int, struct stream_temp_defaults *);
		struct stream_temp_defaults *tp = command_line[0].stream_temp;
		for (i = 0; i < num_reaches; i++) {
			struct stream_network_object *r = &(stream_network[i]);
			r->temp_is_lake = stream_temp_is_lake(r->reach_ID, tp);
			r->temp_zone = NULL;
			for (j = 0; (j < r->num_lateral_inputs) && (r->temp_zone == NULL); j++)
				if (r->lateral_inputs[j] != NULL) r->temp_zone = r->lateral_inputs[j][0].zone;
			if ((r->temp_zone == NULL) && (r->num_neighbour_hills > 0) && (r->neighbour_hill[0] != NULL)
				&& (r->neighbour_hill[0][0].num_zones > 0))
				r->temp_zone = r->neighbour_hill[0][0].zones[0];
			if (r->temp_zone == NULL)
				r->temp_zone = basin[0].hillslopes[0][0].zones[0];
		}
	}

        stream_list.stream_network = stream_network;
        stream_list.bgc_flag = command_line[0].stream_bgc_flag;
        stream_list.temp_flag = command_line[0].stream_temp_flag;
        return(stream_list);
		
	} /*end construct_stream_routing_topology.c*/	
	
	


