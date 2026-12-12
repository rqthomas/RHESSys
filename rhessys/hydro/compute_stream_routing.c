/*--------------------------------------------------------------*/
/* 											*/
/*					compute_stream_routing			*/
/*											*/
/*	compute_stream_routing.c - creates a patch object				*/
/*											*/
/*	NAME										*/
/*	compute_stream_routing.c - creates a patch object				*/
/*											*/
/*	SYNOPSIS									*/
/*	struct routing_list_object compute_stream_routing( 				*/
/*							struct command_line_object command */
/*							struct stream_network_object *network)	*/
/*							int num_reaches,		*/	
/*							struct date *current_date)	*/
/*											*/
/* 											*/
/*											*/
/*	OPTIONS										*/
/*											*/
/*											*/
/*	DESCRIPTION									*/
/*											*/
/* 	computes reach scale stream routing using nonlinear kimetic wave					*/
/*											*/
/*											*/
/*											*/
/*	PROGRAMMER NOTES								*/
/*    code was developed from */
/* 	*/
/*		Applied Hydrology . */
/* Chou, V.T.; Maidment, D.R.; Mays, L.W. Applied Hydrology; McGraw-Hill: New York, NY, USA, 1988 */
/* p283-285, p294-300									*/
/*			                                   */
/*--------------------------------------------------------------*/
#include <stdio.h>
#include "rhessys.h"
#include <math.h>








double  compute_stream_routing(struct command_line_object *command_line,
						 struct stream_network_object *stream_network,
						 int  num_reaches,
						 struct	date	current_date,
						 double T_air)
{
	void compute_stream_bgc(struct stream_network_object *, double, double, double, double, double, double,
		double, double, double, double, double, double, double, struct stream_bgc_defaults *);
	double flab;   /* share of the lateral DOC/DON load entering the labile pool (rest refractory) */
	int stream_bgc_is_lake(int, struct stream_bgc_defaults *);
	void compute_stream_temperature(struct stream_network_object *, struct stream_temp_input *,
		struct stream_temp_defaults *);
	int bgc_here;
	double T_bgc;
	static int rip_year = 0;
	static double rip_yr = 0.0, rip_in_yr = 0.0;   /* -demog_ripdenit yearly totals, kg N */
	/*--------------------------------------------------------------*/
	/*	Local function definition.				*/
	/*--------------------------------------------------------------*/
	
    double nonlinear_kimetic_wave(
                        double ,
                        double , 
                        double ,
			            double ,
			            double ,
                        double , 
                        double );
	double reservoir_operation(struct reservoir_object *,
                                  double ,
                                  double ,
                                  struct date);
	/*--------------------------------------------------------------*/
	/*	Local variable definition.				*/
	/*--------------------------------------------------------------*/

	int i;
	int j;
	int k;
    int downstream_neighbour;
    double alfa;
    double tangent;
    double stagelow;
    double manning_new;
    double dt;
    double xarea;
    double lateral_input_flow,streamflow;
	double Qout,Qin,previous_lateral_input,length,initial_flow,sum;
	double lateral_NO3, lateral_NH4, lateral_DON, lateral_DOC;
	double lateral_sediment;
	double lateral_POC, lateral_PON, lateral_POC_labile, lateral_PON_labile;
	double lateral_POC_sed, lateral_PON_sed;
	/* stream temperature (-strtemp): lateral flows by pathway, met and riparian canopy */
	struct stream_temp_input tin;
	double t_area, t_cov, t_h, t_k, a, vol;
	struct zone_object *zone;
	struct canopy_strata_object *strata;
	int s;
	

	struct patch_object *patch;
	struct hillslope_object *hillslope;

	/*--------------------------------------------------------------*/
	/* route water from top to bottom				*/
	/*--------------------------------------------------------------*/

	dt=86400.0;
	streamflow=0.0;
	sum=0.0;
	if ((command_line[0].demog_ripdenit > 0.0) && (rip_year != (int) current_date.year)) {
		if (rip_year > 0)
			fprintf(stderr, "riparian NO3 sink %d: %.4g kg N denitrified of %.4g kg N lateral NO3 entering reaches (-demog_ripdenit)\n",
				rip_year, rip_yr, rip_in_yr);
		rip_year = (int) current_date.year; rip_yr = 0.0; rip_in_yr = 0.0;
	}

	for (i = 0; i < num_reaches; i++) {
	/* calculate total lateral input from patches */
	   lateral_input_flow = 0.0;
		lateral_NO3 = 0.0;
		lateral_NH4 = 0.0;
		lateral_DON = 0.0;
		lateral_DOC = 0.0;
		lateral_sediment = 0.0;
		lateral_POC = 0.0; lateral_PON = 0.0; lateral_POC_labile = 0.0; lateral_PON_labile = 0.0;
		lateral_POC_sed = 0.0; lateral_PON_sed = 0.0;
		if (command_line[0].stream_temp_flag == 1) {
			tin.Q_gw = tin.Q_sub = 0.0;
			tin.tavg = tin.tdew = tin.Kdown = tin.Ldown = tin.wind = tin.z = 0.0;
			tin.pai = 0.0;
			t_area = t_cov = t_h = t_k = 0.0;
		}
		Qout=0.0;
		Qin=0.0;
		previous_lateral_input=0.0;
		length=0.0;
		initial_flow=0.0;
		/* guard: ensure length > 0 before dividing by it below */
		if(stream_network[i].length <= 0) stream_network[i].length = 1.0;
	   for (j=0; j <stream_network[i].num_lateral_inputs; j++) {
	            patch=stream_network[i].lateral_inputs[j];
			/* Accept all patches explicitly listed as lateral inputs in the stream
			   network table.  When the subsurface flow table (-r) is used, only
			   STREAM-drainage patches carry non-zero streamflow so LAND patches
			   contribute nothing.  When topmodel routing is used (no -r flag) all
			   patches have streamflow set to their return_flow by top_model(), so
			   the drainage_type guard would incorrectly exclude every patch and
			   produce Qout = 0 for every reach. */
	      		lateral_input_flow += (patch[0].streamflow)*patch[0].area/dt/(stream_network[i].length); //unit:m2/s
			   sum+= (patch[0].streamflow)*patch[0].area;
			   if (command_line[0].grow_flag > 0) {
				   lateral_NO3 += patch[0].streamflow_NO3 * patch[0].area; /* kg N/day */
				   lateral_NH4 += patch[0].streamflow_NH4 * patch[0].area;
				   lateral_DON += patch[0].streamflow_DON * patch[0].area;
				   lateral_DOC += patch[0].streamflow_DOC * patch[0].area;
			   }
			   lateral_sediment += patch[0].streamflow_sediment * patch[0].area; /* kg/day */
			   lateral_POC += patch[0].streamflow_POC * patch[0].area;          /* kg C/day, leaf litter */
			   lateral_PON += patch[0].streamflow_PON * patch[0].area;
			   lateral_POC_labile += patch[0].streamflow_POC_labile * patch[0].area;
			   lateral_PON_labile += patch[0].streamflow_PON_labile * patch[0].area;
			   lateral_POC_sed += patch[0].streamflow_sedC * patch[0].area;      /* eroded soil organic matter */
			   lateral_PON_sed += patch[0].streamflow_sedN * patch[0].area;
			   if (command_line[0].stream_temp_flag == 1) {
				   /* patch streamflow (subsurface and return flow), m3/day */
				   zone = patch[0].zone;
				   a = patch[0].area;
				   vol = patch[0].streamflow * a;
				   if (vol > 0.0) tin.Q_sub += vol;
				   /* met and canopy of the stream-side patches, area-weighted */
				   t_area += a;
				   tin.tavg += a * zone[0].metv.tavg;
				   tin.tdew += a * zone[0].tdewpoint;
				   tin.Kdown += a * (zone[0].Kdown_direct + zone[0].Kdown_diffuse);
				   tin.Ldown += a * zone[0].Ldown;
				   tin.wind += a * zone[0].wind;
				   tin.z += a * zone[0].z;
				   for (s = 0; s < patch[0].num_canopy_strata; s++) {
					   strata = patch[0].canopy_strata[s];
					   if (strata[0].defaults[0][0].epc.veg_type == NON_VEG) continue;
					   tin.pai += a * strata[0].cover_fraction * strata[0].epv.proj_pai;
					   t_cov += a * strata[0].cover_fraction;
					   t_h += a * strata[0].cover_fraction * strata[0].epv.height;
					   t_k += a * strata[0].cover_fraction * strata[0].defaults[0][0].epc.ext_coef;
				   }
			   }


	}

	/* Route hillslope GW base_flow through the kinematic wave stream network.
	   hillslope[0].base_flow holds gw.Qout (deep groundwater discharge) when
	   routing_flag==1. Without this, GW appears in basin.daily$streamflow but
	   is invisible to stream routing - the two outputs become disconnected.
	   Route associated nutrient loads (kgN/m2/day × m2 = kg/day). */
		for (j=0; j <stream_network[i].num_neighbour_hills; j++) {
			hillslope=stream_network[i].neighbour_hill[j];
			lateral_input_flow += (hillslope[0].base_flow)*hillslope[0].area/dt/(stream_network[i].length); //unit:m2/s
			sum+= (hillslope[0].base_flow)*hillslope[0].area;
			if ((command_line[0].stream_temp_flag == 1) && (hillslope[0].base_flow > 0.0))
				tin.Q_gw += hillslope[0].base_flow * hillslope[0].area;   /* m3/day */
			if (command_line[0].grow_flag > 0) {
				lateral_NO3 += hillslope[0].streamflow_NO3 * hillslope[0].area; /* kg N/day */
				lateral_NH4 += hillslope[0].streamflow_NH4 * hillslope[0].area;
				lateral_DON += hillslope[0].streamflow_DON * hillslope[0].area;
				lateral_DOC += hillslope[0].streamflow_DOC * hillslope[0].area;
			}
		}
          
		/* -demog_ripdenit: riparian / hyporheic NO3 sink at channel entry - a share of today's lateral NO3
		   (patches + hillslope groundwater) is denitrified before it enters the reach; N that has already left
		   the soil, so no effect on plant uptake. Booked in rip_denitrif (kg N/day) and the yearly log line. */
		stream_network[i].rip_denitrif = 0.0;
		if ((command_line[0].demog_ripdenit > 0.0) && (command_line[0].grow_flag > 0) && (lateral_NO3 > 0.0)) {
			stream_network[i].rip_denitrif = command_line[0].demog_ripdenit * lateral_NO3;
			lateral_NO3 -= stream_network[i].rip_denitrif;
			rip_yr += stream_network[i].rip_denitrif;
			rip_in_yr += lateral_NO3 + stream_network[i].rip_denitrif;
		}
	   /*calulate alfa from manning conductivity, wetperimeter, and streamslope*/
           if(stream_network[i].stream_slope <=0 ) stream_network[i].stream_slope=0.01;
	   alfa = pow(stream_network[i].manning*pow(stream_network[i].bottom_width,(2.0/3.0))*pow((1/stream_network[i].stream_slope),0.5),0.6);
	   /* Manning: A = (n P^(2/3) Q / S^(1/2))^0.6, so alfa = (n P^(2/3) S^(-1/2))^0.6; the exponent on
	      1/slope was -0.5 (= slope^+0.5) since 2012, making channel areas ~slope^0.6 too small (fixed 2026-10-08) */
	   tangent = (stream_network[i].top_width-stream_network[i].bottom_width)/(2*stream_network[i].max_height);
	   if(tangent <= 0.0) tangent=0.0001;
	   alfa = alfa*pow((1+2*sqrt(1+tangent*tangent)*stream_network[i].water_depth/stream_network[i].bottom_width),0.4);
        

	    /*consider variation of manning N when water level rise*/
	   stagelow = 0.5;
	   if(stream_network[i].water_depth > stagelow*stream_network[i].max_height) 
	       manning_new = stream_network[i].manning*2.3;
	   else
	       manning_new = stream_network[i].manning;
		alfa = alfa*pow((manning_new/stream_network[i].manning),0.6);
            
          
        /*calulate stream flow by using nonlinear kimetic wave */
		Qin=stream_network[i].Qin;
		initial_flow=stream_network[i].initial_flow;
		previous_lateral_input=stream_network[i].previous_lateral_input;
		length=stream_network[i].length;
		Qout=nonlinear_kimetic_wave(alfa,Qin,initial_flow,lateral_input_flow,previous_lateral_input,length,dt);
        	stream_network[i].Qout=Qout; 
		

		/*calulate water depth for next time step */
		xarea=alfa*pow(stream_network[i].Qin,0.6);
		stream_network[i].water_depth=(-stream_network[i].bottom_width+sqrt(fabs(stream_network[i].bottom_width*stream_network[i].bottom_width+4*tangent*xarea)))/(2*tangent);
        	
		
		/*If there is a reservoir in this reach, do reservoir operation */
	
		if(stream_network[i].reservoir_ID!=0){
			   stream_network[i].Qout=reservoir_operation(&(stream_network[i].reservoir),stream_network[i].Qout,dt,current_date);
			 
					}

		/* water taken in but not yet released by the daily kinematic wave (m3): on rising limbs outflow lags
		   inflow + lateral input. It is part of the reach solute store volume below, so solutes leave with the
		   water rather than the same day (2026-11-06; before, the store was alfa Q^0.6 L only and solutes
		   overshot the input concentrations on rising limbs) */
		stream_network[i].lag_water += (Qin + lateral_input_flow * length - stream_network[i].Qout) * dt;
		if (stream_network[i].lag_water < 0.0) stream_network[i].lag_water = 0.0;

		/*calulate initial flow and previous lateral input for next time step */
		stream_network[i].initial_flow=Qout;
		stream_network[i].previous_lateral_input=lateral_input_flow;
		stream_network[i].previous_Qin=Qin;
		stream_network[i].Qin=0.0;

		/* stream temperature (-strtemp) */
		if (command_line[0].stream_temp_flag == 1) {
			if (t_area > 0.0) {
				tin.tavg /= t_area; tin.tdew /= t_area; tin.Kdown /= t_area; tin.Ldown /= t_area;
				tin.wind /= t_area; tin.z /= t_area; tin.pai /= t_area;
			}
			else {
				/* no stream-side patches (e.g. a lake part of a reach): met of
				   the reach's fallback zone, no canopy */
				zone = stream_network[i].temp_zone;
				tin.tavg = zone[0].metv.tavg; tin.tdew = zone[0].tdewpoint;
				tin.Kdown = zone[0].Kdown_direct + zone[0].Kdown_diffuse;
				tin.Ldown = zone[0].Ldown; tin.wind = zone[0].wind; tin.z = zone[0].z;
				tin.pai = 0.0;
			}
			tin.h_can = (t_cov > 0.0) ? t_h / t_cov : 0.0;
			tin.k_ext = (t_cov > 0.0) ? t_k / t_cov : 0.5;
			tin.Q_up = Qin * 86400.0;
			tin.heat_up = stream_network[i].heat_in;
			tin.A_x = alfa * pow(max(stream_network[i].Qout, 0.0), 0.6);
			tin.tangent = tangent;
			compute_stream_temperature(&(stream_network[i]), &tin, command_line[0].stream_temp);
			stream_network[i].heat_in = 0.0;
		}

		/* compute reach nutrient outlet load and reset inbox for next timestep;
		   reaches listed as inside a lake/reservoir pass loads through */
		bgc_here = (command_line[0].stream_bgc_flag == 1)
			&& !stream_bgc_is_lake(stream_network[i].reach_ID, command_line[0].stream_bgc);
		flab = (command_line[0].stream_bgc != NULL) ? command_line[0].stream_bgc->lat_DOM_labile_frac : 1.0;
		if (bgc_here && (command_line[0].grow_flag > 0)) {
			static int alg_warned = 0;
			if (!alg_warned && (command_line[0].stream_bgc->alg_Pmax > 0.0) && (command_line[0].stream_temp_flag != 1)) {
				fprintf(stderr, "WARNING: stream_alg_Pmax > 0 needs -strtemp for light at the stream; without it the algae get no light\n");
				alg_warned = 1;
			}
			/* water temperature for processing: -strtemp, else from air temperature */
			if (command_line[0].stream_temp_flag == 1) T_bgc = stream_network[i].T_mean;
			else {
				T_bgc = T_air * 0.72 + 2.99;
				if (T_bgc < 0.0) T_bgc = 0.0;
			}
			/* in-stream storage and processing: sets NO3/NH4/DON/DOC/POC/PON_out */
			compute_stream_bgc(&(stream_network[i]),
				stream_network[i].NO3_in + lateral_NO3, stream_network[i].NH4_in + lateral_NH4,
				stream_network[i].DON_in + flab * lateral_DON, stream_network[i].DOC_in + flab * lateral_DOC,
				stream_network[i].DONr_in + (1.0 - flab) * lateral_DON, stream_network[i].DOCr_in + (1.0 - flab) * lateral_DOC,
				stream_network[i].POC_in + lateral_POC_sed, stream_network[i].PON_in + lateral_PON_sed, lateral_POC, lateral_PON,
				stream_network[i].Qout * 86400.0,
				alfa * pow(max(stream_network[i].Qout, 0.0), 0.6) * stream_network[i].length
					+ stream_network[i].lag_water,   /* reach water volume incl. kinematic-wave lag water, m3 */
				T_bgc, command_line[0].stream_bgc);
			stream_network[i].lateral_NO3 = lateral_NO3;
			stream_network[i].lateral_NH4 = lateral_NH4;
			stream_network[i].lateral_DON = lateral_DON;
			stream_network[i].lateral_DOC = lateral_DOC;
			stream_network[i].lateral_DOCr = (1.0 - flab) * lateral_DOC;
			stream_network[i].lateral_DONr = (1.0 - flab) * lateral_DON;
			stream_network[i].NO3_in = 0.0;
			stream_network[i].NH4_in = 0.0;
			stream_network[i].DON_in = 0.0;
			stream_network[i].DOC_in = 0.0;
			stream_network[i].DOCr_in = 0.0;
			stream_network[i].DONr_in = 0.0;
		}
		else if (command_line[0].grow_flag > 0) {
			/* pass-through (no -strbgc, or a reach inside the lake): the lateral load is still split into
			   the labile (DOC/DON_out) and refractory (DOCr/DONr_out) pools */
			stream_network[i].NO3_out = stream_network[i].NO3_in + lateral_NO3;
			stream_network[i].NH4_out = stream_network[i].NH4_in + lateral_NH4;
			stream_network[i].DON_out = stream_network[i].DON_in + flab * lateral_DON;
			stream_network[i].DOC_out = stream_network[i].DOC_in + flab * lateral_DOC;
			stream_network[i].DONr_out = stream_network[i].DONr_in + (1.0 - flab) * lateral_DON;
			stream_network[i].DOCr_out = stream_network[i].DOCr_in + (1.0 - flab) * lateral_DOC;
			stream_network[i].lateral_DOCr = (1.0 - flab) * lateral_DOC;
			stream_network[i].lateral_DONr = (1.0 - flab) * lateral_DON;
			stream_network[i].DOCr_in = 0.0;
			stream_network[i].DONr_in = 0.0;
			stream_network[i].lateral_NO3 = lateral_NO3;
			stream_network[i].lateral_NH4 = lateral_NH4;
			stream_network[i].lateral_DON = lateral_DON;
			stream_network[i].lateral_DOC = lateral_DOC;
			stream_network[i].NO3_in = 0.0;
			stream_network[i].NH4_in = 0.0;
			stream_network[i].DON_in = 0.0;
			stream_network[i].DOC_in = 0.0;
		}
		/* sediment: simple conservative pass-through */
		stream_network[i].sediment_out = stream_network[i].sediment_in + lateral_sediment;
		stream_network[i].lateral_sediment = lateral_sediment;
		stream_network[i].sediment_in  = 0.0;
		/* leaf litter POC/PON: conservative pass-through, like sediment */
		if (!bgc_here || (command_line[0].grow_flag <= 0)) {
			stream_network[i].POC_out = stream_network[i].POC_in + lateral_POC + lateral_POC_sed;
			stream_network[i].PON_out = stream_network[i].PON_in + lateral_PON + lateral_PON_sed;
		}
		stream_network[i].lateral_POC_sed = lateral_POC_sed;
		stream_network[i].lateral_PON_sed = lateral_PON_sed;
		stream_network[i].lateral_POC = lateral_POC + lateral_POC_sed;   /* total lateral POC: leaf litter + eroded */
		stream_network[i].lateral_PON = lateral_PON + lateral_PON_sed;
		stream_network[i].lateral_POC_labile = lateral_POC_labile;
		stream_network[i].lateral_PON_labile = lateral_PON_labile;
		stream_network[i].POC_in = 0.0;
		stream_network[i].PON_in = 0.0;
		
        /*calulate income flow  for downstream neighbours */
	     for (j=0; j< stream_network[i].num_downstream_neighbours; j++) {
			 downstream_neighbour=stream_network[i].downstream_neighbours[j];
                            for(k=i;k<num_reaches;k++)
                               if(stream_network[k].reach_ID == downstream_neighbour){
                                    stream_network[k].Qin += Qout/stream_network[i].num_downstream_neighbours;
					if (command_line[0].stream_temp_flag == 1)
						stream_network[k].heat_in += Qout * 86400.0 * stream_network[i].T_mean
							/ stream_network[i].num_downstream_neighbours;
					if (command_line[0].grow_flag > 0) {
						stream_network[k].NO3_in += stream_network[i].NO3_out / stream_network[i].num_downstream_neighbours;
						stream_network[k].NH4_in += stream_network[i].NH4_out / stream_network[i].num_downstream_neighbours;
						stream_network[k].DON_in += stream_network[i].DON_out / stream_network[i].num_downstream_neighbours;
						stream_network[k].DOC_in += stream_network[i].DOC_out / stream_network[i].num_downstream_neighbours;
						stream_network[k].DONr_in += stream_network[i].DONr_out / stream_network[i].num_downstream_neighbours;
						stream_network[k].DOCr_in += stream_network[i].DOCr_out / stream_network[i].num_downstream_neighbours;
					}
					stream_network[k].sediment_in += stream_network[i].sediment_out / stream_network[i].num_downstream_neighbours;
					stream_network[k].POC_in += stream_network[i].POC_out / stream_network[i].num_downstream_neighbours;
					stream_network[k].PON_in += stream_network[i].PON_out / stream_network[i].num_downstream_neighbours;
					break;			
	}	
	}

	}


 
    	streamflow=stream_network[num_reaches-1].Qout;
	return(streamflow);

} /*end compute_stream_routing.c*/


double nonlinear_kimetic_wave(double alfa,double Qin,double initial_flow,double lateral_input,double previous_lateral_input,double dx,double dt)
{
	/*--------------------------------------------------------------*/
	/*	Local function definition.				*/
	/*--------------------------------------------------------------*/

	/*--------------------------------------------------------------*/
	/*	Local variable definition.				*/
	/*--------------------------------------------------------------*/
	
	int mlm;
	int k;
	int ilm;
	double beta,Qout;
	double epsi0;
	double qk;
	double qk1;
	double up;
	double down;
	double c;
	double epsi;
	double f1;
	double fk;
	double alam;
	double f;


    /*--------------------------------------------------------------*/
	/*INITIAL ESTIMATE OF QT BY LINEAR KINEMATIC SCHEME*/
    /*--------------------------------------------------------------*/
        beta=0.6;
	epsi0=0.001;
	mlm=5; 
	k = 0;
	 if(Qin <= 4.5e-308 && initial_flow <= 4.5e-308)
		 qk=0.5*(lateral_input+previous_lateral_input)*dx;
	 else
	 {up=(dt/dx)*Qin+alfa*beta*initial_flow*pow((0.5*(Qin+initial_flow)),(beta-1))+dt*0.5*(lateral_input+previous_lateral_input);
		 down=(dt/dx)+alfa*beta*pow((0.5*(Qin+initial_flow)),(beta-1));
		 qk=up/down;
    
	 }
	 if(qk<0){
		 Qout=0;
	         return(Qout);}
    /*--------------------------------------------------------------*/
	/*Downhill Newton method*/
    /*--------------------------------------------------------------*/
	 c=(dt/dx)*Qin+alfa*pow(initial_flow,beta)+dt*0.5*(lateral_input+previous_lateral_input);
	
         epsi=0.00001*c;
	 do{
		 fk=(dt/dx)*qk+alfa*pow(qk,beta)-c;
	 f1=(dt/dx)+alfa*beta*pow(qk,(beta-1));
	 qk1=qk-fk/f1;
	 k=k+1;
       
	 if(qk1<=0)
		 qk1=qk*0.00000001;

	 for(ilm=1;ilm<=mlm;ilm++){
		 alam=1.0/pow(2.0,(ilm-1));
		 Qout=alam*qk1+(1-alam)*qk;
		 f=(dt/dx)*Qout+alfa*pow(Qout,beta)-c;
        
		 if(fabs(f)<=epsi || fabs(f)<=epsi0)
                    goto _jumpout;
		 if(fabs(f)<fabs(fk))
			 break;
	 }
	 qk=Qout;
	 if(k>25)
		 break;}while(fabs(f)>epsi);
         _jumpout:
         return(Qout);


}

	
	double reservoir_operation(struct reservoir_object *current_reservoir,double inflow,double dt,struct date current_date)
{
	/*--------------------------------------------------------------*/
	/*	Local function definition.				*/
	/*--------------------------------------------------------------*/

	/*--------------------------------------------------------------*/
	/*	Local variable definition.				*/
	/*--------------------------------------------------------------*/
	
	
	double storage;
	double outflow;

	/* change inflow to m3/day from m3/s */
	inflow = inflow*dt;

	storage=current_reservoir->initial_storage;
	outflow=current_reservoir->min_outflow;
	storage=current_reservoir->initial_storage+inflow-outflow;

	/* check to see if maximum storage has been exceeded */	
        if(storage > current_reservoir->month_max_storage[current_date.month-1]){
            outflow=outflow+(storage-current_reservoir->month_max_storage[current_date.month-1]);
	    storage=current_reservoir->month_max_storage[current_date.month-1];
	}

	/* check to see if minimum storage not reached */
	if(storage < current_reservoir->min_storage){
		/*min_flow has higher priority*/
		if(current_reservoir->flag_min_flow_storage==0 && storage<0)
		{
			outflow=min(current_reservoir->initial_storage+inflow, current_reservoir->min_outflow);
			storage= current_reservoir->initial_storage+inflow-outflow;
		}
		 /*min_storage has higher priority*/
		if(current_reservoir->flag_min_flow_storage!=0) {
			storage= min(current_reservoir->min_storage, current_reservoir->initial_storage+inflow);
			outflow = (current_reservoir->initial_storage-storage) + inflow;
		}
		
	}
	current_reservoir->initial_storage=storage;

	/* change outflow to m3/s */	
	outflow = outflow/dt;

	return(outflow);


	 }