/*--------------------------------------------------------------*/
/* 																*/
/*					construct_command_line						*/
/*																*/
/*	construct_command_line.c - creates command line object		*/
/*																*/
/*	NAME														*/
/*	construct_command_line.c - creates command line object		*/
/*																*/
/*	SYNOPSIS													*/
/*	struct	command_line_object	*construct_command_line(		*/
/*								argc, argv, command_line)		*/
/*																*/
/*	OPTIONS														*/
/*																*/
/*	DESCRIPTION													*/
/*																*/
/*	Creates a command_line object which consists of flags		*/
/*	entered on the command line during execution of rhessys.	*/
/*	Some error checking is performed but error checking must	*/
/*	wait until the world object has been specified.				*/
/*																*/
/*	PROGRAMMER NOTES											*/
/*																*/
/*	Original code, January 15, 1996.							*/
/*	valid_option to be written still - determines if the next	*/
/*			arguement is a valid option.						*/
/*	added routing option - May 7, 1997, C.Tague					*/
/*																*/
/*																*/
/*	Sep 1997	RAF												*/
/*	Removed extended output option flag as all output is		*/
/*	now of a single format specified by output routines.		*/
/*								*/
/*	Sept 1998	C.Tague					*/
/* 	added comma separated output option			*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "rhessys.h"
struct stream_bgc_defaults *construct_stream_bgc_defaults(char *);
struct stream_temp_defaults *construct_stream_temp_defaults(char *);
struct	command_line_object	*construct_command_line(
													int main_argc,
													char **main_argv)
{
	/*--------------------------------------------------------------*/
	/*	Local function definition.									*/
	/*--------------------------------------------------------------*/
	int	valid_option( char * );
	void	*alloc( size_t, char *, char * );
	void	output_template_structure();
	
	/*--------------------------------------------------------------*/
	/*	Local variable definition.									*/
	/*--------------------------------------------------------------*/
	int		i;
	struct	command_line_object	*command_line;
	
	/*--------------------------------------------------------------*/
	/*	Allocate a command line object.								*/
	/*--------------------------------------------------------------*/
	command_line = (struct command_line_object *)
		alloc(1 * sizeof(struct command_line_object),
		"command_line","construct_command_line");
	
	/*--------------------------------------------------------------*/
	/*	Initialize the options as null				*/
	/*--------------------------------------------------------------*/
	command_line[0].gridded_ascii_flag = 0;
	command_line[0].gridded_netcdf_flag = 0;
	command_line[0].grow_flag = 0;	
	command_line[0].std_scale = 0;
	command_line[0].stdev_flag = 0;
	command_line[0].road_flag = 1;
	command_line[0].prefix_flag = 0;
	command_line[0].verbose_flag = 0;
	command_line[0].routing_flag = 0;
	command_line[0].surface_routing_flag = 0;
	command_line[0].stream_routing_flag = 0;
	command_line[0].stream_bgc_flag = 0;
	command_line[0].stream_bgc = NULL;
	command_line[0].stream_temp_flag = 0;
	command_line[0].stream_temp = NULL;
	command_line[0].spinmode_flag = 0;
	command_line[0].spin_active = 0;
	command_line[0].spin_ndep_mult = 1.0;
	command_line[0].spin_years = 0.0;
	command_line[0].spin_end_julday = 0;
	command_line[0].reservoir_operation_flag = 0;
	command_line[0].clim_repeat_flag = 0;
	command_line[0].dclim_flag = 0;
	command_line[0].ddn_routing_flag = 0;
	command_line[0].tec_flag = 0;
	command_line[0].world_flag = 0;
	command_line[0].world_header_flag = 0;
	command_line[0].start_flag = 0;
	command_line[0].end_flag = 0;
	command_line[0].sen_flag = 0;
	command_line[0].vsen_flag = 0;
	command_line[0].vsen_alt_flag = 0;
	command_line[0].precip_scale_flag = 0;
	command_line[0].snow_scale_flag = 0;
	command_line[0].noredist_flag = 0;
	command_line[0].surface_energy_flag = 0;
	command_line[0].firespread_flag = 0;
	command_line[0].salience_flag = 0;
	command_line[0].vegspinup_flag = 0;
	command_line[0].demog_flag = 0;
	command_line[0].fates_paramfile[0] = '\0';
	command_line[0].fates_invfile[0] = '\0';
	command_line[0].demog_restart = 0;
	command_line[0].fates_mgmtfile[0] = '\0';
	command_line[0].demog_nneed = 0;
	command_line[0].demog_ncomp = 1.0;
	command_line[0].demog_ncomp_need = 0.0;
	command_line[0].demog_mic_rf = 1.0;
	command_line[0].demog_mic_first = 0;
	command_line[0].demog_nit_k = -1.0;
	command_line[0].demog_ad_f3 = 1.0;
	command_line[0].demog_ad_f4 = 1.0;
	command_line[0].demog_dh_mult = 1.0;
	command_line[0].demog_ripdenit = 0.0;
	command_line[0].demog_dh_s0 = 0.9;
	command_line[0].demog_dh_s1 = 1.0;
	command_line[0].demog_nstore_reg = 0;
	command_line[0].demog_ncap = 0;
	command_line[0].demog_nsplit = 0;
	command_line[0].demog_ncap_mult = 1.0;
	command_line[0].demog_medlyn = 0;
	command_line[0].demog_wetcanopy = 0;
	command_line[0].demog_rootcap = 0;
	command_line[0].demog_nprod = 0;
	command_line[0].demog_nlegacy = 0;
	command_line[0].demog_rootdyn = 0;
	command_line[0].soilE_litter = 0;
	command_line[0].demog_diurnal = 1;
	command_line[0].demog_trs = 0;
	command_line[0].demog_coage = 0;
	command_line[0].demog_dayl = 0;
	command_line[0].demog_disperse = 0;
	command_line[0].demog_disperse_cell = 0.0;
	command_line[0].demog_l2fr_max = -1.0;
	command_line[0].demog_min_n = -1.0;
	command_line[0].demog_nvcmax = -1.0;
	command_line[0].demog_nmine_cost = -1.0;
	command_line[0].demog_nforage_cost = -1.0;
	command_line[0].demog_nforage_mask = 0;
	command_line[0].demog_nfun_k[0] = -1.0;
	command_line[0].demog_nfun_k[1] = command_line[0].demog_nfun_k[2] = command_line[0].demog_nfun_k[3] = 0.0;
	command_line[0].demog_nfun_charge = 0;
	command_line[0].demog_nfun_mask = 0;
	command_line[0].demog_mdist_frac = -1.0;
	command_line[0].demog_browse_rate = 0.0;
	command_line[0].demog_browse_height = 0.0;
	command_line[0].demog_browse_mask = 0;
	command_line[0].demog_supp_gcrit = 0.0;
	command_line[0].demog_supp_dbhmax = 0.0;
	command_line[0].demog_supp_npft = 0;
	command_line[0].demog_supp_minlayer = 1;
	command_line[0].demog_mdist_n = 0;
	command_line[0].demog_nmine_rate = 0.0;
	command_line[0].demog_nmine_mask = 0;
	command_line[0].demog_wood_resp = 0.0;
	command_line[0].demog_litter_direct = 0;
	command_line[0].vgsen_flag = 0;
	command_line[0].FillSpill_flag=0;	
	command_line[0].evap_use_longwave_flag = 0;
	command_line[0].veg_sen1 = 1.0;
	command_line[0].veg_sen2 = 1.0;
	command_line[0].veg_sen3 = 1.0;
	command_line[0].vmort_flag = 1;
	command_line[0].version_flag = 0;
	command_line[0].vsen[M] = 1.0;
	command_line[0].vsen[K] = 1.0;
	command_line[0].sen[M] = 1.0;
	command_line[0].sen[K] = 1.0;
	command_line[0].sen[SOIL_DEPTH] = 1.0;
	command_line[0].prev_flag = 0;
	command_line[0].gw_flag = 1;
	command_line[0].gwtoriparian_flag = 0;
	command_line[0].tchange_flag = 0;
	command_line[0].tmax_add = 0.0;
	command_line[0].tmin_add = 0.0;

	command_line[0].output_filter_flag = false;
	command_line[0].output_filter_filename = NULL;
	command_line[0].output_filter = NULL;
	command_line[0].output_filter_zone_accum_monthly = false;
	command_line[0].output_filter_zone_accum_yearly = false;
	command_line[0].output_filter_patch_accum_monthly = false;
	command_line[0].output_filter_patch_accum_yearly = false;
	command_line[0].output_filter_strata_accum_monthly = false;
	command_line[0].output_filter_strata_accum_yearly = false;

	command_line[0].output_prefix = NULL;
	command_line[0].output_flags.yearly = 0;
	command_line[0].output_flags.monthly = 0;
	command_line[0].output_flags.daily = 0;
	command_line[0].output_flags.hourly = 0;
	command_line[0].legacy_output_flag = false;
	command_line[0].stro = NULL;
	command_line[0].b = NULL;
	command_line[0].h = NULL;
	command_line[0].z = NULL;
	command_line[0].p = NULL;
	command_line[0].c = NULL;
	command_line[0].f = NULL;
	command_line[0].tmp_value = 1.0;
	command_line[0].thresholds[SATDEF] = 0.0;
	command_line[0].thresholds[STREAMFLOW] = 0.0;
	command_line[0].snow_scale_tol = 999999999;
	command_line[0].multiscale_flag = 1;
	command_line[0].cpool_mort_fract = 0;
	command_line[0].sat_to_gw_coeff_mult = 1;
	command_line[0].gw_loss_coeff_mult = 1;
	command_line[0].parallel_flag = 0;
	
	/*-------------------------------------------------*/
	/* Loop through each arguement in the command line.*/
	/*-------------------------------------------------*/
	i = 1;
	while  ( i < main_argc){
		/*------------------------------------------*/
		/* Check for the print version flag         */
		/*------------------------------------------*/
		if ( strcmp(main_argv[i], "-version") == 0) {
			command_line[0].version_flag = 1;
			++i;
		}
		/*------------------------------------------*/
		/*	Check if the verbose flag is next.  */
		/*------------------------------------------*/
		if ( i< main_argc ){
			if ( strcmp(main_argv[i],"-v") == 0 ){
				/*-----------------------------------------------*/
				/*			Check if "-v" was the last agruement.   */
				/*-----------------------------------------------*/
				i++;
				if ( i == main_argc ){
					/*------------------------------------------*/
					/* assume we want verbose level 1			  */
					/*------------------------------------------*/
					command_line[0].verbose_flag= 1;
				}
				else if ( valid_option(main_argv[i]) == 1 ){
					/*----------------------------------------------*/
					/*	check if the next arguement is an option.		*/
					/*----------------------------------------------*/
					command_line[0].verbose_flag= 1;
				}
				else{
					/*-------------------------------------------------*/
					/*	read in the value of the verbose level.			*/
					/*-------------------------------------------------*/
					command_line[0].verbose_flag = (int)atoi(main_argv[i]);
					i++;
				}/*end if*/
			}/*end if*/
			/*------------------------------------------*/
			/* output_template file - this will terminate RHESSys RUN */
			/*------------------------------------------*/
			else if (strcmp(main_argv[i],"-template") == 0) {
				printf("\n Outputting template file structure and Exiting\n");
				output_template_structure();
				exit(EXIT_FAILURE);
			}
			/*------------------------------------------*/
			/*Check if the no redistribution flag is next.           */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-noredist") == 0 ){
				printf("\n Running with no lateral redistribution - water balance not maintained ");
				command_line[0].noredist_flag = 1;
				i++;
			}
			/*------------------------------------------*/
			/*Check if the variable mortality flag is next.           */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-vmort_off") == 0 ){
				command_line[0].vmort_flag = 0;
				i++;
			}
			/*------------------------------------------*/
			/*Check if the distributed climate flag is next.           */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-climrepeat") == 0 ){
				command_line[0].clim_repeat_flag = 1;
				i++;
			}
			/*------------------------------------------*/
			/*Check if the distributed climate flag is next.           */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-dclim") == 0 ){
				command_line[0].dclim_flag = 1;
				i++;
			}
			/*------------------------------------------*/
			/*Check if the grow flag is next.           */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-g") == 0 ){
				command_line[0].grow_flag = 1;
				i++;
			}
			/*-------------------------------------------------*/
			/*Check tmp value option is next.				*/
			/* Currently tmp is used for sensitivity analysis of rooting_depth  */ 
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-tmp") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Value for Tmp variable not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*-------------------------------*/
				/*Read in the tmp value		*/
				/*-------------------------------*/
				command_line[0].tmp_value = (double)atof(main_argv[i]);
				i++;
			}/* end if */


			/*-------------------------------------------------------*/
			/*Check if the snow distribution flag is next.           */
			/*-------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-snowdistb") == 0 ){
				printf("\n Running wiith snow redistribution");
				command_line[0].snow_scale_flag = 1;
				i++;
				/*--------------------------------------------------------------*/
				/*	check to see if there is a tolerance parameter 		*/
				/*--------------------------------------------------------------*/
				if (  (i != main_argc) && (valid_option(main_argv[i])==0) ){
					command_line[0].snow_scale_tol = (double)atof(main_argv[i]);
					i++;
				}/*end if*/
			}/* end if */
			/*-------------------------------------------------*/
			/*	fire spread option and coeffcients	  */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-firespread") == 0 ){
				printf("\n Running with FIRE SPREAD turned on\n");
				command_line[0].firespread_flag = 1;
				i++;
				command_line[0].fire_grid_res = 30;
				/*-------------------------------*/
				/*Read in the fire spread grid parameters		*/
				/*-------------------------------*/
				if (  (i != main_argc) && (valid_option(main_argv[i])==0) ){
					command_line[0].fire_grid_res = (double)atof(main_argv[i]);
					i++;
				}/*end if*/

			}/* end if */


			/*-------------------------------------------------*/
			/*	salience option and WUI file	  */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-salience") == 0 ){
				printf("\n Running with salience turned on\n");
				command_line[0].salience_flag = 1;
				i++;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: Salience file name not specified\n");
					exit(EXIT_FAILURE);
				}
				/*-------------------------------*/
				/*Read in the WUI definition file		*/
				/*-------------------------------*/
				strncpy(command_line[0].WUI_filename, main_argv[i], FILEPATH_LEN);
				i++;
printf("%s ",command_line[0].WUI_filename);
			}/* end if */


			/*-------------------------------------------------*/
			/*	surface energy option */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-surfaceenergy") == 0 ){
				i++;
				printf("\n Running with SURFACE ENERGY CALC turned on");
				command_line[0].surface_energy_flag = 1;
				if ((i == main_argc-1) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Values for fire grid parameters not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
			}/* end if */

			/*------------------------------------------*/
			/*Check if spinup flag next.                */
			/*------------------------------------------*/
			else if ( strcmp(main_argv[i],"-vegspinup") == 0 ){
				printf("\n Running with SPINUP turned on \n");
				command_line[0].vegspinup_flag = 1;
				i++;
     
      				/*--------------------------------------------------------------*/
				/*			Read in the vegspinup file name.						          	*/
				/*--------------------------------------------------------------*/
				strncpy(command_line[0].vegspinup_filename, main_argv[i], FILEPATH_LEN);
				i++;
      }

			/*-------------------------------------------------*/
			/* FATES vegetation backend: -demog <fates_paramfile> [mode] */
			/*   mode 1 (default) = read-only, 2 = FATES		*/
			/*   transpiration + canopy structure drive RHESSys	*/
			/*   water, 3 = also FATES N uptake + litter (CNP),	*/
			/*   legacy plant C/N off					*/
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-demog") == 0 ){
				command_line[0].demog_flag = 1;
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: FATES parameter file not specified after -demog\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				strncpy(command_line[0].fates_paramfile, main_argv[i], FILEPATH_LEN);
				i++;
				if ((i < main_argc) && (valid_option(main_argv[i]) == 0)) {
					command_line[0].demog_flag = (int)atoi(main_argv[i]);
					if ((command_line[0].demog_flag < 1) || (command_line[0].demog_flag > 3)) {
						fprintf(stderr,"FATAL ERROR: -demog mode must be 1 (read-only), 2 (water/structure) or 3 (+ N, litter)\n");
						exit(EXIT_FAILURE);
					}
					i++;
				}
			}
			/*-------------------------------------------------*/
			/* FATES restart: -demog_restart (reads <world file>.fates and	*/
			/* <world file>.fates_host, written with the .state file)	*/
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-demog_restart") == 0 ){
				command_line[0].demog_restart = 1;
				i++;
			}
			/*-------------------------------------------------*/
			/* FATES initial stand from an inventory: -demog_inv <ctrl file> */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-demog_inv") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: inventory control file not specified after -demog_inv\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				strncpy(command_line[0].fates_invfile, main_argv[i], FILEPATH_LEN);
				i++;
			}
			/*-------------------------------------------------*/
			/* FATES forest management: -demog_mgmt <driver file> (mode 3) */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-demog_litter_direct") == 0 ){
				/* FATES fine litter to RHESSys litter pools on the day it falls (legacy rules) */
				command_line[0].demog_litter_direct = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_browse") == 0 ){
				/* browse mortality of small saplings (FATES host patch): <rate 1/yr> <height m> <PFT list> */
				char *tok;
				if ((i + 3 >= main_argc) || (valid_option(main_argv[i+3])==1)) {
					fprintf(stderr,"FATAL ERROR: -demog_browse needs <rate 1/yr> <height m> <pft list>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_browse_rate = strtod(main_argv[i+1], NULL);
				command_line[0].demog_browse_height = strtod(main_argv[i+2], NULL);
				command_line[0].demog_browse_mask = 0;
				for (tok = strtok(main_argv[i+3], ","); tok != NULL; tok = strtok(NULL, ",")) {
					int k = atoi(tok);
					if ((k < 1) || (k > 30)) {
						fprintf(stderr,"FATAL ERROR: -demog_browse PFT %s out of range 1-30\n", tok);
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_browse_mask |= (1 << (k - 1));
				}
				i += 4;
			}
			else if ( strcmp(main_argv[i],"-demog_suppress") == 0 ){
				/* growth-dependent (suppression) mortality (FATES host patch):
				   <critical dbh growth cm/yr> <max dbh cm> <rate 1/yr at zero growth,
				   comma list by PFT (0 = off)> [min canopy layer, 1 = all (default), 2 = understory only] */
				char *tok;
				if ((i + 3 >= main_argc) || (valid_option(main_argv[i+3])==1)) {
					fprintf(stderr,"FATAL ERROR: -demog_suppress needs <gcrit cm/yr> <max dbh cm> <rate list by PFT>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_supp_gcrit = strtod(main_argv[i+1], NULL);
				command_line[0].demog_supp_dbhmax = strtod(main_argv[i+2], NULL);
				command_line[0].demog_supp_npft = 0;
				for (tok = strtok(main_argv[i+3], ","); tok != NULL; tok = strtok(NULL, ",")) {
					if (command_line[0].demog_supp_npft >= 30) {
						fprintf(stderr,"FATAL ERROR: -demog_suppress: more than 30 rates\n");
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_supp_rate[command_line[0].demog_supp_npft++] = strtod(tok, NULL);
				}
				i += 4;
				if ((i < main_argc) && (valid_option(main_argv[i]) != 1)) {
					command_line[0].demog_supp_minlayer = (int)strtol(main_argv[i], NULL, 10);
					i += 1;
				}
			}
			else if ( strcmp(main_argv[i],"-demog_mort_disturb") == 0 ){
				/* per-patch fates_mort_disturb_frac (FATES host patch): <frac 0-1> <patch ID list>,
				   e.g. 0 88,91,95,96 = canopy deaths in those patches thin the cohort in place
				   instead of opening a new disturbed (gap) patch */
				char *tok;
				if ((i + 2 >= main_argc) || (valid_option(main_argv[i+2])==1)) {
					fprintf(stderr,"FATAL ERROR: -demog_mort_disturb needs <frac> <patch ID list>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_mdist_frac = strtod(main_argv[i+1], NULL);
				if ((command_line[0].demog_mdist_frac < 0.0) || (command_line[0].demog_mdist_frac > 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_mort_disturb frac must be in 0-1\n");
					exit(EXIT_FAILURE);
				}
				/* repeatable: each use appends its patches with its own fraction (2026-11-03) */
				for (tok = strtok(main_argv[i+2], ","); tok != NULL; tok = strtok(NULL, ",")) {
					if (command_line[0].demog_mdist_n >= 256) {
						fprintf(stderr,"FATAL ERROR: -demog_mort_disturb: at most 256 patches\n");
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_mdist_pfrac[command_line[0].demog_mdist_n] = command_line[0].demog_mdist_frac;
					command_line[0].demog_mdist_pid[command_line[0].demog_mdist_n++] = atoi(tok);
				}
				i += 3;
			}
			else if ( strcmp(main_argv[i],"-demog_nfun") == 0 ){
				/* FUN-style N acquisition cost (host): <kN_AM> <kC_AM> <kN_ECM> <kC_ECM> <charge 0|1>
				   <ECM PFT list>: cost = kN / root-zone mineral N (gN/m2) + kC / fine-root C per crown
				   area (gC/m2); each cohort's share of the plant mineral-N uptake is weighted by
				   1 / cost (total plant uptake unchanged); charge 1 = N x cost taken from today's NPP */
				char *tok;
				int k;
				if (i + 6 >= main_argc) {
					fprintf(stderr,"FATAL ERROR: -demog_nfun needs <kN_AM> <kC_AM> <kN_ECM> <kC_ECM> <charge 0|1> <ECM pft list>\n");
					exit(EXIT_FAILURE);
				}
				for (k = 0; k < 4; k++)
					command_line[0].demog_nfun_k[k] = strtod(main_argv[i+1+k], NULL);
				command_line[0].demog_nfun_charge = atoi(main_argv[i+5]);
				command_line[0].demog_nfun_mask = 0;
				for (tok = strtok(main_argv[i+6], ","); tok != NULL; tok = strtok(NULL, ",")) {
					k = atoi(tok);
					if ((k < 1) || (k > 30)) {
						fprintf(stderr,"FATAL ERROR: -demog_nfun PFT %s out of range 1-30\n", tok);
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_nfun_mask |= (1 << (k - 1));
				}
				for (k = 0; k < 4; k++)
					if (command_line[0].demog_nfun_k[k] <= 0.0) {
						fprintf(stderr,"FATAL ERROR: -demog_nfun needs all four k > 0\n");
						exit(EXIT_FAILURE);
					}
				i += 7;
			}
			else if ( strcmp(main_argv[i],"-demog_nforage") == 0 ){
				/* AM foraging (host): <cost gC/gN> <PFT list>: excess C / cost is added to the
				   plant claim on mineral N; the extra uptake goes to the foraging cohorts */
				char *tok;
				if ((i + 2 >= main_argc) || (valid_option(main_argv[i+1])==1) || (valid_option(main_argv[i+2])==1)){
					fprintf(stderr,"FATAL ERROR: -demog_nforage needs <cost gC/gN> <pft list>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_nforage_cost = strtod(main_argv[i+1], NULL);
				command_line[0].demog_nforage_mask = 0;
				for (tok = strtok(main_argv[i+2], ","); tok != NULL; tok = strtok(NULL, ",")) {
					int k = atoi(tok);
					if ((k < 1) || (k > 30)) {
						fprintf(stderr,"FATAL ERROR: -demog_nforage PFT %s out of range 1-30\n", tok);
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_nforage_mask |= (1 << (k - 1));
				}
				if (command_line[0].demog_nforage_cost <= 0.0) {
					fprintf(stderr,"FATAL ERROR: -demog_nforage needs cost > 0\n");
					exit(EXIT_FAILURE);
				}
				i += 3;
			}
			else if ( strcmp(main_argv[i],"-demog_nmine") == 0 ){
				/* C-paid N acquisition from soil organic N (host): <cost gC/gN> <max share of
				   soil organic N per yr> <PFT list, e.g. 1,2,3> */
				char *tok;
				if ((i + 3 >= main_argc) || (valid_option(main_argv[i+1])==1) || (valid_option(main_argv[i+2])==1)
				    || (valid_option(main_argv[i+3])==1)){
					fprintf(stderr,"FATAL ERROR: -demog_nmine needs <cost gC/gN> <rate /yr> <pft list>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_nmine_cost = strtod(main_argv[i+1], NULL);
				command_line[0].demog_nmine_rate = strtod(main_argv[i+2], NULL);
				command_line[0].demog_nmine_mask = 0;
				for (tok = strtok(main_argv[i+3], ","); tok != NULL; tok = strtok(NULL, ",")) {
					int k = atoi(tok);
					if ((k < 1) || (k > 30)) {
						fprintf(stderr,"FATAL ERROR: -demog_nmine PFT %s out of range 1-30\n", tok);
						exit(EXIT_FAILURE);
					}
					command_line[0].demog_nmine_mask |= (1 << (k - 1));
				}
				if ((command_line[0].demog_nmine_cost <= 0.0) || (command_line[0].demog_nmine_rate < 0.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_nmine needs cost > 0 and rate >= 0\n");
					exit(EXIT_FAILURE);
				}
				i += 4;
			}
			else if ( strcmp(main_argv[i],"-demog_nvcmax") == 0 ){
				/* photosynthetic capacity follows leaf N status, floor = arg (host patch) */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: value not specified after -demog_nvcmax\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_nvcmax = strtod(main_argv[i], NULL);
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_min_n") == 0 ){
				/* terminate FATES cohorts thinner than this (stems/ha; host patch) */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: value not specified after -demog_min_n\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_min_n = strtod(main_argv[i], NULL);
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_l2fr_max") == 0 ){
				/* cap on FATES's dynamic leaf-to-fineroot ratio (host patch) */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: value not specified after -demog_l2fr_max\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_l2fr_max = strtod(main_argv[i], NULL);
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_disperse") == 0 ){
				/* FATES seed dispersal between neighbouring sites (patch centroids from the flow
				   table); argument: metres per flow-table coordinate unit (the DEM cell size) */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: cell size (m) not specified after -demog_disperse\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_disperse = 1;
				command_line[0].demog_disperse_cell = strtod(main_argv[i], NULL);
				if (command_line[0].demog_disperse_cell <= 0.0) {
					fprintf(stderr,"FATAL ERROR: -demog_disperse cell size must be > 0\n");
					exit(EXIT_FAILURE);
				}
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_dayl") == 0 ){
				/* FATES day-length scaling of photosynthetic capacity (CLM: (dayl / dayl_max)^2) */
				command_line[0].demog_dayl = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_coage") == 0 ){
				/* FATES cohort age tracking (needed for fates_mort_*_age_senescence; FATES does not
				   allow it with inventory initialisation, so use the seedling cold start) */
				command_line[0].demog_coage = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_trs") == 0 ){
				/* FATES Tree Recruitment Scheme (TRS) with seedling dynamics: light- and moisture-
				   dependent germination, seedling mortality and seedling-to-sapling recruitment */
				command_line[0].demog_trs = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_diurnal") == 0 ){
				/* FATES daylight split into <n> flux sub-steps with diurnal light,
				   temperature and VPD (photosynthesis / conductance only; daily
				   demography unchanged); 1 = one daylight-mean step (default) */
				if ((i + 1 >= main_argc) || (valid_option(main_argv[i+1]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -demog_diurnal needs the number of daylight sub-steps\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_diurnal = (int) strtol(main_argv[i+1], NULL, 10);
				if ((command_line[0].demog_diurnal < 1) || (command_line[0].demog_diurnal > 12)) {
					fprintf(stderr,"FATAL ERROR: -demog_diurnal: 1-12 sub-steps\n");
					exit(EXIT_FAILURE);
				}
				i += 2;
			}
			else if ( strcmp(main_argv[i],"-soilE_litter") == 0 ){
				/* soil evaporation: wetness-dependent surface conductance and
				   litter resistance in series (surface_daily_F) */
				command_line[0].soilE_litter = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_rootdyn") == 0 ){
				/* 2026-12-10 (user): host root depth from FATES root C, legacy equation */
				command_line[0].demog_rootdyn = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_nlegacy") == 0 ){
				/* legacy-RHESSys-like FATES plant N claim (2026-12-10): potential growth N need + N store refill,
				   no fine-root capacity; proportional split with immobilization (resolve_sminn_competition) */
				command_line[0].demog_nlegacy = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_nprod") == 0 ){
				/* FATES growth N need at the N:C of what is being built (latest daily allocation per organ,
				   C store counted at N:C 0) instead of the standing-biomass N:C (2026-11-14) */
				command_line[0].demog_nprod = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_rootcap") == 0 ){
				/* FATES rooting limited to the RHESSys root zone (bc max_rooting_depth_index = the
				   adaptor layers above patch rootzone.depth); cap that depth per vegetation type with
				   the veg def epc.max_root_depth (2026-11-14, ridge root-cap test) */
				command_line[0].demog_rootcap = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_wetcanopy") == 0 ){
				/* FATES transpiration excludes the daylight spent drying the wet canopy
				   (legacy canopy_stratum_daily_F rule), not only the rain time */
				command_line[0].demog_wetcanopy = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_medlyn") == 0 ){
				/* FATES Medlyn stomatal conductance (fates_leaf_stomatal_slope_medlyn) instead of Ball-Berry */
				command_line[0].demog_medlyn = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_ncap") == 0 ){
				/* FATES plant N claim capped at [mult x] (growth N need + N store refill) */
				command_line[0].demog_ncap = 1;
				i++;
				if ((i < main_argc) && (valid_option(main_argv[i]) != 1)) {
					command_line[0].demog_ncap_mult = strtod(main_argv[i], NULL);
					if (command_line[0].demog_ncap_mult <= 0.0) {
						fprintf(stderr,"FATAL ERROR: -demog_ncap multiplier must be > 0\n");
						exit(EXIT_FAILURE);
					}
					i++;
				}
			}
			else if ( strcmp(main_argv[i],"-demog_nstore_reg") == 0 ){
				/* FATES plant N claim scaled by each cohort's room in its N store */
				command_line[0].demog_nstore_reg = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_nsplit") == 0 ){
				/* granted FATES plant N shared among cohorts by max(RD capacity, growth N need);
				   the plant claim on soil N (RD capacity) and the plant-microbe competition unchanged */
				command_line[0].demog_nsplit = 1;
				i++;
				/* optional rule: 1 = max(capacity, need) (default), 2 = min(capacity, need) */
				if ((i < main_argc) && (valid_option(main_argv[i]) != 1)) {
					command_line[0].demog_nsplit = atoi(main_argv[i]);
					if ((command_line[0].demog_nsplit < 1) || (command_line[0].demog_nsplit > 2)) {
						fprintf(stderr,"FATAL ERROR: -demog_nsplit rule must be 1 (max) or 2 (min)\n");
						exit(EXIT_FAILURE);
					}
					i++;
				}
			}
			else if ( strcmp(main_argv[i],"-demog_nneed") == 0 ){
				/* FATES plant N demand from potential growth, not only root capacity */
				command_line[0].demog_nneed = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_ncomp_need") == 0 ){
				/* competition bid = mult x potential growth N need (legacy-like); uptake still <= the FATES claim */
				if ((i + 1 >= main_argc) || (valid_option(main_argv[i+1]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -demog_ncomp_need needs <mult>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_ncomp_need = strtod(main_argv[i+1], NULL);
				if (command_line[0].demog_ncomp_need <= 0.0) {
					fprintf(stderr,"FATAL ERROR: -demog_ncomp_need <mult> must be > 0\n");
					exit(EXIT_FAILURE);
				}
				i += 2;
			}
			else if ( strcmp(main_argv[i],"-demog_ncomp") == 0 ){
				/* competition-only plant N demand: the plant claim x mult sets the plants' share in the
				   plant / microbe split of mineral N; actual uptake stays <= the claim (legacy-like competition) */
				if ((i + 1 >= main_argc) || (valid_option(main_argv[i+1]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -demog_ncomp needs <mult>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_ncomp = strtod(main_argv[i+1], NULL);
				if (command_line[0].demog_ncomp < 1.0) {
					fprintf(stderr,"FATAL ERROR: -demog_ncomp <mult> must be >= 1\n");
					exit(EXIT_FAILURE);
				}
				i += 2;
			}
			else if ( strcmp(main_argv[i],"-demog_mic_rf") == 0 ){
				/* multiplier on the litter -> soil microbial respiration fractions (rfl1s1, rfl2s2, rfl4s3) */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: multiplier not specified after -demog_mic_rf\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				command_line[0].demog_mic_rf = strtod(main_argv[i], NULL);
				if ((command_line[0].demog_mic_rf <= 0.0) || (command_line[0].demog_mic_rf > 1.5)) {
					fprintf(stderr,"FATAL ERROR: -demog_mic_rf must be in (0, 1.5]\n");
					exit(EXIT_FAILURE);
				}
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_ad") == 0 ){
				/* accelerated decomposition spin-up (ELM AD): soil3 and soil4 decay rates x f3, f4 */
				if ((i + 2 >= main_argc) || (valid_option(main_argv[i+1]) == 1) || (valid_option(main_argv[i+2]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -demog_ad needs <soil3 factor> <soil4 factor>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_ad_f3 = strtod(main_argv[i+1], NULL);
				command_line[0].demog_ad_f4 = strtod(main_argv[i+2], NULL);
				if ((command_line[0].demog_ad_f3 < 1.0) || (command_line[0].demog_ad_f4 < 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_ad factors must be >= 1\n");
					exit(EXIT_FAILURE);
				}
				i += 3;
			}
			else if ( strcmp(main_argv[i],"-demog_denit_hot") == 0 ){
				/* saturation hot spots: denitrification x a factor ramped 1 -> mult as root-zone saturation goes S0 -> S1 */
				if ((i + 3 >= main_argc) || (valid_option(main_argv[i+1]) == 1) || (valid_option(main_argv[i+2]) == 1)
				    || (valid_option(main_argv[i+3]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -demog_denit_hot needs <mult> <S0> <S1>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_dh_mult = strtod(main_argv[i+1], NULL);
				command_line[0].demog_dh_s0 = strtod(main_argv[i+2], NULL);
				command_line[0].demog_dh_s1 = strtod(main_argv[i+3], NULL);
				if ((command_line[0].demog_dh_mult < 1.0) || (command_line[0].demog_dh_s0 < 0.0)
				    || (command_line[0].demog_dh_s1 <= command_line[0].demog_dh_s0) || (command_line[0].demog_dh_s1 > 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_denit_hot needs mult >= 1 and 0 <= S0 < S1 <= 1\n");
					exit(EXIT_FAILURE);
				}
				i += 4;
			}
			else if ( strcmp(main_argv[i],"-demog_ripdenit") == 0 ){
				/* riparian / hyporheic NO3 sink: a share of the NO3 entering each stream reach (patch lateral +
				   hillslope groundwater) is denitrified at channel entry (compute_stream_routing.c); acts only on N
				   that has left the soil, so plant uptake is untouched */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: fraction not specified after -demog_ripdenit\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].demog_ripdenit = strtod(main_argv[i], NULL);
				if ((command_line[0].demog_ripdenit < 0.0) || (command_line[0].demog_ripdenit > 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_ripdenit needs a fraction 0..1\n");
					exit(EXIT_FAILURE);
				}
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_nit_k") == 0 ){
				/* ELM-style nitrification: k (1/day) x water x temperature x pH scalars x NH4 pool */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: rate not specified after -demog_nit_k\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				command_line[0].demog_nit_k = strtod(main_argv[i], NULL);
				if ((command_line[0].demog_nit_k < 0.0) || (command_line[0].demog_nit_k > 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_nit_k must be in [0, 1] per day\n");
					exit(EXIT_FAILURE);
				}
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_mic_first") == 0 ){
				/* microbial immobilization is served before plant uptake */
				command_line[0].demog_mic_first = 1;
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_wood_resp") == 0 ){
				/* fraction of FATES CWD fragmentation C respired by wood decay */
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: fraction not specified after -demog_wood_resp\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				command_line[0].demog_wood_resp = strtod(main_argv[i], NULL);
				if ((command_line[0].demog_wood_resp < 0.0) || (command_line[0].demog_wood_resp >= 1.0)) {
					fprintf(stderr,"FATAL ERROR: -demog_wood_resp must be in [0, 1)\n");
					exit(EXIT_FAILURE);
				}
				i++;
			}
			else if ( strcmp(main_argv[i],"-demog_mgmt") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: management driver file not specified after -demog_mgmt\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				strncpy(command_line[0].fates_mgmtfile, main_argv[i], FILEPATH_LEN);
				i++;
			}

			/*-------------------------------------------------*/
			/*	turn gw off option */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-gw_off") == 0 ){
				i++;
				printf("\n Turning off deeper groundwater \n ");
				command_line[0].gw_flag = 0;
			}/* end if */
			/*-------------------------------------------------*/
			/*	routing gw to riparian option */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-gwtoriparian") == 0 ){
				i++;
				printf("\n Running with hillslope gw routed to riparian areas\n ");
				command_line[0].gwtoriparian_flag = 1;
			}/* end if */
			/*-------------------------------------------------*/
			/*	groundwater flag and coeffcients	  */
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-gw") == 0 ){
				i++;
				command_line[0].gw_flag = 1;
				if ((i == main_argc-1) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Values for gw coefficients not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*-------------------------------*/
				/*Read in the loss to gw rate multiplier values		*/
				/*-------------------------------*/
				command_line[0].sat_to_gw_coeff_mult = (double)atof(main_argv[i]);
				i++;
				command_line[0].gw_loss_coeff_mult = (double)atof(main_argv[i]);
				i++;
			}/* end if */


			/*-------------------------------------------------*/
			/* simple addition of temperature increases 		*/
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-tchange") == 0 ){
				i++;
				command_line[0].tchange_flag = 1;
				if ((i == main_argc-1) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Values for tchange not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*-------------------------------*/
				/*Read in the loss to gw rate multiplier values		*/
				/*-------------------------------*/
				command_line[0].tmax_add = (double)atof(main_argv[i]);
				i++;
				command_line[0].tmin_add = (double)atof(main_argv[i]);
				i++;
			}/* end if */
			/*-------------------------------------------------*/
			/* 	soil moisture standard deviation	-std */
			/*	if this flag is set there must be an extra variable in the worldfile */
			/*	at the patch level which inputs a std for that patch 	*/	
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-stdev") == 0 ){
				i++;
				command_line[0].stdev_flag = 1;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Value for soil moisture std not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				command_line[0].std_scale = (double)atof(main_argv[i]);
				i++;
			}/* end if */
			/*-------------------------------------------------*/
			/*Check if the threshold option is next.				*/
			/*-------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-th") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Thresholds not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*-------------------------------*/
				/*Read in the thresholds 	*/
				/* 	at present there are up to two values - threshold */
				/*	sat_deficit - used for outputting water stress days 	*/
				/*	and streamflow - used for outputting low flow days	*/
				/*-------------------------------*/
				command_line[0].thresholds[SATDEF] = (double)atof(main_argv[i]);
				i++;
				/*--------------------------------------------------------------*/
				/*	check to see if there is a second threshold parameter 	*/
				/*--------------------------------------------------------------*/
				if (  (i != main_argc) && (valid_option(main_argv[i])==0) ){
					command_line[0].thresholds[STREAMFLOW] = (double)atof(main_argv[i]);
					i++;
				}/*end if*/
			}/* end if */
			/*-----------------------------------------------------------*/
			/*Check if the sensitivity analysis option is next.				*/
			/*-----------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-s") == 0 ){
				i++;
				command_line[0].sen_flag = 1;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the sensitivity parameter values. */
				/*--------------------------------------------------------------*/
				command_line[0].sen[M] = (double)atof(main_argv[i]);
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				command_line[0].sen[K] = (double)atof(main_argv[i]);
				i++;
				/*--------------------------------------------------------------*/
				/*	check to see if there is a 3rd sensitivity parameter 	*/
				/*	if not set to 1.0					*/
				/*--------------------------------------------------------------*/
				if (  (i != main_argc) && (valid_option(main_argv[i]) == 0) ){
					command_line[0].sen[SOIL_DEPTH] = (double)atof(main_argv[i]);
					i++;
				}  /*end if*/
			} /* end if */


			/*-----------------------------------------------------------*/
			/*Check if the vertical  sensitivity analysis option is next.				*/
			/*-----------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-sv") == 0 ){
				i++;
				command_line[0].vsen_flag = 1;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the sensitivity parameter values. */
				/*--------------------------------------------------------------*/
				command_line[0].vsen[M] = (double)atof(main_argv[i]);
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				command_line[0].vsen[K] = (double)atof(main_argv[i]);
				i++;
			} /* end if */


			/*-------------------------------------------------------*/
			/*Check if the precip scaling (using random dist) flag is next.           */
			/*-------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-precip") == 0 ){
				printf("\n Running wiith stochastic precipitation scaling ");
				command_line[0].precip_scale_flag = 1;
				i++;

			} /* end if */

			/*-----------------------------------------------------------*/
			/*alternatively use pore size inidex and psi air entry				*/
			/*-----------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-svalt") == 0 ){
				i++;
				command_line[0].vsen_alt_flag = 1;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the sensitivity parameter values. */
				/*--------------------------------------------------------------*/
				command_line[0].vsen_alt[PA] = (double)atof(main_argv[i]);
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				command_line[0].vsen_alt[PO] = (double)atof(main_argv[i]);
				i++;
			} /* end if */

			/*-----------------------------------------------------------*/
			/*Check if the vegetation  sensitivity analysis option is next.				*/
			/*-----------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-vgsen") == 0 ){
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the sensitivity parameter name. */
				/*--------------------------------------------------------------*/
				command_line[0].vgsen_flag = 1;
				command_line[0].veg_sen1 = (double)atof(main_argv[i]);
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				command_line[0].veg_sen2 = (double)atof(main_argv[i]);
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,
						"FATAL ERROR: 3rd Vegetation Sensitivity perturbation not specified\n");
					exit(EXIT_FAILURE);
				}/*end if*/
				command_line[0].veg_sen3 = (double)atof(main_argv[i]);
				i++;
			} /* end if */
			/*--------------------------------------------------------------*/
			/* check for start and end dates				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-st") == 0 ){
				command_line[0].start_flag = 1;
				/*-------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*-------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date year not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*-------------------------------------------------*/
				/*			Read in the start year.							*/
				/*-------------------------------------------------*/
				command_line[0].start_date.year = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date month not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the start month.							*/
				/*--------------------------------------------------------------*/
				command_line[0].start_date.month = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (  (i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date day not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the start day.							*/
				/*--------------------------------------------------------------*/
				command_line[0].start_date.day = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date hour not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the hour year.							*/
				/*--------------------------------------------------------------*/
				command_line[0].start_date.hour = (int)atoi(main_argv[i]);
				i++;
			}/*end if*/
			/*--------------------------------------------------------------*/
			/* check for start and end dates				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-ed") == 0 ){
				command_line[0].end_flag = 1;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date year not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the end year.							*/
				/*--------------------------------------------------------------*/
				command_line[0].end_date.year = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date month not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the end month.							*/
				/*--------------------------------------------------------------*/
				command_line[0].end_date.month = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date day not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the end day.							*/
				/*--------------------------------------------------------------*/
				command_line[0].end_date.day = (int)atoi(main_argv[i]);
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Start date hour not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the hour year.							*/
				/*--------------------------------------------------------------*/
				command_line[0].end_date.hour = (int)atoi(main_argv[i]);
				i++;
			}/*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the routing option file is next.				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-r") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: Routing file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the routing file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].routing_flag = 1;
				strncpy(command_line[0].routing_filename, main_argv[i], FILEPATH_LEN);
				i++;
				/*--------------------------------------------------------------*/
				/*	Attempt to read in surface routing file name.				*/
				/*--------------------------------------------------------------*/
				if ( (i < main_argc) && !valid_option(main_argv[i]) ) {
					command_line[0].surface_routing_flag = 1;
					strncpy(command_line[0].surface_routing_filename, main_argv[i], FILEPATH_LEN);
					i++;
				}
			} /*end if*/


			/*--------------------------------------------------------------*/
			/*		Check if the stream routing option file is next.				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-str") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: Routing file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the routing file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].stream_routing_flag = 1;
				strcpy(command_line[0].stream_routing_filename,main_argv[i]);
				i++;
			} /*end if*/


			/*--------------------------------------------------------------*/
			/*	-strbgc <file>: in-stream storage and processing parameters	*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-strbgc") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: -strbgc parameter file name not specified\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].stream_bgc_flag = 1;
				strcpy(command_line[0].stream_bgc_filename, main_argv[i]);
				command_line[0].stream_bgc = construct_stream_bgc_defaults(main_argv[i]);
				i++;
			}

			/*--------------------------------------------------------------*/
			/*	-strtemp <file>: stream temperature parameters		*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-strtemp") == 0 ){
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: -strtemp parameter file name not specified\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].stream_temp_flag = 1;
				strcpy(command_line[0].stream_temp_filename, main_argv[i]);
				command_line[0].stream_temp = construct_stream_temp_defaults(main_argv[i]);
				i++;
			}

			/*--------------------------------------------------------------*/
			/*	-spinmode <ndep_mult> <years>: for the first <years> years	*/
			/*	of the run N deposition is multiplied by <ndep_mult> and	*/
			/*	erosion detachment is off (accelerated spin-up)			*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-spinmode") == 0 ){
				if ((i + 2 >= main_argc) || (valid_option(main_argv[i+1]) == 1) || (valid_option(main_argv[i+2]) == 1)) {
					fprintf(stderr,"FATAL ERROR: -spinmode needs <ndep_mult> <years>\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].spin_ndep_mult = atof(main_argv[i+1]);
				command_line[0].spin_years = atof(main_argv[i+2]);
				if ((command_line[0].spin_ndep_mult < 0.0) || (command_line[0].spin_years <= 0.0)) {
					fprintf(stderr,"FATAL ERROR: -spinmode <ndep_mult> must be >= 0 and <years> > 0\n");
					exit(EXIT_FAILURE);
				}
				command_line[0].spinmode_flag = 1;
				printf("Spin-up mode: N deposition x %g and erosion off for the first %g years\n",
					command_line[0].spin_ndep_mult, command_line[0].spin_years);
				i += 3;
			}

			/*--------------------------------------------------------------*/
			/*		Check if the reservoir option file is next.				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-res") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: Routing file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the reservoir file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].reservoir_operation_flag = 1;
				strcpy(command_line[0].reservoir_operation_filename,main_argv[i]);
				i++;
			} /*end if*/


			/*--------------------------------------------------------------*/
			/*		Check if the ddn routing option file is next.				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-rddn") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: Routing file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the routing file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].ddn_routing_flag = 1;
				command_line[0].routing_flag = 1;
				strcpy(command_line[0].routing_filename,main_argv[i]);
				i++;
			} /*end if*/

			/*--------------------------------------------------------------*/
			/*		Check if the world file is next.						*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-w") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: World file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the world file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].world_flag = 1;
				strcpy(command_line[0].world_filename,main_argv[i]);
				strcpy(command_line[0].redefine_filename,command_line[0].world_filename);
				i++;
			} /*end if*/

 			else if ( strcmp(main_argv[i],"-redefn") == 0 ){
                                /*--------------------------------------------------------------*/
                                /*                      Check that the next arguement exists.                           */
                                /*--------------------------------------------------------------*/
                                i++;
                                if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
                                        fprintf(stderr,"FATAL ERROR: Redefine file name not specified\n");
                                        exit(EXIT_FAILURE);
                                } /*end if*/
                                /*--------------------------------------------------------------*/
                                /*                      Read in the world file name.                                            */
                                /*--------------------------------------------------------------*/
                                strcpy(command_line[0].redefine_filename,main_argv[i]);
                                i++;
                        } /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the world header file is next.						*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-whdr") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next argument exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: World file header name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the world file name.						*/
				/*--------------------------------------------------------------*/
				command_line[0].world_header_flag = 1;
				strcpy(command_line->world_header_filename,main_argv[i]);
				i++;
			} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the tec file is next.							*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-t") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					fprintf(stderr,"FATAL ERROR: TEC file name not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Read in the tec file name.							*/
				/*--------------------------------------------------------------*/
				command_line[0].tec_flag = 1;
				strcpy(command_line[0].tec_filename,main_argv[i]);
				i++;
			} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if output filter is next.							*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-of") == 0 ){
				/*--------------------------------------------------------------*/
				/*          Check that the next arguement exists.               */
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Output filter filename not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*	Allocate an array for the output filter filename and		*/
				/*	Read in the output filter filename.							*/
				/*--------------------------------------------------------------*/
				command_line[0].output_filter_filename =
					(char *) alloc((1+strlen(main_argv[i]))*sizeof(char),
					"output_filter_filename","construct_command_line");
				strcpy(command_line[0].output_filter_filename, main_argv[i]);
				command_line[0].output_filter_flag = true;
				i++;
			}
			/*--------------------------------------------------------------*/
			/*		Check if the output prefix is next.						*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-pre") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1)){
					fprintf(stderr,"FATAL ERROR: Output prefix not specified\n");
					exit(EXIT_FAILURE);
				} /*end if*/
				/*--------------------------------------------------------------*/
				/*			Allocate an array for the output prefix and			*/
				/*			Read in the output prefix .							*/
				/*--------------------------------------------------------------*/
				command_line[0].output_prefix =
					(char *) alloc((1+strlen(main_argv[i]))*sizeof(char),
					"output_prefix","construct_command_line");
				strcpy(command_line[0].output_prefix,main_argv[i]);
				command_line[0].prefix_flag = 1;
				i++;
			}/*end if*/
                        /*--------------------------------------------------------------*/
			/*		Check if the stream_routing output flag is next.    				*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-stro") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Allocate the stream_routing output specifier.				*/
				/*--------------------------------------------------------------*/
				command_line[0].stro = (struct stro_option *)
					alloc(sizeof(struct stro_option), "stro","construct_command_line" );
				command_line[0].stro[0].reachID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (i < main_argc){
					/*----------------------------------------------*/
					/*Check that the next arguement is a reachID		*/
					/*----------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0){
						command_line[0].stro[0].reachID = (int)atoi(main_argv[i]);
						i++;
					}/*end if*/
				} /*end if*/
			} /*end if*/
		
                        /*--------------------------------------------------------------*/
			/*		Check if the basin output flag is next.    				*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-b") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Allocate the basin output specifier.				*/
				/*--------------------------------------------------------------*/
				command_line[0].b = (struct b_option *)
					alloc(sizeof(struct b_option), "b","construct_command_line" );
				command_line[0].b[0].basinID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (i < main_argc){
					/*----------------------------------------------*/
					/*Check that the next arguement is a basinID		*/
					/*----------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0){
						command_line[0].b[0].basinID = (int)atoi(main_argv[i]);
						i++;
					}/*end if*/
				} /*end if*/
			} /*end if*/
			/*----------------------------------------------------------*/
			/*		Check if the hillslope output flag is next.  			*/
			/*----------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-h") == 0 ){
				/*-------------------------------------------------------*/
				/*			Allocate the hillslope output specifier.			*/
				/*-------------------------------------------------------*/
				command_line[0].h = (struct h_option *)
					alloc(sizeof(struct h_option), "h", "construct_command_line" );
				command_line[0].h[0].basinID 	= -999;
				command_line[0].h[0].hillID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*-------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*-------------------------------------------------------*/
				i++;
				if ( i < main_argc ){
					/*--------------------------------------------------------------*/
					/*				Check that the next arguement is a basinID		*/
					/*--------------------------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0 ){
						command_line[0].h[0].basinID = (int)atoi(main_argv[i]);
						i++;
						/*-------------------------------------------------------*/
						/*		Check that the next arguement exists.		*/
						/*-------------------------------------------------------*/
						if (  i < main_argc ){
							/*-------------------------------------------*/
							/*	Check that the next arguement is hillID	*/
							/*-------------------------------------------*/
							if ( valid_option(main_argv[i]) == 0 ){
								command_line[0].h[0].hillID = (int)atoi(main_argv[i]);
								i++;
							}/*end if*/
						}/*end if*/
					} /*end if*/
				} /*end if*/
			} /*end if*/
			/*-------------------------------------------------------*/
			/*		Check if the zone output flag is next.  				*/
			/*-------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-z") == 0 ){
				/*----------------------------------------------------*/
				/*			Allocate the zone output specifier.				*/
				/*----------------------------------------------------*/
				command_line[0].z = (struct z_option *)
					alloc(sizeof(struct z_option), "z", "construct_command_line");
				command_line[0].z[0].basinID 	= -999;
				command_line[0].z[0].hillID 	= -999;
				command_line[0].z[0].zoneID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*-------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*-------------------------------------------------------*/
				i++;
				if (  i < main_argc ){
					/*----------------------------------------------------------*/
					/*				Check that the next arguement is a basinID		*/
					/*----------------------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0 ){
						command_line[0].z[0].basinID = (int)atoi(main_argv[i]);
						i++;
						/*-------------------------------------------------------*/
						/*					Check that the next arguement exists.		*/
						/*-------------------------------------------------------*/
						if (  i < main_argc ){
							/*----------------------------------------------------*/
							/*  			Check that the next arguement is hillID	*/
							/*----------------------------------------------------*/
							if ( valid_option(main_argv[i]) == 0 ){
								command_line[0].z[0].hillID = (int)atoi(main_argv[i]);
								i++;
								/*----------------------------------------------------*/
								/*			Check that the next arguement exists.	*/
								/*----------------------------------------------------*/
								if (  i < main_argc ){
									/*-------------------------------------------------*/
									/*				Check that the next arg is a zoneID	*/
									/*-------------------------------------------------*/
									if ( valid_option(main_argv[i]) == 0 ){
										command_line[0].z[0].zoneID=(int)atoi(main_argv[i]);
										i++;
									}/*end if*/
								}/*end if*/
							} /*end if*/
						} /*end  if*/
					} /*end  if*/
				} /*end if*/
			} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the patch output flag is next.  			*/
			/*--------------------------------------------------------------*/
			else if( strcmp(main_argv[i],"-p") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Allocate the patch output specifier.				*/
				/*--------------------------------------------------------------*/
				command_line[0].p = (struct p_option *)
					alloc(sizeof(struct p_option),"p","construct_command_line" );
				command_line[0].p[0].basinID 	= -999;
				command_line[0].p[0].hillID 	= -999;
				command_line[0].p[0].zoneID 	= -999;
				command_line[0].p[0].patchID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (  i < main_argc ){
					/*--------------------------------------------------------------*/
					/*				Check that the next arguement is a basinID		*/
					/*--------------------------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0 ){
						command_line[0].p[0].basinID = (int)atoi(main_argv[i]);
						i++;
						/*-------------------------------------------------------*/
						/*					Check that the next arguement exists.		*/
						/*-------------------------------------------------------*/
						if (  i < main_argc ){
							/*-------------------------------------------------------*/
							/*		  			Check that the next arguement is hillID	*/
							/*-------------------------------------------------------*/
							if ( valid_option(main_argv[i]) == 0){
								command_line[0].p[0].hillID = (int)atoi(main_argv[i]);
								i++;
								/*----------------------------------------------------*/
								/*	  Check that the next arguement exists.				*/
								/*----------------------------------------------------*/
								if (  i < main_argc ){
									/*----------------------------------------------*/
									/* 				Check that next arg is a zoneID		*/
									/*-----------------------------------------------*/
									if ( valid_option(main_argv[i]) == 0  ){
										command_line[0].p[0].zoneID = (int)atoi(main_argv[i]);
										i++;
										/*--------------------------------------------*/
										/*			Check that next arguement exists.	*/
										/*-------------------------------------------*/
										if (  i < main_argc ){
											/*------------------------------------------*/
											/*			Check next arg is a patchID		*/
											/*----------------------------------------*/
											if ( valid_option(main_argv[i]) == 0 ){
												command_line[0].p[0].patchID =
													(int)atoi(main_argv[i]);
												i++;
											}/*end if*/
										} /*end if*/
									} /*end if*/
								} /*end if*/
							} /*end if*/
						} /*end if*/
					} /*end if*/
				} /*end if*/
			} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the canopy stratum output flag is next.		*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-c") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Allocate the patch output specifier.				*/
				/*--------------------------------------------------------------*/
				command_line[0].c = (struct c_option *)
					alloc(sizeof(struct c_option),"c","construct_command_line" );
				command_line[0].c[0].basinID 	= -999;
				command_line[0].c[0].hillID 	= -999;
				command_line[0].c[0].zoneID 	= -999;
				command_line[0].c[0].patchID 	= -999;
				command_line[0].c[0].stratumID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (  i < main_argc ){
					/*--------------------------------------------------------------*/
					/*				Check that the next arguement is a basinID		*/
					/*--------------------------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0 ){
						command_line[0].c[0].basinID = (int)atoi(main_argv[i]);
						i++;
						/*--------------------------------------------------------------*/
						/*					Check that the next arguement exists.		*/
						/*--------------------------------------------------------------*/
						if (  i < main_argc ){
							/*----------------------------------------------------------*/
							/*						Check that the next arguement is hillID	*/
							/*----------------------------------------------------------*/
							if ( valid_option(main_argv[i]) == 0){
								command_line[0].c[0].hillID = (int)atoi(main_argv[i]);
								i++;
								/*-------------------------------------------------------*/
								/*			Check that the next arguement exists.				*/
								/*-------------------------------------------------------*/
								if (  i < main_argc ){
									/*----------------------------------------------------*/
									/*					Check that next arg is a zoneID		*/
									/*----------------------------------------------------*/
									if ( valid_option(main_argv[i]) == 0  ){
										command_line[0].c[0].zoneID =	(int)atoi(main_argv[i]);
										i++;
										/*-------------------------------------------------*/
										/*				Check that next arguement exists.	*/
										/*-------------------------------------------------*/
										if (  i < main_argc ){
											/*---------------------------------------------*/
											/*				Check next arg is a patchID		*/
											/*---------------------------------------------*/
											if ( valid_option(main_argv[i]) == 0 ){
												command_line[0].c[0].patchID =
													(int)atoi(main_argv[i]);
												i++;
												/*------------------------------------------*/
												/*		Check that next arguement exists.	*/
												/*-----------------------------------------*/
												if (  i < main_argc ){
													/*----------------------------------------*/
													/*	Check next arg is a stratumID	*/
													/*----------------------------------------*/
													if ( valid_option(main_argv[i]) == 0 ){
														command_line[0].c[0].stratumID =
															(int)atoi(main_argv[i]);
														i++;
													}/*end if*/
												} /*end if*/
											}/*end if*/
										} /*end if*/
									} /*end if*/
								} /*end if*/
							} /*end if*/
						   } /*end if*/
						} /*end if*/
					} /*end if*/
				} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the fire output flag is next.		*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-f") == 0 ){
				/*--------------------------------------------------------------*/
				/*			Allocate the patch output specifier.				*/
				/*--------------------------------------------------------------*/
				command_line[0].f = (struct f_option *)
					alloc(sizeof(struct f_option),"f","construct_command_line" );
				command_line[0].f[0].basinID 	= -999;
				command_line[0].f[0].hillID 	= -999;
				command_line[0].f[0].zoneID 	= -999;
				command_line[0].f[0].patchID 	= -999;
				command_line[0].f[0].stratumID 	= -999;
				command_line[0].legacy_output_flag = true;
				/*--------------------------------------------------------------*/
				/*			Check that the next arguement exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if (  i < main_argc ){
					/*--------------------------------------------------------------*/
					/*				Check that the next arguement is a basinID		*/
					/*--------------------------------------------------------------*/
					if ( valid_option(main_argv[i]) == 0 ){
						command_line[0].f[0].basinID = (int)atoi(main_argv[i]);
						i++;
						/*--------------------------------------------------------------*/
						/*					Check that the next arguement exists.		*/
						/*--------------------------------------------------------------*/
						if (  i < main_argc ){
							/*----------------------------------------------------------*/
							/*						Check that the next arguement is hillID	*/
							/*----------------------------------------------------------*/
							if ( valid_option(main_argv[i]) == 0){
								command_line[0].f[0].hillID = (int)atoi(main_argv[i]);
								i++;
								/*-------------------------------------------------------*/
								/*			Check that the next arguement exists.				*/
								/*-------------------------------------------------------*/
								if (  i < main_argc ){
									/*----------------------------------------------------*/
									/*					Check that next arg is a zoneID		*/
									/*----------------------------------------------------*/
									if ( valid_option(main_argv[i]) == 0  ){
										command_line[0].f[0].zoneID =	(int)atoi(main_argv[i]);
										i++;
										/*-------------------------------------------------*/
										/*				Check that next arguement exists.	*/
										/*-------------------------------------------------*/
										if (  i < main_argc ){
											/*---------------------------------------------*/
											/*				Check next arg is a patchID		*/
											/*---------------------------------------------*/
											if ( valid_option(main_argv[i]) == 0 ){
												command_line[0].f[0].patchID =
													(int)atoi(main_argv[i]);
												i++;
												/*------------------------------------------*/
												/*		Check that next arguement exists.	*/
												/*-----------------------------------------*/
												if (  i < main_argc ){
													/*----------------------------------------*/
													/*	Check next arg is a stratumID	*/
													/*----------------------------------------*/
													if ( valid_option(main_argv[i]) == 0 ){
														command_line[0].f[0].stratumID =
															(int)atoi(main_argv[i]);
														i++;
													}/*end if*/
												} /*end if*/
											}/*end if*/
										} /*end if*/
									} /*end if*/
								} /*end if*/
							} /*end if*/
						   } /*end if*/
						} /*end if*/
					} /*end if*/
				} /*end if*/
			/*--------------------------------------------------------------*/
			/*		Check if the gridded climate input flag is next		    */
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-asciigrid") == 0 ){
				printf("Setting climate mode to gridded ascii\n");
				command_line[0].gridded_ascii_flag = 1;
				i++;
				} /*end if*/
			else if (strcmp(main_argv[i],"-netcdfgrid") == 0 ){
				command_line[0].gridded_netcdf_flag = 1;
				i++;
			}
			else if (strcmp(main_argv[i], "-longwaveevap") == 0) {
				command_line[0].evap_use_longwave_flag = 1;
				i++;
			}

			/*--------------------------------------------------------------*/
			/*		Check for parallel flag next.				*/
			/*--------------------------------------------------------------*/
			else if ( strcmp(main_argv[i],"-par") == 0 ) {
				printf("Parallel run #");
				/*--------------------------------------------------------------*/
				/*			Check that the next argument exists.				*/
				/*--------------------------------------------------------------*/
				i++;
				if ((i == main_argc) || (valid_option(main_argv[i])==1) ){
					printf(" not specified\n");
				} /*end if*/
				else {
				/*--------------------------------------------------------------*/
				/*			Read in the run number.						*/
				/*--------------------------------------------------------------*/
					command_line[0].parallel_flag = (int)atoi(main_argv[i]);
					printf("%d\n", command_line[0].parallel_flag);
					i++;
				}
			} /*end if*/



			/*----------------------------------------------------------*/
			/* climate interpolation UTM zone options  N.R 20190610     */
			/*----------------------------------------------------------*/
			else if (strcmp(main_argv[i], "-ncgridinterp") ==0 ) {
                 printf("\n Netcdf grid climate data interpolation utm zone should combine with necdfgrid command line \n");
                 command_line[0].ncgridinterp_flag =1;
                 i++;
                 command_line[0].utm_zone = 12; // default is utm n 12 zone
			// read in the utm parameters
			if ((i != main_argc) && (valid_option(main_argv[i])==0) ){
			     command_line[0].utm_zone = (double)atof(main_argv[i]);
			     i++;
				}/*end if*/
				 printf("\n The UTM Zone specified by user is UTM N%d \n", command_line[0].utm_zone);
			}/* end if */


			/*--------------------------------------------------------------*/
			/*	NOTE:  ADD MORE OPTION PARSING HERE.						*/
			/*--------------------------------------------------------------*/
			/*--------------------------------------------------------------*/
			/*		the option must be invalid.								*/
			/*--------------------------------------------------------------*/
			else{
				fprintf(stderr,
					"FATAL ERROR: in construct_command_line option #%d is invalid.\n",i);
				fprintf(stderr,"for argument %s\n", main_argv[i]);
				exit(EXIT_FAILURE);
			} /*end if*/
		} /*end if*/
	} /*end while*/

			/*--------------------------------------------------------------*/
			/* don;t allow salience to be run without fire spread		*/
			/* turn off for now for testing					*/
			/*--------------------------------------------------------------*/
			/*
			if (command_line[0].salience_flag && !command_line[0].firespread_flag) {
				fprintf(stderr,
                                        "FATAL ERROR: in construct_command_line salience set without fire spread.\n");
			exit(EXIT_FAILURE); }
			*/


	if ((command_line[0].stream_bgc_flag == 1) &&
		((command_line[0].stream_routing_flag != 1) || (command_line[0].grow_flag <= 0))) {
		fprintf(stderr, "FATAL ERROR: -strbgc needs stream routing (-str) and growth mode (-g)\n");
		exit(EXIT_FAILURE);
	}
	if ((command_line[0].stream_temp_flag == 1) && (command_line[0].stream_routing_flag != 1)) {
		fprintf(stderr, "FATAL ERROR: -strtemp needs stream routing (-str)\n");
		exit(EXIT_FAILURE);
	}

	/* FATES demography requires the carbon/growth engine (design doc 6.1) */
	if ((command_line[0].demog_flag > 0) && (command_line[0].grow_flag <= 0)) {
		fprintf(stderr, "FATAL ERROR: -demog requires the growth engine (-g)\n");
		exit(EXIT_FAILURE);
	}

	if ((command_line[0].fates_mgmtfile[0] != '\0') && (command_line[0].demog_flag != 3)) {
		fprintf(stderr, "FATAL ERROR: -demog_mgmt needs -demog <params> 3\n");
		exit(EXIT_FAILURE);
	}
	if (command_line[0].demog_litter_direct && (command_line[0].demog_flag != 3)) {
		fprintf(stderr, "FATAL ERROR: -demog_litter_direct needs -demog <params> 3\n");
		exit(EXIT_FAILURE);
	}
	/* -demog_ad (accelerated decomposition spin-up) also works with legacy vegetation (2026-11-13) */
	if (((command_line[0].demog_mic_rf != 1.0) || command_line[0].demog_mic_first || (command_line[0].demog_nit_k >= 0.0)
	     || (command_line[0].demog_dh_mult != 1.0))
	    && (command_line[0].demog_flag != 3)) {
		fprintf(stderr, "FATAL ERROR: -demog_mic_rf / -demog_mic_first / -demog_nit_k / -demog_denit_hot need -demog <params> 3\n");
		exit(EXIT_FAILURE);
	}
	if ((command_line[0].demog_ripdenit > 0.0) && (command_line[0].demog_flag == 0)) {
		fprintf(stderr, "FATAL ERROR: -demog_ripdenit is for FATES runs (needs -demog)\n");
		exit(EXIT_FAILURE);
	}
	if (command_line[0].demog_ripdenit > 0.0)
		fprintf(stderr, "riparian NO3 sink: %.3g of the NO3 entering stream reaches denitrified at channel entry (-demog_ripdenit)\n",
			command_line[0].demog_ripdenit);
	rhessys_lit_rf_mult = command_line[0].demog_mic_rf;
	rhessys_mic_first = command_line[0].demog_mic_first;
	rhessys_nit_k = command_line[0].demog_nit_k;
	rhessys_dh_mult = command_line[0].demog_dh_mult;
	rhessys_dh_s0 = command_line[0].demog_dh_s0;
	rhessys_dh_s1 = command_line[0].demog_dh_s1;
	if (rhessys_dh_mult != 1.0)
		fprintf(stderr, "FATES host: denitrification x 1 -> %.3g as root-zone saturation rises %.2f -> %.2f (-demog_denit_hot)\n",
			rhessys_dh_mult, rhessys_dh_s0, rhessys_dh_s1);
	rhessys_ad_f3 = command_line[0].demog_ad_f3;
	rhessys_ad_f4 = command_line[0].demog_ad_f4;
	if ((rhessys_ad_f3 != 1.0) || (rhessys_ad_f4 != 1.0))
		fprintf(stderr, "accelerated decomposition spin-up, soil3 x %.3g, soil4 x %.3g (-demog_ad)\n", rhessys_ad_f3, rhessys_ad_f4);
	if (command_line[0].demog_nit_k >= 0.0)
		fprintf(stderr, "FATES host: nitrification = %.3g /day x water x temperature x pH scalars x NH4 pool (-demog_nit_k)\n", command_line[0].demog_nit_k);
	if (command_line[0].demog_mic_rf != 1.0)
		fprintf(stderr, "FATES host: litter -> soil microbial respiration fractions x %.3g (-demog_mic_rf)\n", command_line[0].demog_mic_rf);
	if (command_line[0].demog_mic_first)
		fprintf(stderr, "FATES host: microbial immobilization served before plant uptake (-demog_mic_first)\n");
	if ((command_line[0].demog_wood_resp > 0.0) && (command_line[0].demog_flag != 3)) {
		fprintf(stderr, "FATAL ERROR: -demog_wood_resp needs -demog <params> 3\n");
		exit(EXIT_FAILURE);
	}
	if ((command_line[0].demog_restart == 1) && (command_line[0].demog_flag == 0)) {
		fprintf(stderr, "FATAL ERROR: -demog_restart needs -demog\n");
		exit(EXIT_FAILURE);
	}
	if ((command_line[0].fates_invfile[0] != '\0') && (command_line[0].demog_flag == 0)) {
		fprintf(stderr, "FATAL ERROR: -demog_inv needs -demog\n");
		exit(EXIT_FAILURE);
	}

	return(command_line);
} /*end construct_command_line*/
