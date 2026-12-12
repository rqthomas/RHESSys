/*--------------------------------------------------------------*/
/*								*/
/*	construct_stream_bgc_defaults				*/
/*								*/
/*	Reads the parameter file given with -strbgc <file> for	*/
/*	in-stream storage and processing (compute_stream_bgc.c).	*/
/*	Same key/value format as the other def files; missing	*/
/*	keys take the defaults below.				*/
/*								*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include "rhessys.h"
#include "params.h"
#include <string.h>

struct stream_bgc_defaults *construct_stream_bgc_defaults(char *filename)
{
	void *alloc(size_t, char *, char *);
	param *paramPtr = NULL;
	int paramCnt = 0;
	struct stream_bgc_defaults *p;

	p = (struct stream_bgc_defaults *) alloc(sizeof(struct stream_bgc_defaults),
		"stream_bgc_defaults", "construct_stream_bgc_defaults");
	printf("Reading %s\n", filename);
	paramPtr = readParamFile(&paramCnt, filename);

	p->theta    = getDoubleParam(&paramCnt, &paramPtr, "stream_theta", "%lf", 1.047, 1);     /* temperature coefficient */
	p->v_dep    = getDoubleParam(&paramCnt, &paramPtr, "stream_v_dep", "%lf", 10.0, 1);      /* m/day, POC/PON deposition */
	p->k_frag   = getDoubleParam(&paramCnt, &paramPtr, "stream_k_frag", "%lf", 0.01, 1);     /* 1/day at 20 C */
	p->e_max    = getDoubleParam(&paramCnt, &paramPtr, "stream_e_max", "%lf", 0.5, 1);       /* 1/day at bankfull */
	p->export_p = getDoubleParam(&paramCnt, &paramPtr, "stream_export_p", "%lf", 2.0, 1);    /* (DIM) */
	p->vf_DOM   = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOM", "%lf", 0.1, 1);      /* m/day */
	p->CUE      = getDoubleParam(&paramCnt, &paramPtr, "stream_CUE", "%lf", 0.3, 1);         /* (DIM) */
	p->CN_mic   = getDoubleParam(&paramCnt, &paramPtr, "stream_CN_mic", "%lf", 10.0, 1);     /* kgC/kgN */
	p->vf_N     = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_N", "%lf", 2.0, 1);        /* m/day */
	p->vf_denit = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_denit", "%lf", 0.1, 1);    /* m/day */
	p->f_mic    = getDoubleParam(&paramCnt, &paramPtr, "stream_f_mic", "%lf", 0.0, 1);       /* (DIM) microbial share of bed breakdown */
	p->frag_q_exp = getDoubleParam(&paramCnt, &paramPtr, "stream_frag_q_exp", "%lf", 0.0, 1); /* (DIM) bed breakdown x min(1, (Q/Q_bf)^exp); 0 = off */
	p->vf_nit   = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_nit", "%lf", 0.0, 1);      /* m/day, NH4 -> NO3 nitrification; 0 = off */
	/* two DOM pools (2026-11-06): labile = bed leachate + lat_DOM_labile_frac of the lateral load (vf_DOM),
	   refractory = the rest of the lateral load (vf_DOMr). Defaults (1, 0) = the single-pool model. */
	p->vf_DOMr  = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOMr", "%lf", 0.0, 1);     /* m/day */
	p->lat_DOM_labile_frac = getDoubleParam(&paramCnt, &paramPtr, "stream_lat_DOM_labile_frac", "%lf", 1.0, 1); /* (DIM) */
	if ((p->lat_DOM_labile_frac < 0.0) || (p->lat_DOM_labile_frac > 1.0)) {
		fprintf(stderr, "FATAL ERROR: stream_lat_DOM_labile_frac must be 0-1\n");
		exit(EXIT_FAILURE);
	}
	/* wetted width from hydraulic geometry, w = a Q^b (Q in m3/s; Leopold & Maddock 1953; e.g. Raymond et al.
	   2012: a 12.88, b 0.42) for the bed area of all in-stream processes; a = 0 (default): reach bottom_width */
	p->hg_width_a = getDoubleParam(&paramCnt, &paramPtr, "stream_hg_width_a", "%lf", 0.0, 1);  /* m (m3/s)^-b */
	p->hg_width_b = getDoubleParam(&paramCnt, &paramPtr, "stream_hg_width_b", "%lf", 0.42, 1); /* (DIM) */

	/* optional list of reaches inside a lake/reservoir (whitespace-separated reach IDs,
	   '#' starts a comment line): no in-stream processing there, loads pass through */
	p->num_lake_reaches = 0;
	p->lake_reaches = NULL;
	{
		char *lf = getStrParam(&paramCnt, &paramPtr, "stream_bgc_lake_reaches", "%s", "none", 1);
		if (strcmp(lf, "none") != 0) {
			FILE *f = fopen(lf, "r");
			char line[4096], *tk;
			int n = 0, cap = 64;
			if (f == NULL) {
				fprintf(stderr, "FATAL ERROR: cannot open stream_bgc_lake_reaches file %s\n", lf);
				exit(EXIT_FAILURE);
			}
			p->lake_reaches = (int *) malloc(cap * sizeof(int));
			while (fgets(line, sizeof(line), f) != NULL) {
				if (line[0] == '#') continue;
				for (tk = strtok(line, " \t\r\n,"); tk != NULL; tk = strtok(NULL, " \t\r\n,")) {
					if (n == cap) { cap *= 2; p->lake_reaches = (int *) realloc(p->lake_reaches, cap * sizeof(int)); }
					p->lake_reaches[n++] = atoi(tk);
				}
			}
			fclose(f);
			p->num_lake_reaches = n;
			printf("Stream bgc: %d lake/reservoir reaches pass loads through without processing (%s)\n", n, lf);
		}
	}

	/* benthic algae (periphyton), 2026-12-07: light-driven growth on the reach bed that assimilates NH4 + NO3.
	   Off unless stream_alg_Pmax > 0; light comes from -strtemp (shade x shortwave), so it needs -strtemp. */
	p->alg_Pmax   = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_Pmax", "%lf", 0.0, 1);    /* g C/m2/day at 20 C; 0 = off */
	p->alg_theta  = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_theta", "%lf", 1.07, 1);  /* QUAL2K default */
	p->alg_Ik     = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_Ik", "%lf", 8.0, 1);      /* mol PAR/m2/day */
	p->alg_K_N    = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_K_N", "%lf", 0.02, 1);    /* mg N/L */
	p->alg_Bmax   = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_Bmax", "%lf", 10.0, 1);   /* g C/m2 */
	p->alg_rg     = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_rg", "%lf", 0.3, 1);      /* (DIM) */
	p->alg_k_resp = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_k_resp", "%lf", 0.05, 1); /* 1/day at 20 C */
	p->alg_k_death= getDoubleParam(&paramCnt, &paramPtr, "stream_alg_k_death", "%lf", 0.05, 1);/* 1/day at 20 C */
	p->alg_e_max  = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_e_max", "%lf", 0.5, 1);   /* 1/day at bankfull */
	p->alg_CN     = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_CN", "%lf", 8.0, 1);      /* kgC/kgN */
	p->alg_ke     = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_ke", "%lf", 0.5, 1);      /* 1/m */
	p->alg_fixed_shade = getDoubleParam(&paramCnt, &paramPtr, "stream_alg_fixed_shade", "%lf", -1.0, 1); /* diagnostic; < 0 = off */
	if ((p->alg_Pmax < 0.0) || (p->alg_theta <= 0.0) || (p->alg_Ik <= 0.0) || (p->alg_K_N < 0.0) || (p->alg_Bmax <= 0.0)
	    || (p->alg_rg < 0.0) || (p->alg_rg >= 1.0) || (p->alg_k_resp < 0.0) || (p->alg_k_death < 0.0)
	    || (p->alg_e_max < 0.0) || (p->alg_CN <= 0.0) || (p->alg_ke < 0.0)) {
		fprintf(stderr, "FATAL ERROR: in %s stream_alg_* out of range (Pmax, K_N, k_resp, k_death, e_max, ke >= 0; "
			"theta, Ik, Bmax, CN > 0; 0 <= rg < 1)\n", filename);
		exit(EXIT_FAILURE);
	}

	if ((p->CUE < 0.0) || (p->CUE > 1.0) || (p->CN_mic <= 0.0) || (p->theta <= 0.0) || (p->f_mic < 0.0) || (p->f_mic > 1.0)
	    || (p->frag_q_exp < 0.0) || (p->vf_nit < 0.0)) {
		fprintf(stderr, "FATAL ERROR: in %s stream_CUE and stream_f_mic must be 0-1, stream_CN_mic and stream_theta > 0, "
			"stream_frag_q_exp and stream_vf_nit >= 0\n", filename);
		exit(EXIT_FAILURE);
	}
	if (paramPtr != NULL) free(paramPtr);
	return(p);
} /*end construct_stream_bgc_defaults*/
