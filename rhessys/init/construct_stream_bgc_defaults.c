/*--------------------------------------------------------------*/
/*								*/
/*	construct_stream_bgc_defaults				*/
/*								*/
/*	Reads the parameter file given with -strbgc <file> for	*/
/*	in-stream processing (compute_stream_bgc.c).		*/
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

	/* uptake-velocity model of Wollheim et al. (2006, 2008); see compute_stream_bgc.c */
	p->Q10      = getDoubleParam(&paramCnt, &paramPtr, "stream_Q10", "%lf", 2.0, 1);         /* fT = Q10^((T-20)/10); Wollheim et al. 2008 */
	/* particle spiraling, two classes (Webster et al. 1999, Table 8, typical 2nd-order Coweeta stream):
	   leaves k 0.0098/d, k' 0.674/d, V_dep 2.56 cm/s; FPOM k 0.00104/d, k' 1.28/d, V_dep 0.116 cm/s.
	   Leaf breakdown split: 15% leaching (Petersen & Cummins 1974, in Anderson & Sedell 1979), 25% microbial
	   respiration (Suberkropp et al. 2010, Coweeta reference stream), rest FPOM */
	p->v_dep    = getDoubleParam(&paramCnt, &paramPtr, "stream_v_dep", "%lf", 2211.8, 1);    /* m/day, leaf (coarse) deposition */
	p->v_dep_fpom = getDoubleParam(&paramCnt, &paramPtr, "stream_v_dep_fpom", "%lf", 100.2, 1); /* m/day, FPOM deposition */
	p->e_fpom   = getDoubleParam(&paramCnt, &paramPtr, "stream_e_fpom", "%lf", 1.28, 1);     /* 1/day, FPOM transport rate */
	p->k_fpom   = getDoubleParam(&paramCnt, &paramPtr, "stream_k_fpom", "%lf", 0.00104, 1);  /* 1/day at 20 C, FPOM breakdown */
	p->frag_f_dom = getDoubleParam(&paramCnt, &paramPtr, "stream_frag_f_dom", "%lf", 0.15, 1);   /* (DIM) */
	p->frag_f_resp = getDoubleParam(&paramCnt, &paramPtr, "stream_frag_f_resp", "%lf", 0.25, 1); /* (DIM) */
	p->v_sed    = getDoubleParam(&paramCnt, &paramPtr, "stream_v_sed", "%lf", 0.0, 1);       /* m/day, suspended sediment settling; 0 = pass-through */
	p->k_frag   = getDoubleParam(&paramCnt, &paramPtr, "stream_k_frag", "%lf", 0.0098, 1);     /* 1/day at 20 C, leaf breakdown (Webster & Benfield 1986) */
	p->e_max    = getDoubleParam(&paramCnt, &paramPtr, "stream_e_max", "%lf", 0.674, 1);       /* 1/day at bankfull */
	p->export_p = getDoubleParam(&paramCnt, &paramPtr, "stream_export_p", "%lf", 0.0, 1);    /* (DIM) */
	{
		double vf_DOM = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOM", "%lf", 0.1, 1); /* m/day, default for both below */
		p->vf_DOC = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOC", "%lf", vf_DOM, 1);  /* m/day, labile DOC */
		p->vf_DON = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DON", "%lf", vf_DOM, 1);  /* m/day, labile DON */
	}
	p->vf_denit = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_denit", "%lf", 0.1, 1);    /* m/day; LINX II (Mulholland et al. 2008) */
	p->frag_wetted = getIntParam(&paramCnt, &paramPtr, "stream_frag_wetted", "%d", 0, 1);      /* 1 = breakdown x wetted bed share (Q/Q_bf)^hg_width_b */
	p->vf_nit   = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_nit", "%lf", 0.5, 1);      /* m/day, NH4 -> NO3; LINX I (Peterson et al. 2001) */
	/* two DOM pools: labile = bed leachate + lat_DOM_labile_frac of the lateral load (vf_DOC, vf_DON),
	   refractory = the rest of the lateral load (vf_DOMr). Defaults (1, 0) = one pool. */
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

	if ((p->Q10 <= 0.0) || (p->frag_wetted < 0) || (p->frag_wetted > 1) || (p->vf_nit < 0.0) || (p->vf_DOC < 0.0) || (p->vf_DON < 0.0)
	    || (p->vf_DOMr < 0.0) || (p->vf_denit < 0.0) || (p->v_dep < 0.0) || (p->v_sed < 0.0)
	    || (p->v_dep_fpom < 0.0) || (p->e_fpom < 0.0) || (p->k_fpom < 0.0) || (p->frag_f_dom < 0.0) || (p->frag_f_resp < 0.0)
	    || (p->frag_f_dom + p->frag_f_resp > 1.0)) {
		fprintf(stderr, "FATAL ERROR: in %s stream_Q10 must be > 0, the stream_vf_*, stream_v_*, stream_e_fpom, "
			"stream_k_fpom and stream_frag_f_* >= 0 with stream_frag_f_dom + stream_frag_f_resp <= 1, and "
			"stream_frag_wetted 0 or 1\n", filename);
		exit(EXIT_FAILURE);
	}
	if (paramPtr != NULL) free(paramPtr);
	return(p);
} /*end construct_stream_bgc_defaults*/
