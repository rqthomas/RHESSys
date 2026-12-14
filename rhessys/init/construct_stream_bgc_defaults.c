/*--------------------------------------------------------------*/
/*								*/
/*	construct_stream_bgc_defaults				*/
/*								*/
/*	Reads the parameter file given with -strbgc <file> for	*/
/*	in-stream processing (compute_stream_bgc.c). Same	*/
/*	key/value format as the other def files; missing keys	*/
/*	take the defaults below.				*/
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
	{
		double vf_DOM = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOM", "%lf", 0.1, 1); /* m/day, default for both below */
		p->vf_DOC = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DOC", "%lf", vf_DOM, 1);  /* m/day, labile DOC */
		p->vf_DON = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_DON", "%lf", vf_DOM, 1);  /* m/day, labile DON */
	}
	p->vf_denit = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_denit", "%lf", 0.1, 1);    /* m/day; LINX II (Mulholland et al. 2008) */
	p->vf_nit   = getDoubleParam(&paramCnt, &paramPtr, "stream_vf_nit", "%lf", 0.5, 1);      /* m/day, NH4 -> NO3; LINX I (Peterson et al. 2001) */
	/* two DOM pools: labile = lat_DOM_labile_frac of the lateral load (vf_DOC, vf_DON), refractory = the
	   rest of the lateral load (vf_DOMr). Defaults (1, 0) = one pool. */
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

	if ((p->Q10 <= 0.0) || (p->vf_nit < 0.0) || (p->vf_DOC < 0.0) || (p->vf_DON < 0.0)
	    || (p->vf_DOMr < 0.0) || (p->vf_denit < 0.0)) {
		fprintf(stderr, "FATAL ERROR: in %s stream_Q10 must be > 0 and the stream_vf_* >= 0\n", filename);
		exit(EXIT_FAILURE);
	}
	if (paramPtr != NULL) free(paramPtr);
	return(p);
} /*end construct_stream_bgc_defaults*/
