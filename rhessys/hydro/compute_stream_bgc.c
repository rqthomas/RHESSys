/*--------------------------------------------------------------*/
/*								*/
/*	compute_stream_bgc					*/
/*								*/
/*	In-stream processing for one reach and day (-strbgc).	*/
/*	Loads in kg/day.					*/
/*								*/
/*	Uptake-velocity (nutrient spiraling) model of the	*/
/*	FrAMES river-network N model (Wollheim et al. 2006 GRL	*/
/*	33 L06410; 2008 GBC 22 GB2026), with the uptake velocity	*/
/*	concept of the Stream Solute Workshop (1990, JNABS 9).	*/
/*	Each reach removes, the same day, a fraction		*/
/*	  R = 1 - exp(-vf fT / H_L),   H_L = Q / A_bed		*/
/*	of each dissolved input (upstream + lateral + products	*/
/*	formed in the reach that day). There is no water-column	*/
/*	storage (CCR reaches flush in < 0.1 day).		*/
/*	  Q      outflow (m3/day), A_bed = w L wetted bed area,	*/
/*	  w      = a (Q m3/s)^b (Leopold & Maddock 1953; Raymond	*/
/*	           et al. 2012) or the reach bottom width (a = 0)	*/
/*	  fT     = Q10^((T - 20)/10), Q10 = 2 (Wollheim 2008)	*/
/*								*/
/*	Wollheim (2008) removes total N as one pool. To supply	*/
/*	the GLM-AED inflows the same removal form is applied per	*/
/*	pool, in this order (products join the next pool's input):	*/
/*	  refractory DOCr/DONr  mineralized (vf_DOMr; Wollheim	*/
/*	                        et al. 2015; Mineau et al. 2016)	*/
/*	  labile DOC/DON        mineralized (vf_DOC, vf_DON)	*/
/*	  (mineralized C -> CO2, N -> NH4 input)			*/
/*	  NH4                   nitrified to NO3 (vf_nit; LINX I,	*/
/*	                        Peterson et al. 2001)		*/
/*	  NO3                   denitrified (vf_denit; LINX II,	*/
/*	                        Mulholland et al. 2008)		*/
/*								*/
/*	Q <= 0 (dry reach): nothing leaves the reach. Dissolved	*/
/*	inputs and products are held (hold_*) and released into	*/
/*	the next day with flow. A daily mass balance (C, N) is	*/
/*	checked and reported on stderr if it does not close.	*/
/*								*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <math.h>
#include "rhessys.h"

#define STREAM_TINY 1.0e-9

/* 1 if the reach is listed as inside a lake/reservoir (no in-stream processing) */
int stream_bgc_is_lake(int reach_ID, struct stream_bgc_defaults *p)
{
	int i;
	if ((p == NULL) || (p->num_lake_reaches <= 0)) return(0);
	for (i = 0; i < p->num_lake_reaches; i++)
		if (p->lake_reaches[i] == reach_ID) return(1);
	return(0);
}

/* share of a reach input removed the same day: 1 - exp(-v fT A_bed / Q) */
static double removal(double v, double fT, double A_bed, double Q)
{
	if ((Q <= STREAM_TINY) || (v <= 0.0) || (A_bed <= 0.0)) return(0.0);
	return(1.0 - exp(-v * fT * A_bed / Q));
}

void compute_stream_bgc(struct stream_network_object *reach,
			double NO3, double NH4, double DON, double DOC,   /* inputs (upstream + lateral), kg/day; DON/DOC = labile pool */
			double DONr, double DOCr,                         /* refractory DOM inputs (upstream + lateral), kg/day */
			double Q, double Tstream,                        /* outflow m3/day, water temperature C */
			struct stream_bgc_defaults *p)
{
	double fT, w, A_bed;
	double decCr, decNr, decC, decN, iNH4, iNO3, nit, den;
	double C0, N0, C1, N1, resC, resN;
	int dry = (Q <= STREAM_TINY);

	/* dissolved loads held while the reach was dry join the first day with flow */
	if (!dry) {
		NO3 += reach->hold_NO3;  NH4 += reach->hold_NH4;  DON += reach->hold_DON;
		DOC += reach->hold_DOC;  DONr += reach->hold_DONr; DOCr += reach->hold_DOCr;
		reach->hold_NO3 = reach->hold_NH4 = reach->hold_DON = 0.0;
		reach->hold_DOC = reach->hold_DONr = reach->hold_DOCr = 0.0;
	}

	/* inputs at the start of the day, for the mass balance */
	C0 = DOC + DOCr + reach->hold_DOC + reach->hold_DOCr;
	N0 = DON + DONr + NH4 + NO3 + reach->hold_DON + reach->hold_DONr + reach->hold_NH4 + reach->hold_NO3;

	fT = pow(p->Q10, (Tstream - 20.0) / 10.0);
	/* wetted bed: hydraulic geometry (width shrinks with flow) or the channel bottom */
	if (p->hg_width_a > 0.0) w = (Q > 0.0) ? p->hg_width_a * pow(Q / 86400.0, p->hg_width_b) : 0.0;
	else w = reach->bottom_width;
	reach->w_wet = w;
	A_bed = w * reach->length;
	reach->H_L = (A_bed > 0.0) ? Q / A_bed : 0.0;

	/* 1. refractory and labile DOM: mineralized (C to CO2, N to NH4) */
	decCr = DOCr * removal(p->vf_DOMr, fT, A_bed, Q);
	decNr = DONr * removal(p->vf_DOMr, fT, A_bed, Q);
	decC = DOC * removal(p->vf_DOC, fT, A_bed, Q);
	decN = DON * removal(p->vf_DON, fT, A_bed, Q);

	/* 2. NH4 (input + mineralized N): nitrification; 3. NO3 (input + nitrified N): denitrification */
	iNH4 = NH4 + decN + decNr;
	nit = iNH4 * removal(p->vf_nit, fT, A_bed, Q);
	iNO3 = NO3 + nit;
	den = iNO3 * removal(p->vf_denit, fT, A_bed, Q);

	/* outlet loads and diagnostics */
	reach->DOCr_out = DOCr - decCr; reach->DONr_out = DONr - decNr;
	reach->DOC_out = DOC - decC;    reach->DON_out = DON - decN;
	reach->NH4_out = iNH4 - nit;    reach->NO3_out = iNO3 - den;
	if (dry) {
		/* dry reach: dissolved loads (inputs and the day's products) are held, nothing is exported */
		reach->hold_NO3 += reach->NO3_out;   reach->hold_NH4 += reach->NH4_out;
		reach->hold_DON += reach->DON_out;   reach->hold_DOC += reach->DOC_out;
		reach->hold_DONr += reach->DONr_out; reach->hold_DOCr += reach->DOCr_out;
		reach->NO3_out = reach->NH4_out = reach->DON_out = reach->DOC_out = 0.0;
		reach->DONr_out = reach->DOCr_out = 0.0;
	}
	reach->DOM_dec_C = decC + decCr;
	reach->DOMr_dec_C = decCr;
	reach->N_mineral = decN + decNr;
	reach->stream_CO2 = decC + decCr;
	reach->stream_nitrif = nit;
	reach->stream_denitrif = den;

	/* daily mass balance: start = end + outflow + losses */
	C1 = reach->DOC_out + reach->DOCr_out + reach->stream_CO2 + reach->hold_DOC + reach->hold_DOCr;
	N1 = reach->DON_out + reach->DONr_out + reach->NH4_out + reach->NO3_out + den
		+ reach->hold_DON + reach->hold_DONr + reach->hold_NH4 + reach->hold_NO3;
	resC = C0 - C1;  resN = N0 - N1;
	if ((fabs(resC) > 1.0e-9 * (C0 + 1.0e-6)) || (fabs(resN) > 1.0e-9 * (N0 + 1.0e-6)))
		fprintf(stderr, "WARNING: stream bgc mass balance reach %d: C %.3e N %.3e kg\n",
			reach->reach_ID, resC, resN);
	return;
} /*end compute_stream_bgc*/
