/*--------------------------------------------------------------*/
/*								*/
/*	compute_stream_bgc					*/
/*								*/
/*	In-stream processing for one reach and day (-strbgc).	*/
/*	Loads in kg/day, streambed stores in kg.			*/
/*								*/
/*	Uptake-velocity (nutrient spiraling) model of the	*/
/*	FrAMES river-network N model (Wollheim et al. 2006 GRL	*/
/*	33 L06410; 2008 GBC 22 GB2026), with the uptake velocity	*/
/*	concept of the Stream Solute Workshop (1990, JNABS 9).	*/
/*	Each reach removes, the same day, a fraction		*/
/*	  R = 1 - exp(-vf fT / H_L),   H_L = Q / A_bed		*/
/*	of each dissolved or suspended input (upstream + lateral	*/
/*	+ products formed in the reach that day). There is no	*/
/*	water-column storage (CCR reaches flush in < 0.1 day).	*/
/*	  Q      outflow (m3/day), A_bed = w L wetted bed area,	*/
/*	  w      = a (Q m3/s)^b (Leopold & Maddock 1953; Raymond	*/
/*	           et al. 2012) or the reach bottom width (a = 0)	*/
/*	  fT     = Q10^((T - 20)/10), Q10 = 2 (Wollheim 2008)	*/
/*								*/
/*	Wollheim (2008) removes total N as one pool. To supply	*/
/*	the GLM-AED inflows the same removal form is applied per	*/
/*	pool, in this order (products join the next pool's input):	*/
/*	  suspended POC/PON, sediment  settle (v_dep, v_sed)	*/
/*	                               to the streambed		*/
/*	  refractory DOCr/DONr  mineralized (vf_DOMr; Wollheim	*/
/*	                        et al. 2015; Mineau et al. 2016)	*/
/*	  labile DOC/DON        mineralized (vf_DOC, vf_DON)	*/
/*	  (mineralized C -> CO2, N -> NH4 input)			*/
/*	  NH4                   nitrified to NO3 (vf_nit; LINX I,	*/
/*	                        Peterson et al. 2001)		*/
/*	  NO3                   denitrified (vf_denit; LINX II,	*/
/*	                        Mulholland et al. 2008)		*/
/*								*/
/*	Streambed stores (the only carried state), the two	*/
/*	particle classes of Webster et al. (1999): coarse (leaf	*/
/*	litter) and fine (FPOM) POC/PON, plus settled sediment.	*/
/*	Each day, before the water column:			*/
/*	  leaf breakdown k_frag fT -> frag_f_dom leached to labile	*/
/*	             DOC/DON, frag_f_resp of the C respired (N kept,	*/
/*	             immobilized), the rest (and the kept N) to FPOM	*/
/*	             (Petersen & Cummins 1974 budget in		*/
/*	             Anderson & Sedell 1979; Suberkropp et al. 2010)	*/
/*	  FPOM breakdown k_fpom fT -> respired (CO2, NH4)		*/
/*	  Eroded soil organic matter is mineral-associated: it	*/
/*	             moves with the sediment (v_sed, FPOM transport	*/
/*	             rate) and is not broken down in the channel.	*/
/*	             optionally x wetted bed share (Q/Q_bf)^b	*/
/*	  entrainment 1 - exp(-k'), k' = e_max (min(Q,Q_bf)/Q_bf)^p	*/
/*	             of the bed -> suspended input; p = 0 gives the	*/
/*	             particle spiraling of Newbold et al. (1991),	*/
/*	             Webster et al. (1999): constant transport rate k',	*/
/*	             deposition velocity v_dep (transport distance	*/
/*	             S_w = Q/(w v_dep), so 1 - exp(-L/S_w) settles).	*/
/*								*/
/*	Q <= 0 (dry reach): nothing leaves the reach. Suspended	*/
/*	inputs settle to their bed stores, there is no		*/
/*	entrainment, and dissolved inputs and products are held	*/
/*	(hold_*) and released into the next day with flow. Bed	*/
/*	breakdown goes on (leaves x wetted share = 0 when	*/
/*	stream_frag_wetted = 1). A daily mass balance (C, N, sediment) is	*/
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
			double CPOC_in, double CPON_in,                  /* suspended coarse POC/PON (leaves) from upstream */
			double FPOC_in, double FPON_in,                  /* suspended fine POC/PON (FPOM) from upstream */
			double SPOC_in, double SPON_in,                  /* sediment-bound soil OM from upstream + eroded (lateral) */
			double sed_in,                                   /* suspended sediment input (upstream + lateral), kg/day */
			double lat_POC, double lat_PON,                  /* leaf litter into the channel (to the streambed) */
			double Q, double Tstream,                        /* outflow m3/day, water temperature C */
			struct stream_bgc_defaults *p)
{
	double fT, w, A_bed, rr, fexpc, fexpf;
	double brkC, brkN, bDOC, bDON, bresC, bresN, bFC, bFN, fbrkC, fbrkN;
	double entC, entN, entFC, entFN, entS;
	double iCPOC, iCPON, iFPOC, iFPON, iSed, depC, depN, depFC, depFN, depS;
	double entSC, entSN, iSPOC, iSPON, depSC, depSN, fsed;
	double decCr, decNr, decC, decN, iDOC, iDON, iNH4, iNO3, nit, den;
	double C0, N0, S0, C1, N1, S1, resC, resN, resS;
	int dry = (Q <= STREAM_TINY);

	/* dissolved loads held while the reach was dry join the first day with flow */
	if (!dry) {
		NO3 += reach->hold_NO3;  NH4 += reach->hold_NH4;  DON += reach->hold_DON;
		DOC += reach->hold_DOC;  DONr += reach->hold_DONr; DOCr += reach->hold_DOCr;
		reach->hold_NO3 = reach->hold_NH4 = reach->hold_DON = 0.0;
		reach->hold_DOC = reach->hold_DONr = reach->hold_DOCr = 0.0;
	}

	/* bed and inputs at the start of the day, for the mass balance */
	C0 = reach->benthic_POC + reach->benthic_FPOC + reach->benthic_SPOC + lat_POC + CPOC_in + FPOC_in + SPOC_in + DOC + DOCr
		+ reach->hold_DOC + reach->hold_DOCr;
	N0 = reach->benthic_PON + reach->benthic_FPON + reach->benthic_SPON + lat_PON + CPON_in + FPON_in + SPON_in
		+ DON + DONr + NH4 + NO3 + reach->hold_DON + reach->hold_DONr + reach->hold_NH4 + reach->hold_NO3;
	S0 = reach->benthic_sed + sed_in;

	fT = pow(p->Q10, (Tstream - 20.0) / 10.0);
	/* wetted bed: hydraulic geometry (width shrinks with flow) or the channel bottom */
	if (p->hg_width_a > 0.0) w = (Q > 0.0) ? p->hg_width_a * pow(Q / 86400.0, p->hg_width_b) : 0.0;
	else w = reach->bottom_width;
	reach->w_wet = w;
	A_bed = w * reach->length;
	reach->H_L = (A_bed > 0.0) ? Q / A_bed : 0.0;

	/* 1a. coarse streambed store (leaves): litter in; breakdown k_frag fT split into leaching to labile
	   DOC/DON (frag_f_dom), microbial respiration (frag_f_resp; C to CO2, N to NH4) and the rest to FPOM */
	reach->benthic_POC += lat_POC;
	reach->benthic_PON += lat_PON;
	brkC = p->k_frag * fT * reach->benthic_POC;
	/* stream_frag_wetted = 1: only litter on the wetted part of the bed breaks down. With hydraulic-geometry
	   width w = a Q^b the wetted share of the bankfull bed is w(Q)/w(Q_bf) = (Q/Q_bf)^b (capped at 1) */
	if ((p->frag_wetted == 1) && (p->hg_width_a > 0.0) && (reach->Q_bf > 0.0)) {
		double wet = (Q > 0.0) ? pow(Q / reach->Q_bf, p->hg_width_b) : 0.0;
		if (wet < 1.0) brkC *= wet;
	}
	if (brkC > reach->benthic_POC) brkC = reach->benthic_POC;
	brkN = (reach->benthic_POC > 0.0) ? brkC * reach->benthic_PON / reach->benthic_POC : 0.0;
	if (brkN > reach->benthic_PON) brkN = reach->benthic_PON;
	if (brkN < 0.0) brkN = 0.0;
	reach->benthic_POC -= brkC;  reach->benthic_PON -= brkN;
	bDOC = p->frag_f_dom * brkC;   bDON = p->frag_f_dom * brkN;
	/* respiration removes C only: decomposing leaves retain (immobilize) N, so the N of the respired share
	   stays in the particulate residue that becomes FPOM (Kaushik & Hynes 1971; Webster & Benfield 1986) */
	bresC = p->frag_f_resp * brkC; bresN = 0.0;
	bFC = brkC - bDOC - bresC;     bFN = brkN - bDON;
	reach->benthic_FPOC += bFC;  reach->benthic_FPON += bFN;

	/* 1b. fine streambed store (FPOM): breakdown k_fpom fT, all respired (C to CO2, N to NH4) */
	fbrkC = p->k_fpom * fT;     /* daily rate, as for leaves (Webster et al. 1999 k) */
	if (fbrkC > 1.0) fbrkC = 1.0;
	fbrkN = fbrkC * reach->benthic_FPON;  fbrkC *= reach->benthic_FPOC;
	reach->benthic_FPOC -= fbrkC;  reach->benthic_FPON -= fbrkN;

	/* 1c. entrainment: first-order transport rate k' (1/day) over the day, k' = e (min(Q,Q_bf)/Q_bf)^p;
	   p = 0 is the particle spiraling of Newbold et al. (1991) / Webster et al. (1999). Sediment moves with FPOM */
	rr = (reach->Q_bf > 0.0) ? ((Q < reach->Q_bf) ? Q : reach->Q_bf) / reach->Q_bf : 0.0;
	fexpc = dry ? 0.0 : 1.0 - exp(-p->e_max * pow(rr, p->export_p));     /* no transport in a dry reach */
	fexpf = dry ? 0.0 : 1.0 - exp(-p->e_fpom * pow(rr, p->export_p));
	entC = fexpc * reach->benthic_POC;   entN = fexpc * reach->benthic_PON;
	entFC = fexpf * reach->benthic_FPOC; entFN = fexpf * reach->benthic_FPON;
	entS = fexpf * reach->benthic_sed;
	entSC = fexpf * reach->benthic_SPOC;  entSN = fexpf * reach->benthic_SPON;   /* soil OM moves with its sediment */
	reach->benthic_SPOC -= entSC;  reach->benthic_SPON -= entSN;
	reach->benthic_POC -= entC;   reach->benthic_PON -= entN;
	reach->benthic_FPOC -= entFC; reach->benthic_FPON -= entFN;
	reach->benthic_sed -= entS;

	/* 2. suspended coarse and fine POC/PON and sediment: deposition 1 - exp(-v_dep A_bed / Q) */
	iCPOC = CPOC_in + entC;   iCPON = CPON_in + entN;
	iFPOC = FPOC_in + entFC;  iFPON = FPON_in + entFN;  iSed = sed_in + entS;
	/* a dry reach keeps all suspended input on its bed */
	depC = dry ? iCPOC : iCPOC * removal(p->v_dep, 1.0, A_bed, Q);
	depN = dry ? iCPON : iCPON * removal(p->v_dep, 1.0, A_bed, Q);
	depFC = dry ? iFPOC : iFPOC * removal(p->v_dep_fpom, 1.0, A_bed, Q);
	depFN = dry ? iFPON : iFPON * removal(p->v_dep_fpom, 1.0, A_bed, Q);
	fsed = dry ? 1.0 : removal(p->v_sed, 1.0, A_bed, Q);
	depS = iSed * fsed;
	iSPOC = SPOC_in + entSC;  iSPON = SPON_in + entSN;
	depSC = iSPOC * fsed;     depSN = iSPON * fsed;
	reach->benthic_SPOC += depSC;  reach->benthic_SPON += depSN;
	reach->benthic_POC += depC;   reach->benthic_PON += depN;
	reach->benthic_FPOC += depFC; reach->benthic_FPON += depFN;
	reach->benthic_sed += depS;

	/* 3. refractory and labile DOM: mineralized (C to CO2, N to NH4); leaf leachate joins the labile pool */
	decCr = DOCr * removal(p->vf_DOMr, fT, A_bed, Q);
	decNr = DONr * removal(p->vf_DOMr, fT, A_bed, Q);
	iDOC = DOC + bDOC;  iDON = DON + bDON;
	decC = iDOC * removal(p->vf_DOC, fT, A_bed, Q);
	decN = iDON * removal(p->vf_DON, fT, A_bed, Q);

	/* 4. NH4 (input + mineralized + respired N): nitrification; 5. NO3 (input + nitrified N): denitrification */
	iNH4 = NH4 + decN + decNr + bresN + fbrkN;
	nit = iNH4 * removal(p->vf_nit, fT, A_bed, Q);
	iNO3 = NO3 + nit;
	den = iNO3 * removal(p->vf_denit, fT, A_bed, Q);

	/* outlet loads and diagnostics; POC_out/PON_out = coarse + fine */
	reach->CPOC_out = iCPOC - depC;  reach->CPON_out = iCPON - depN;
	reach->SPOC_out = iSPOC - depSC;  reach->SPON_out = iSPON - depSN;
	reach->POC_out = reach->CPOC_out + iFPOC - depFC + reach->SPOC_out;
	reach->PON_out = reach->CPON_out + iFPON - depFN + reach->SPON_out;
	reach->sediment_out = iSed - depS;
	reach->DOCr_out = DOCr - decCr; reach->DONr_out = DONr - decNr;
	reach->DOC_out = iDOC - decC;   reach->DON_out = iDON - decN;
	reach->NH4_out = iNH4 - nit;    reach->NO3_out = iNO3 - den;
	if (dry) {
		/* dry reach: dissolved loads (inputs and the day's products) are held, nothing is exported */
		reach->hold_NO3 += reach->NO3_out;   reach->hold_NH4 += reach->NH4_out;
		reach->hold_DON += reach->DON_out;   reach->hold_DOC += reach->DOC_out;
		reach->hold_DONr += reach->DONr_out; reach->hold_DOCr += reach->DOCr_out;
		reach->NO3_out = reach->NH4_out = reach->DON_out = reach->DOC_out = 0.0;
		reach->DONr_out = reach->DOCr_out = 0.0;
	}
	reach->POC_deposit = depC + depFC;  reach->POC_entrain = entC + entFC;
	reach->sed_deposit = depS;      reach->sed_entrain = entS;
	reach->Frag_C = brkC;           reach->Frag_N = brkN;
	reach->FPOM_prod_C = bFC;       reach->Bed_resp_C = bresC + fbrkC;
	reach->DOM_dec_C = decC + decCr;
	reach->DOMr_dec_C = decCr;
	reach->N_mineral = decN + decNr + bresN + fbrkN;
	reach->stream_CO2 = decC + decCr + bresC + fbrkC;
	reach->stream_nitrif = nit;
	reach->stream_denitrif = den;

	/* daily mass balance: start = end + outflow + losses */
	C1 = reach->benthic_POC + reach->benthic_FPOC + reach->benthic_SPOC + reach->POC_out + reach->DOC_out + reach->DOCr_out + reach->stream_CO2
		+ reach->hold_DOC + reach->hold_DOCr;
	N1 = reach->benthic_PON + reach->benthic_FPON + reach->benthic_SPON + reach->PON_out + reach->DON_out + reach->DONr_out
		+ reach->NH4_out + reach->NO3_out + den
		+ reach->hold_DON + reach->hold_DONr + reach->hold_NH4 + reach->hold_NO3;
	S1 = reach->benthic_sed + reach->sediment_out;
	resC = C0 - C1;  resN = N0 - N1;  resS = S0 - S1;
	if ((fabs(resC) > 1.0e-9 * (C0 + 1.0e-6)) || (fabs(resN) > 1.0e-9 * (N0 + 1.0e-6))
	    || (fabs(resS) > 1.0e-9 * (S0 + 1.0e-6)))
		fprintf(stderr, "WARNING: stream bgc mass balance reach %d: C %.3e N %.3e sediment %.3e kg\n",
			reach->reach_ID, resC, resN, resS);
	return;
} /*end compute_stream_bgc*/
