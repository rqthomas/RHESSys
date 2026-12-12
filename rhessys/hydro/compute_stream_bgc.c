/*--------------------------------------------------------------*/
/*								*/
/*	compute_stream_bgc					*/
/*								*/
/*	In-stream storage and processing for one reach and day	*/
/*	(only with -strbgc). Loads in kg/day, stores in kg.	*/
/*								*/
/*	Water column: each reach is a well-mixed store of water	*/
/*	volume V = A x length (A = alfa Q^0.6, the kinematic-wave	*/
/*	cross-section) holding NO3, NH4, DON, DOC and suspended	*/
/*	POC/PON (state). Each day a store with start mass M0	*/
/*	receives its inputs I as a steady inflow and loses mass to	*/
/*	outflow (rate r = Q/V) and a first-order process (rate k)	*/
/*	- exact solution of dM/dt = I - (r + k) M over the day:	*/
/*	  M1 = M0 e^-(r+k) + I (1 - e^-(r+k)) / (r+k)		*/
/*	  loss M0 + I - M1, split r : k into outflow : process.	*/
/*	High flow (V/Q << 1 day) passes everything through the	*/
/*	same day; slow reaches hold and process mass for days.	*/
/*	Process rates k = v fT A_bed / V (v uptake/settling		*/
/*	velocity, m/day; A_bed = bottom width x length):		*/
/*	  suspended POC/PON settle (v_dep) to the streambed store;	*/
/*	  DOC/DON decompose (vf_DOM); NO3 denitrifies (vf_denit);	*/
/*	  NH4 nitrifies to NO3 (vf_nit, default 0 = off).		*/
/*	Streambed store (benthic POC/PON): leaf litter in the	*/
/*	channel; breakdown (k_frag) - a share 1 - f_mic to DOC/DON	*/
/*	(fragmentation/leaching) and f_mic decomposed in place by	*/
/*	attached microbes (below) - and entrainment			*/
/*	e_max (Q/Q_bf)^p to suspended POC are inputs to the water	*/
/*	column; settled POC and microbial biomass return to it.	*/
/*	Attached microbes (leaf packs): keep CUE x C at CN_mic on	*/
/*	the bed, respire the rest; N surplus -> NH4, N deficit	*/
/*	immobilized from NH4 then NO3 in the reach water out of	*/
/*	what the DOM microbes leave of the same uptake share; if	*/
/*	short, only that part is processed (Bed_N_limit) and the	*/
/*	rest stays on the bed. N-poor autumn leaves (C:N >		*/
/*	CN_mic/CUE) draw N from the water; N-rich bed releases it.	*/
/*	Decomposed DOM: microbes keep CUE x C as biomass at C:N	*/
/*	CN_mic (-> streambed), respire the rest; N surplus -> NH4	*/
/*	store; N deficit immobilized from NH4 then NO3 in the reach	*/
/*	water (at most the uptake share kN/(r+kN) of what passed	*/
/*	through, kN = vf_N fT A_bed/V), otherwise			*/
/*	the decomposition rate is scaled (N_limit) and the DOC/DON	*/
/*	stores recomputed, so unused DOM flows on.			*/
/*	Two DOM pools (2026-11-06): labile DOC/DON (bed leachate	*/
/*	+ stream_lat_DOM_labile_frac of the lateral load; vf_DOM)	*/
/*	and refractory DOCr/DONr (rest of the lateral load;	*/
/*	vf_DOMr), after the reactivity classes of Mineau et al.	*/
/*	(2016) and Wollheim et al. (2015). Both feed the same	*/
/*	microbes (CUE, CN_mic, N limitation). Defaults (1, 0)	*/
/*	give the single-pool model.				*/
/*	Bed area A_bed = w x length, w = stream_hg_width_a	*/
/*	(Q m3/s)^stream_hg_width_b (hydraulic geometry, Leopold &	*/
/*	Maddock 1953) when a > 0, else the reach bottom_width.	*/
/*	fT = theta^(Tstream - 20); Tstream is the reach water	*/
/*	temperature from the caller (-strtemp T_mean, else	*/
/*	max(2.99 + 0.72 Tair, 0)).				*/
/*	Benthic algae (2026-12-07; off unless stream_alg_Pmax > 0):	*/
/*	biomass alg_C/alg_N on the bed (state); light-, DIN- and	*/
/*	space-limited photosynthesis under the riparian shade of	*/
/*	-strtemp (light_surf) assimilates NH4 then NO3 (step 5);	*/
/*	scour, death (to the streambed store) and basal respiration	*/
/*	(N to NH4) act on the start-of-day biomass (step 1b).		*/
/*								*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <math.h>
#include "rhessys.h"

#define STREAM_TINY 1.0e-9

/* one water-column store over a day: start mass *Ms, input Iin (kg/day), outflow
   rate r and process rate k (1/day); r < 0 means no water left to hold mass
   (everything flows out). Returns outflow; *proc gets the processed mass. */
static double store_step(double *Ms, double Iin, double r, double k, double *proc)
{
	double lam, e, M1, loss;
	*proc = 0.0;
	if (r < 0.0) {			/* flush: no storage */
		double out = *Ms + Iin;
		*Ms = 0.0;
		return(out);
	}
	lam = r + k;
	if (lam <= STREAM_TINY) {	/* no outflow, no processing: hold */
		*Ms += Iin;
		return(0.0);
	}
	e = exp(-lam);
	M1 = (*Ms) * e + Iin * (1.0 - e) / lam;
	if (M1 < 0.0) M1 = 0.0;
	loss = *Ms + Iin - M1;
	if (loss < 0.0) loss = 0.0;
	*Ms = M1;
	*proc = loss * k / lam;
	return(loss * r / lam);
}

/* labile and refractory DOC/DON stores over a day from start masses M0[4] (DOC, DON, DOCr, DONr) and inputs
   in[4], decomposition rates kl (labile) and kr (refractory) both scaled by nlim; sets the stores, out[4]
   (outflow) and dec[4] (decomposed) */
static void dom_step(struct stream_network_object *reach, const double M0[4], const double in[4],
		     double r, double kl, double kr, double nlim, double out[4], double dec[4])
{
	reach->wc_DOC = M0[0];  reach->wc_DON = M0[1];  reach->wc_DOCr = M0[2];  reach->wc_DONr = M0[3];
	out[0] = store_step(&(reach->wc_DOC), in[0], r, kl * nlim, &dec[0]);
	out[1] = store_step(&(reach->wc_DON), in[1], r, kl * nlim, &dec[1]);
	out[2] = store_step(&(reach->wc_DOCr), in[2], r, kr * nlim, &dec[2]);
	out[3] = store_step(&(reach->wc_DONr), in[3], r, kr * nlim, &dec[3]);
}

/* immobilize amount (kg N) from the reach water: NH4 first, then NO3, out of the
   outflow and the store in proportion (uptake lowers both what leaves and what stays) */
static void take_N(struct stream_network_object *reach, double *outNH4, double *outNO3, double amount)
{
	double tNH4 = *outNH4 + reach->wc_NH4, tNO3 = *outNO3 + reach->wc_NO3, f, take;
	if (amount <= 0.0) return;
	take = (amount < tNH4) ? amount : tNH4;
	if ((tNH4 > 0.0) && (take > 0.0)) { f = 1.0 - take / tNH4; *outNH4 *= f; reach->wc_NH4 *= f; }
	take = amount - take;
	if (take > tNO3) take = tNO3;
	if ((tNO3 > 0.0) && (take > 0.0)) { f = 1.0 - take / tNO3; *outNO3 *= f; reach->wc_NO3 *= f; }
}

/* 1 if the reach is listed as inside a lake/reservoir (no in-stream processing) */
int stream_bgc_is_lake(int reach_ID, struct stream_bgc_defaults *p)
{
	int i;
	if ((p == NULL) || (p->num_lake_reaches <= 0)) return(0);
	for (i = 0; i < p->num_lake_reaches; i++)
		if (p->lake_reaches[i] == reach_ID) return(1);
	return(0);
}

void compute_stream_bgc(struct stream_network_object *reach,
			double NO3, double NH4, double DON, double DOC,   /* water-column inputs (upstream + lateral), kg/day; DON/DOC = labile pool */
			double DONr, double DOCr,                         /* refractory DOM inputs (upstream + lateral), kg/day */
			double POC_in, double PON_in,                    /* suspended POC/PON inputs (upstream + eroded sediment) */
			double lat_POC, double lat_PON,                  /* leaf litter into the channel (to the streambed) */
			double Q, double V, double Tstream,              /* outflow m3/day, water volume m3, water temperature C */
			struct stream_bgc_defaults *p)
{
	double fT, A_bed, r, kdep, kdec, kdecr, kden, kN, fN, knit, nit, w;
	double M0[4], din[4], dout[4], ddec[4];
	double fragC, fragN, fexp, entC, entN, rr;
	double outNO3, outNH4, outDON, outDOC, outPOC, outPON;
	double depC, depN, decC, decN, den;
	double netN, need, supply, nlim, immob, bioC, bioN;
	double brkC, brkN, micC, micN, supply_tot, netNb, needb, availb, fb;

	fT = pow(p->theta, Tstream - 20.0);
	/* bed width for processing: hydraulic geometry (wetted width shrinks with flow) or the channel bottom */
	if (p->hg_width_a > 0.0) w = (Q > 0.0) ? p->hg_width_a * pow(Q / 86400.0, p->hg_width_b) : 0.0;
	else w = reach->bottom_width;
	reach->w_wet = w;
	A_bed = w * reach->length;
	reach->V_water = V;

	/* water-column turnover and process rates (1/day) */
	if (Q <= STREAM_TINY) r = 0.0;                /* no flow: hold */
	else if (V <= STREAM_TINY) r = -1.0;          /* flow but no stored water: pass through */
	else r = Q / V;
	if (V > STREAM_TINY) {
		kdep = p->v_dep * fT * A_bed / V;
		kdec = p->vf_DOM * fT * A_bed / V;
		kdecr = p->vf_DOMr * fT * A_bed / V;
		kden = p->vf_denit * fT * A_bed / V;
		kN = p->vf_N * fT * A_bed / V;
		knit = p->vf_nit * fT * A_bed / V;
	} else kdep = kdec = kdecr = kden = kN = knit = 0.0;

	/* 1. streambed store: leaf litter in, fragmentation and entrainment out */
	reach->benthic_POC += lat_POC;
	reach->benthic_PON += lat_PON;
	brkC = p->k_frag * fT * reach->benthic_POC;
	/* optional wetness scaling (stream_frag_q_exp > 0): breakdown x min(1, (Q/Q_bf)^exp), so at
	   low flow, when most of the bed leaf store is out of the water, little leaches into the
	   small water volume (otherwise a fixed DOC load into a near-dry reach gives > 100 mg/L) */
	if ((p->frag_q_exp > 0.0) && (reach->Q_bf > 0.0)) {
		double wet = (Q > 0.0) ? pow(Q / reach->Q_bf, p->frag_q_exp) : 0.0;
		if (wet < 1.0) brkC *= wet;
	}
	if (brkC > reach->benthic_POC) brkC = reach->benthic_POC;
	brkN = (reach->benthic_POC > 0.0) ? brkC * reach->benthic_PON / reach->benthic_POC : 0.0;
	if (brkN > reach->benthic_PON) brkN = reach->benthic_PON;
	if (brkN < 0.0) brkN = 0.0;
	/* share f_mic is set aside for the attached microbes (step 4b), the rest fragments to DOM */
	micC = p->f_mic * brkC;  micN = p->f_mic * brkN;
	fragC = brkC - micC;     fragN = brkN - micN;
	reach->benthic_POC -= brkC;  reach->benthic_PON -= brkN;
	rr = (reach->Q_bf > 0.0) ? ((Q < reach->Q_bf) ? Q : reach->Q_bf) / reach->Q_bf : 0.0;
	fexp = p->e_max * pow(rr, p->export_p);
	if (fexp > 1.0) fexp = 1.0;
	entC = fexp * reach->benthic_POC;  entN = fexp * reach->benthic_PON;
	reach->benthic_POC -= entC;  reach->benthic_PON -= entN;

	/* 1b. benthic algae (stream_alg_Pmax > 0): losses of the start-of-day biomass - scour
	   e_max_alg (Q/Q_bf)^export_p to suspended POC/PON (joins the entrained load), death to the
	   streambed store, basal respiration (C to CO2, N to NH4); shares scaled to <= 1 */
	reach->alg_GPP = reach->alg_N_uptake = reach->alg_resp = 0.0;
	reach->alg_death_C = reach->alg_scour_C = 0.0;
	reach->alg_PAR = reach->alg_fL = reach->alg_fN = 0.0;
	if ((p->alg_Pmax > 0.0) && (reach->alg_C > 0.0)) {
		double fTa = pow(p->alg_theta, Tstream - 20.0);
		double fsc = p->alg_e_max * pow(rr, p->export_p), fde = p->alg_k_death * fTa, fre = p->alg_k_resp * fTa;
		double ftot = fsc + fde + fre, cn, scC, deC, reC;
		if (ftot > 1.0) { fsc /= ftot;  fde /= ftot;  fre /= ftot; }
		cn = reach->alg_N / reach->alg_C;          /* kgN/kgC */
		scC = fsc * reach->alg_C;  deC = fde * reach->alg_C;  reC = fre * reach->alg_C;
		reach->alg_C -= scC + deC + reC;
		reach->alg_N -= cn * (scC + deC + reC);
		if (reach->alg_C < 0.0) reach->alg_C = 0.0;
		if (reach->alg_N < 0.0) reach->alg_N = 0.0;
		entC += scC;  entN += cn * scC;
		reach->benthic_POC += deC;  reach->benthic_PON += cn * deC;
		reach->wc_NH4 += cn * reC;
		reach->alg_scour_C = scC;  reach->alg_death_C = deC;  reach->alg_resp = reC;
	}

	/* 2. water-column stores: inflow, outflow and first-order processes */
	outPOC = store_step(&(reach->wc_POC), POC_in + entC, r, kdep, &depC);
	outPON = store_step(&(reach->wc_PON), PON_in + entN, r, kdep, &depN);
	/* DOM: bed leachate joins the labile pool */
	M0[0] = reach->wc_DOC;  M0[1] = reach->wc_DON;  M0[2] = reach->wc_DOCr;  M0[3] = reach->wc_DONr;
	din[0] = DOC + fragC;  din[1] = DON + fragN;  din[2] = DOCr;  din[3] = DONr;
	dom_step(reach, M0, din, r, kdec, kdecr, 1.0, dout, ddec);
	decC = ddec[0] + ddec[2];  decN = ddec[1] + ddec[3];
	/* NH4 first: nitrification (vf_nit) is its first-order process; the nitrified N joins
	   the same day's NO3 input (then flows out or is stored and denitrified like any NO3) */
	outNH4 = store_step(&(reach->wc_NH4), NH4, r, knit, &nit);
	outNO3 = store_step(&(reach->wc_NO3), NO3 + nit, r, kden, &den);

	/* 3. settled POC/PON to the streambed */
	reach->benthic_POC += depC;  reach->benthic_PON += depN;

	/* N available to microbes (DOM and streambed) during the day: the uptake share of
	   all NH4 + NO3 in the reach water (what flowed out plus what is stored), uptake
	   (rate kN) competing with outflow like the other processes */
	if ((r < 0.0) || (V <= STREAM_TINY)) fN = 0.0;
	else if (r + kN > STREAM_TINY) fN = kN / (r + kN) * (1.0 - exp(-(r + kN)));
	else fN = 0.0;
	supply_tot = fN * (outNH4 + reach->wc_NH4 + outNO3 + reach->wc_NO3);

	/* 4. decomposed DOM: microbial stoichiometry, N limitation */
	netN = decN - p->CUE * decC / p->CN_mic;
	nlim = 1.0;  immob = 0.0;  reach->N_mineral = 0.0;
	if (netN >= 0.0) {
		reach->wc_NH4 += netN;              /* net mineralization */
		reach->N_mineral = netN;
	} else {
		need = -netN;
		supply = supply_tot;
		if (supply < need) {
			/* N-limited: slow decomposition (rate kdec x nlim) and redo the
			   DOC/DON stores, so DOM that microbes cannot use flows on
			   (a few passes: the slower rate changes the decomposed amount) */
			int it;
			nlim = (need > 0.0) ? supply / need : 1.0;
			for (it = 0; it < 4; it++) {
				dom_step(reach, M0, din, r, kdec, kdecr, nlim, dout, ddec);
				decC = ddec[0] + ddec[2];  decN = ddec[1] + ddec[3];
				need = p->CUE * decC / p->CN_mic - decN;
				if ((need <= supply) || (need <= 0.0)) break;
				nlim *= supply / need;
			}
			if (need > supply) {   /* remaining small excess: return it to the store */
				double f = (need > 0.0) ? supply / need : 1.0;
				reach->wc_DOC += (1.0 - f) * ddec[0];  reach->wc_DON += (1.0 - f) * ddec[1];
				reach->wc_DOCr += (1.0 - f) * ddec[2];  reach->wc_DONr += (1.0 - f) * ddec[3];
				ddec[0] *= f;  ddec[1] *= f;  ddec[2] *= f;  ddec[3] *= f;
				decC *= f;  decN *= f;  need = supply;
				nlim *= f;
			}
			if (need < 0.0) need = 0.0;
		}
		immob = need;
		take_N(reach, &outNH4, &outNO3, immob);
	}
	bioC = p->CUE * decC;
	bioN = bioC / p->CN_mic;               /* = decN + immob - mineral */
	reach->benthic_POC += bioC;  reach->benthic_PON += bioN;

	/* 4b. streambed breakdown by attached microbes (share f_mic of step 1) */
	reach->Bed_N_mineral = 0.0;  reach->Bed_N_immob = 0.0;  reach->Bed_N_limit = 1.0;
	netNb = micN - p->CUE * micC / p->CN_mic;
	if (netNb >= 0.0) {
		reach->wc_NH4 += netNb;            /* N-rich bed material: net mineralization */
		reach->Bed_N_mineral = netNb;
	} else {
		needb = -netNb;
		availb = supply_tot - immob;       /* what the DOM microbes left of the uptake share */
		if (availb < 0.0) availb = 0.0;
		fb = (needb > availb) ? availb / needb : 1.0;
		if (fb < 1.0) {                    /* N-limited: the unprocessed part stays on the bed */
			reach->benthic_POC += (1.0 - fb) * micC;
			reach->benthic_PON += (1.0 - fb) * micN;
			micC *= fb;  micN *= fb;  needb *= fb;
		}
		take_N(reach, &outNH4, &outNO3, needb);
		reach->Bed_N_immob = needb;
		reach->Bed_N_limit = fb;
	}
	reach->benthic_POC += p->CUE * micC;   /* attached microbial biomass */
	reach->benthic_PON += p->CUE * micC / p->CN_mic;   /* = micN + immob - mineral */
	reach->Bed_mic_C = micC;

	/* 5. benthic algae growth (stream_alg_Pmax > 0): gross photosynthesis per m2 of wetted bed
	     P = Pmax fTa tanh(PAR/Ik) DIN/(DIN + K_N) (1 - B/Bmax)   (zero-order growth with space
	   limitation, as QUAL2K bottom algae; Chapra et al.), PAR at the bed = 0.45 x 4.57 mol/MJ x
	   (1 - 0.06 albedo) x shortwave below the riparian canopy (-strtemp light_surf) x exp(-ke depth),
	   DIN = today's outflow NH4 + NO3 concentration (after the microbes). A share rg is respired;
	   the rest becomes biomass at C:N alg_CN, assimilating NH4 then NO3 from the reach water
	   (at most what is there - then photosynthesis is scaled down). */
	if ((p->alg_Pmax > 0.0) && (A_bed > 0.0)) {
		double fTa = pow(p->alg_theta, Tstream - 20.0), depth, par, fL, fNa, c, B, fB, gpp, grow, needN, avail;
		depth = (V > STREAM_TINY) ? V / A_bed : 0.0;
		par = ((p->alg_fixed_shade >= 0.0) ? (1.0 - p->alg_fixed_shade) * reach->Kdown_open : reach->light_surf)
			/ 1000.0 * (1.0 - 0.06) * 0.45 * 4.57 * exp(-p->alg_ke * depth);
		fL = tanh(par / p->alg_Ik);
		if (Q > STREAM_TINY) c = (outNH4 + outNO3) / Q * 1000.0;          /* kg/m3 -> mg/L */
		else if (V > STREAM_TINY) c = (reach->wc_NH4 + reach->wc_NO3) / V * 1000.0;
		else c = 0.0;
		fNa = (c + p->alg_K_N > 0.0) ? c / (c + p->alg_K_N) : 0.0;
		B = reach->alg_C * 1000.0 / A_bed;                                  /* g C/m2 */
		fB = 1.0 - B / p->alg_Bmax;
		if (fB < 0.0) fB = 0.0;
		gpp = p->alg_Pmax * fTa * fL * fNa * fB * A_bed / 1000.0;          /* kg C/day */
		grow = (1.0 - p->alg_rg) * gpp;
		needN = grow / p->alg_CN;
		avail = outNH4 + reach->wc_NH4 + outNO3 + reach->wc_NO3;
		if (needN > avail) {
			double f = (needN > 0.0) ? avail / needN : 0.0;
			gpp *= f;  grow *= f;  needN = avail;
		}
		if (needN > 0.0) take_N(reach, &outNH4, &outNO3, needN);
		reach->alg_C += grow;  reach->alg_N += needN;
		reach->alg_GPP = gpp;  reach->alg_N_uptake = needN;
		reach->alg_resp += p->alg_rg * gpp;
		reach->alg_PAR = par;  reach->alg_fL = fL;  reach->alg_fN = fNa;
	}

	/* outlet loads and diagnostics */
	reach->NO3_out = outNO3;  reach->NH4_out = outNH4;
	outDOC = dout[0];  outDON = dout[1];
	reach->DON_out = outDON;  reach->DOC_out = outDOC;
	reach->DOCr_out = dout[2];  reach->DONr_out = dout[3];
	reach->DOMr_dec_C = ddec[2];
	reach->POC_out = outPOC;  reach->PON_out = outPON;
	reach->POC_deposit = depC;   reach->POC_entrain = entC;
	reach->Frag_C = fragC;       reach->Frag_N = fragN;
	reach->DOM_dec_C = decC;     reach->N_immob = immob;
	reach->N_limit = nlim;       reach->stream_CO2 = decC - bioC + (1.0 - p->CUE) * micC;
	reach->stream_denitrif = den;
	reach->stream_nitrif = nit;
	return;
} /*end compute_stream_bgc*/
