/* Unit driver for the RHESSys stream model (STREAM_MODEL.md at the repository root).
   Calls the compiled compute_stream_bgc and compute_stream_temperature on cases read from stdin
   and prints their results; test_equations.py checks them against the doc's equations.

   stdin lines:
     B Q10 v_dep v_sed f_dom f_resp k_fpom e_fpom v_dep_fpom k_frag e_max p vf_DOC vf_DON vf_denit wetted vf_nit vf_DOMr a b
       length Q_bf  bPOC bPON bFPOC bFPON bSPOC bSPON bsed
       NO3 NH4 DON DOC DONr DOCr CPOC CPON FPOC FPON SPOC SPON sed latPOC latPON  Q T
     T tau_gw dT_gw tau_sub c_oh wfm  Tsub_mem Tgw_mem  bw length  Q_up heat_up Q_gw Q_sub
       tavg tdew Kdown Ldown wind  pai k h_can A_x tangent
*/
#include <stdio.h>
#include <string.h>
#include "rhessys.h"

void compute_stream_bgc(struct stream_network_object *, double, double, double, double, double, double,
	double, double, double, double, double, double, double, double, double, double, double,
	struct stream_bgc_defaults *);
void compute_stream_temperature(struct stream_network_object *, struct stream_temp_input *,
	struct stream_temp_defaults *);

int main(void)
{
	char tag[4];
	static struct stream_network_object r;
	while (scanf("%3s", tag) == 1) {
		struct stream_network_object keep = r;
		memset(&r, 0, sizeof(r));
		r.reach_ID = 1;
		if ((tag[0] == 'B') || (tag[0] == 'C')) {   /* C = next day of the same reach (state line ignored) */
			struct stream_bgc_defaults p; double in[23]; int i, wet;
			memset(&p, 0, sizeof(p));
			scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %d %lf %lf %lf %lf",
			      &p.Q10, &p.v_dep, &p.v_sed, &p.frag_f_dom, &p.frag_f_resp, &p.k_fpom, &p.e_fpom,
			      &p.v_dep_fpom, &p.k_frag, &p.e_max, &p.export_p, &p.vf_DOC, &p.vf_DON, &p.vf_denit,
			      &wet, &p.vf_nit, &p.vf_DOMr, &p.hg_width_a, &p.hg_width_b);
			p.frag_wetted = wet;
			scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf", &r.length, &r.Q_bf, &r.benthic_POC, &r.benthic_PON,
			      &r.benthic_FPOC, &r.benthic_FPON, &r.benthic_SPOC, &r.benthic_SPON, &r.benthic_sed);
			for (i = 0; i < 23; i++) scanf("%lf", &in[i]);
			if (tag[0] == 'C') r = keep;
			compute_stream_bgc(&r, in[0], in[1], in[2], in[3], in[4], in[5], in[6], in[7], in[8], in[9],
					   in[10], in[11], in[12], in[13], in[14], in[15], in[16], &p);
			printf("B %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g "
			       "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
			       r.NO3_out, r.NH4_out, r.DON_out, r.DOC_out, r.DONr_out, r.DOCr_out,
			       r.POC_out, r.PON_out, r.CPOC_out, r.CPON_out, r.SPOC_out, r.SPON_out, r.sediment_out,
			       r.benthic_POC, r.benthic_PON, r.benthic_FPOC, r.benthic_FPON, r.benthic_SPOC, r.benthic_SPON,
			       r.benthic_sed, r.stream_CO2, r.stream_denitrif, r.stream_nitrif, r.H_L, r.Frag_C,
			       r.hold_NO3, r.hold_NH4, r.hold_DON, r.hold_DOC, r.hold_DONr, r.hold_DOCr);
		}
		else {
			struct stream_temp_defaults p; struct stream_temp_input t;
			memset(&p, 0, sizeof(p)); memset(&t, 0, sizeof(t));
			scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf", &p.tau_gw, &p.dT_gw, &p.tau_sub, &p.c_overhang,
			      &p.wind_fn_mult, &r.T_sub_mem, &r.T_gw_mem, &r.bottom_width, &r.length);
			scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &t.Q_up, &t.heat_up, &t.Q_gw,
			      &t.Q_sub, &t.tavg, &t.tdew, &t.Kdown, &t.Ldown, &t.wind, &t.pai, &t.k_ext, &t.h_can,
			      &t.A_x, &t.tangent);
			compute_stream_temperature(&r, &t, &p);
			printf("T %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", r.T_mean, r.T_gw, r.T_sub, r.shade,
			       r.H_sw, r.H_lw, r.H_evap, r.H_sens);
		}
	}
	return 0;
}
