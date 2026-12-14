# RHESSys stream model (`-str -strbgc -strtemp`)

The stream model routes water and solutes through the reach network and supplies a downstream lake model (GLM-AED). It has three parts:

- **Water routing:** a daily nonlinear kinematic wave (Chow, Maidment & Mays 1988). Unchanged from upstream RHESSys.
- **In-stream chemistry and particulates (`-strbgc`):** the uptake-velocity river-network model of **Wollheim et al. (2006, 2008)**, applied to each constituent the lake model needs, plus a streambed store for leaf litter and settled particles.
- **Water temperature (`-strtemp`):** the **QUAL2K heat budget** (Chapra et al.; Chapra 1997), solved as a daily steady state for each well-mixed reach.

Source files:
- `rhessys/hydro/compute_stream_bgc.c`
- `rhessys/hydro/compute_stream_temperature.c`
- `rhessys/hydro/compute_stream_routing.c`
- parameters: `rhessys/init/construct_stream_bgc_defaults.c` and `construct_stream_temp_defaults.c`

---

## 1. Chemistry and particulates (`-strbgc`)

### 1.1 Removal form (Wollheim et al. 2008, eqs. 2–3)

Each day, every reach removes a fraction R of each dissolved or suspended input X. The input is the upstream load plus the lateral load plus products formed in the reach that day.

    R_X = 1 − exp(−v_X · f_T / H_L)
    H_L = Q / (w L)                 hydraulic load (m/day)
    f_T = Q10^((T − 20)/10),  Q10 = 2

where:
- Q is reach outflow (m³/day) and L is reach length.
- w is wetted width, `w = a (Q/86400)^b` with Q/86400 in m³/s. Wollheim 2008 uses a = 8.3, b = 0.52; CCR uses Raymond et al. 2012, a = 12.88, b = 0.42.
- T is the reach water temperature from §2.
- The outflow load is `I_X (1 − R_X)`.

As in Wollheim (2008), removal is first order. It does not depend on concentration, and there is no water-column storage.

### 1.2 Dissolved pools

Wollheim (2008) removes total N as one pool. The lake model needs N and C by form, so the same removal form is applied to each pool in turn. Products join the next pool's input on the same day.

| Pool (GLM-AED inflow) | Process | Uptake velocity | Source of the value |
|---|---|---|---|
| DOCr/DONr (`OGM_docr/donr`) | mineralization: C → CO₂, N → NH4 | `stream_vf_DOMr` | Wollheim et al. 2015; Mineau et al. 2016 |
| DOC/DON (`OGM_doc/don`) | mineralization: C → CO₂, N → NH4 | `stream_vf_DOC`, `stream_vf_DON` | Mineau et al. 2016 |
| NH4 (`NIT_amm`) | nitrification → NO3 | `stream_vf_nit` (default 0.5 m/d) | LINX I, Peterson et al. 2001 |
| NO3 (`NIT_nit`) | denitrification (removed) | `stream_vf_denit` | LINX II, Mulholland et al. 2008; Wollheim 2008 TN v_f = 35 m/yr ≈ 0.1 m/d |

### 1.3 Particles: spiraling of two organic classes plus sediment

Particles follow the particle-spiraling scheme of Newbold et al. (1991), Cushing et al. (1993) and **Webster et al. (1999)**. Each class has a streambed store (the model's only carried state) and moves in short hops.

**Entrainment.** Each day a share 1 − exp(−k′) of the bed store is entrained, where k′ is the transport rate in 1/day.

**Deposition.** Suspended material settles with R = 1 − exp(−V_dep·A_bed/Q). This equals 1 − exp(−L/S_w), where S_w = D·V_w/V_dep is the transport distance.

Webster et al. (1999, Table 8) give values for a typical second-order Coweeta stream:

| Class | Breakdown k (1/day at 20 °C) | k′ (1/day) | V_dep | Where breakdown goes |
|---|---|---|---|---|
| leaves (coarse; `benthic_POC/PON`, `CPOC_out`) | `stream_k_frag` 0.0098 | `stream_e_max` 0.674 | `stream_v_dep` 2.56 cm/s (2212 m/d) | see below |
| FPOM (fine; `benthic_FPOC/FPON`) | `stream_k_fpom` 0.00104 | `stream_e_fpom` 1.28 | `stream_v_dep_fpom` 0.116 cm/s (100 m/d) | respired: C → CO₂, N → NH4 |
| sediment + eroded soil OM (`benthic_sed`, `benthic_SPOC/SPON`) | none (mineral-associated) | `stream_e_fpom` | `stream_v_sed` (default 0 = pass-through) | — |

**Leaf breakdown.** Breakdown is k_frag·f_T per day, with three destinations:
- **15% leached** to labile DOC/DON (`stream_frag_f_dom`). This is the 24-h leaching loss in the Petersen & Cummins (1974) hickory budget, as reported by Anderson & Sedell (1979).
- **25% of the C respired** to CO₂ (`stream_frag_f_resp`). This is the share of litter loss to microbial respiration in the Coweeta reference stream (Suberkropp et al. 2010; interannual range 15–41%). Petersen & Cummins give 26%. The N of the respired share stays in the particulate residue, because decomposing leaves immobilize N (Kaushik & Hynes 1971; Webster & Benfield 1986).
- **The rest becomes FPOM**: shredder feces and fragmentation.

`stream_frag_wetted 1` multiplies leaf breakdown by the wetted share of the bankfull bed, w(Q)/w(Q_bf) = (Q/Q_bf)^b, using the same hydraulic-geometry exponent b. Litter on dry parts of the bed does not break down.

**Eroded soil OM.** Eroded soil organic matter enters with the sediment and moves with it. As mineral-associated OM, it is not broken down in the channel.

**Other inputs and outputs.**
- Leaf litter (`stream_litter_overhang`) goes to the coarse bed.
- `POC_out`/`PON_out` (lake `OGM_poc/pon`) is the sum of coarse, fine and soil OM.
- A share `stream_lat_DOM_labile_frac` of lateral DOC/DON goes to the labile pool; the rest goes to DOCr/DONr.
- Reaches listed in `stream_bgc_lake_reaches` pass all loads through unprocessed.

### 1.4 Departures from the published models

1. **Separate N and C forms.** Removal is applied per form (§1.2), not to total N as in Wollheim (2008). This adds nitrification and DOM mineralization, which the lake inflows need.
2. **Daily hydrology.** H_L is computed from each day's flow, not mean annual flow. Wollheim (2008, §4.5) notes the mean-annual simplification, and Doyle (2005) discusses daily H_L.
3. **Lateral inputs.** Lateral inputs get the full-reach removal. Wollheim's sub-grid network applies TE_localriver to them.
4. **Particle parameters.** Webster's values are for a typical second-order Coweeta stream, and are applied to every reach. With the constant k′, coarse litter export in floods is not represented. Webster's own turnover length for leaves is about 108 m, so leaf carbon reaches the lake as DOC and FPOM.
5. **Zero flow.** When Q ≤ 0, nothing leaves the reach. Suspended inputs settle onto their bed stores and there is no entrainment. Dissolved inputs and the day's products are held in the reach (`hold_*`, saved in the `stream_hold_state` restart block) and join the inputs of the next day with flow. Bed breakdown continues; with `stream_frag_wetted 1` leaf breakdown is zero at Q = 0. No CCR reach-day has zero flow (2010–2019).
6. **Wetted-bed scaling.** The wetted-bed scaling of leaf breakdown (`stream_frag_wetted`) is our addition. It has no free parameter.

### 1.5 Parameters used for CCR (`ccr_rhessys_minimal/tests/stream_vf/defs/stream_bgc_streamvf.def`)

The particle parameters use the code defaults from §1.3. The dissolved-pool values below are the pre-change calibration values; they have not been recalibrated.

| Key | Value | Unit |
|---|---|---|
| `stream_Q10` | 2.0 | — |
| `stream_vf_denit` | 0.02 | m/d |
| `stream_vf_nit` | 0.5 | m/d |
| `stream_vf_DOM` (→ vf_DOC, vf_DON) | 0.1 | m/d |
| `stream_vf_DOMr` | 0.04 | m/d |
| `stream_frag_wetted` | 1 | — |
| `stream_hg_width_a`, `_b` | 12.88, 0.42 | — |
| `stream_lat_DOM_labile_frac` | 0 | — |
| `stream_v_sed` | 0 | m/d |

Parameter keys of earlier, unreleased versions of this stream code (`stream_CUE`, `stream_CN_mic`, `stream_vf_N`, `stream_f_mic`, `stream_alg_*`, `stream_theta`, `stream_frag_q_exp`) are not read.

---

## 2. Water temperature (`-strtemp`): QUAL2K heat budget

Each reach is at a daily steady state of mixing plus surface exchange:

    0 = Σ Q_k T_k − Q_in T + (A_s / ρc) H(T),      ρc = 4186 kJ m⁻³ K⁻¹

This is solved by Newton iteration from the inflow mixing temperature, to |ΔT| < 10⁻⁶ °C. H(T), in kJ m⁻² day⁻¹, follows the QUAL2K surface terms:

| Term | Form | QUAL2K |
|---|---|---|
| shortwave | (1 − 0.08)(1 − S) K↓ | QUAL2K uses Anderson's sun-angle reflectance; here a constant albedo of 0.08 |
| atmospheric longwave | 0.97 [(1 − S) L↓ + S · 0.97 σ T_a⁴] | 3% reflected (QUAL2K R_L = 0.03); L↓ comes from RHESSys |
| water longwave | −0.97 σ (T + 273.15)⁴ | ε = 0.97 ✓ |
| evaporation | −f(U)(e_s(T) − e_a), f(U) = 596.3 + 29.81 U² (per hPa) | Brady, Graves & Geyer 1969: 19.0 + 0.95 U² cal cm⁻² d⁻¹ mmHg⁻¹ ✓ |
| sensible (conduction/convection) | −c₁ f(U)(T − T_a), c₁ = 0.6266 hPa/°C | c₁ = 0.47 mmHg/°C ✓ |
| saturation vapour pressure | 6.1275 exp(17.27 T / (237.3 + T)) hPa | 4.596 mmHg × exp(…) ✓ |

The table describes the code. ✓ marks terms identical to QUAL2K.

Departures from QUAL2K:
- **Daily steady state, no diel cycle.** The flow-weighted CCR residence time is 0.06 day.
- **No sediment–water heat conduction and no hyporheic exchange.**
- **No ice:** T is floored at 0 °C.
- **Shade is computed, not prescribed.** S = min(1, c_oh H_can / w_s)(1 − e^(−k·PAI)), from the riparian strata in RHESSys. This is Beer–Lambert with a geometric overhang term; QUAL2K takes shade as an input.
- **Lateral source temperatures:**
  - Groundwater is the 365-day running mean of max(air T, 0) plus dT_gw. This is the SNTEMP convention that groundwater is about the mean annual air temperature (Theurer et al. 1984).
  - Soil water is the 60-day running mean of max(T_a, 0). This one is empirical.
- **Wind height.** QUAL2K's f(U) uses wind at 7 m; here it uses the zone wind.

---

## Restart state

With `-str`, a state file ends with these blocks, after all basins. Each starts with the block name, then `<basin ID> basin_ID` and `<n> num_stream_reaches` lines, then one record per reach (`%.17g`):

| Block | Written with | Record |
|---|---|---|
| `stream_routing_state` | `-str` | reach_ID initial_flow previous_lateral_input water_depth reservoir_storage Qout previous_Qin |
| `stream_benthic_state` | `-strbgc` | reach_ID POC PON sed FPOC FPON SPOC SPON (bed stores, kg) |
| `stream_hold_state` | `-strbgc` | reach_ID NO3 NH4 DON DOC DONr DOCr (held in a dry reach, kg) |
| `stream_temperature_state` | `-strtemp` | reach_ID T_mean T_gw_mem T_sub_mem (°C) |

A record with any other number of values stops the run. A worldfile without a block starts that part cold: empty bed and holds, temperatures at `stream_T_init` / `stream_T_gw_init`. Restart files written by earlier versions of the stream code must be regenerated. Write the state at hour 1 (`Y M D 1 output_current_state`, the end of day D−1) and restart with `-st Y M D 1`: the restart is then exact. A state written at a later hour is taken partway through day D (stream blocks at the end of D−1, vegetation after day D's phenology) and does not restart exactly.

---

## 3. Verification (CCR full basin; restarts of BZ_g45d25; `ccr_rhessys_minimal/tests/stream_vf`)

- **Equations.** `Testing/stream_model/run_tests.sh` builds a driver on `compute_stream_bgc.c` and `compute_stream_temperature.c` and compares it with an independent Python implementation of §1–2: 3000 random bgc cases plus edge cases, a wet/dry/dry/wet/wet sequence, 3000 temperature cases and the A_s → ∞ / A_s = 0 limits. Agreement is to 1e-12 or better.
- **Removal form.** On every processed reach-day (16,813), R matches 1 − exp(−v f_T / H_L) to output precision (≈1e-6).
- **Mass balance.** C, N and sediment, including all bed stores, close to < 1e-9 relative per reach-day. The check is in `compute_stream_bgc.c`.
- **Restart.** All bed stores (leaf, FPOM, sediment, soil OM) are written and read. Restart differences match those of the old binary: a 0.55% median Qout difference, from the RHESSys hydrology restart.
- **Network retention, old model 2010–2019.** In-stream processing changed dissolved loads by about 1–2%. The flow-weighted residence time is 0.06 d.
- **Against observations, 2019–2026.** Model/obs median ratios at HPB, CCS and SMB, 48 DOC samples; lake loads in t over 2015–2026:

  | Model | DOC | DON | NO3 | NH4 | Low-flow DOC | Lake POC (t) |
  |---|---|---|---|---|---|---|
  | old model | 1.02 | 1.84 | 0.39 | 0.85 | 0.94 | 55.6 |
  | this model | 0.85 | 1.64 | 0.92 | 1.04 | 0.83 | 35.8 |

  Dissolved parameters are not yet recalibrated.

- **Low-flow breakdown term.**
  - Removing it brings back low-flow DOC spikes: the 99th percentile at tributary outlets rises from 7 to 22 mg/L.
  - The wetted-bed form performs like the earlier calibrated exponent (0.5 vs b = 0.42).
- **Leaf entrainment.** With Webster's constant k′, leaves settle in the reach where they fall, at every flow (V_dep/H_L ≫ 1). Their C leaves the network as DOC, CO₂ and FPOM.
- **Eroded soil OM.** Treating it as respirable FPOM raises stream NO3 and NH4 to about 2.7× the observations. This is why it travels with sediment instead.

## 4. Open items

- Recalibrate vf_denit, vf_nit, vf_DOC, vf_DON and vf_DOMr for the Wollheim form, within literature ranges.
- Set `stream_v_sed` for the sediment classes used by AED.
- Inflow temperature observations are needed to evaluate §2.
- No CCR GLM configuration exists yet. The inflow files are built and include NCS_ss1 and OGM_poc/pon (`make_inflows_from_output.R`, env `PARTICULATES=1`), but GLM-AED has not been run on them.
- `stream_extract.R` still splits tributary POC into labile and refractory parts by the basin-wide litter share. With `PARTICULATES=1` only the total is used.

## References

- Anderson, N.H., Sedell, J.R. (1979) Detritus processing by macroinvertebrates in stream ecosystems. Annu. Rev. Entomol. 24, 351–377 (reports the Petersen & Cummins 1974 leaf budget, pp. 361–364).
- Cushing, C.E., et al. (1993) Transport dynamics of fine particulate organic matter in two Idaho streams. Limnol. Oceanogr. 38, 1101–1115 [from memory; verify].
- Kaushik, N.K., Hynes, H.B.N. (1971) The fate of the dead leaves that fall into streams. Arch. Hydrobiol. 68, 465–515 [from memory; verify].
- Newbold, J.D., et al. (1991), deposition velocity of particles, as cited in Webster et al. (1999) [full reference not yet verified].
- Petersen, R.C., Cummins, K.W. (1974) Leaf processing in a woodland stream. Freshwater Biology 4, 343–368 [from memory; verify; values used here are as reported by Anderson & Sedell 1979].
- Suberkropp, K., Gulis, V., Rosemond, A.D., Benstead, J.P. (2010) Ecosystem and physiological scales of microbial responses to nutrients in a detritus-based stream: results of a 5-year continuous enrichment. Limnol. Oceanogr. 55, 149–160.
- Webster, J.R., Benfield, E.F., Ehrman, T.P., Schaeffer, M.A., Tank, J.L., Hutchens, J.J., D'Angelo, D.J. (1999) What happens to allochthonous material that falls into streams? A synthesis of new and published information from Coweeta. Freshwater Biology 41, 687–705.
- Brady, D.K., Graves, W.L., Geyer, J.C. (1969) Surface heat exchange at power plant cooling lakes. Edison Electric Institute Publ. 69-901.
- Chapra, S.C. (1997) Surface Water-Quality Modeling. McGraw-Hill.
- Chapra, S.C., Pelletier, G.J., Tao, H. QUAL2K: A modeling framework for simulating river and stream water quality, documentation and user's manual. Tufts University.
- Chow, V.T., Maidment, D.R., Mays, L.W. (1988) Applied Hydrology. McGraw-Hill.
- Doyle, M.W. (2005) Incorporating hydrologic variability into nutrient spiraling. JGR 110, G01003.
- Leopold, L.B., Maddock, T. (1953) The hydraulic geometry of stream channels. USGS Prof. Paper 252.
- Mineau, M.M., et al. (2016) Dissolved organic carbon uptake in streams: a review and assessment of reach-scale measurements. JGR Biogeosciences 121, 2019–2029.
- Mulholland, P.J., et al. (2008) Stream denitrification across biomes and its response to anthropogenic nitrate loading. Nature 452, 202–205.
- Peterson, B.J., et al. (2001) Control of nitrogen export from watersheds by headwater streams. Science 292, 86–90.
- Raymond, P.A., et al. (2012) Scaling the gas transfer velocity and hydraulic geometry in streams and small rivers. Limnology & Oceanography: Fluids & Environments 2, 41–53.
- Stream Solute Workshop (1990) Concepts and methods for assessing solute dynamics in stream ecosystems. J. N. Am. Benthol. Soc. 9, 95–119.
- Theurer, F.D., Voos, K.A., Miller, W.J. (1984) Instream water temperature model. USFWS FWS/OBS-84/15.
- Webster, J.R., Benfield, E.F. (1986) Vascular plant breakdown in freshwater ecosystems. Annu. Rev. Ecol. Syst. 17, 567–594.
- Wollheim, W.M., Vörösmarty, C.J., Peterson, B.J., Seitzinger, S.P., Hopkinson, C.S. (2006) Relationship between river size and nutrient removal. GRL 33, L06410.
- Wollheim, W.M., et al. (2008) Global N removal by freshwater aquatic systems using a spatially distributed, within-basin approach. Global Biogeochem. Cycles 22, GB2026.
- Wollheim, W.M., et al. (2015) Removal of terrestrial DOC in aquatic ecosystems of a temperate river network. GRL 42, 6671–6679.
