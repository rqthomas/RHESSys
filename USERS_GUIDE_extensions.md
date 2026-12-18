# RHESSys extensions: user's guide

This guide covers what this branch adds to upstream RHESSys `develop`. It is written for people who already run RHESSys and want to use the new options. The equations of the stream model are in `STREAM_MODEL.md`; forest management and WMFire with FATES have their own guides in `rhessys/fates/`.

---

## 1. Ground rules

- **Opt-in.** Every new process is off by default: a command-line flag, or a def-file parameter whose default reproduces upstream behaviour. With everything off, output is identical to upstream except for the bug fixes in section 12 and the extra output columns in section 11.
- **Bug fixes are not opt-in.** Section 12 lists the upstream bugs fixed on this branch. They change results even when you turn nothing on, so spin-ups made with upstream RHESSys are not in equilibrium with this code.
- **Restarts are exact.** State files carry every pool at full precision (section 3). A state written at hour 1 and restarted on that day reproduces a continuous run bit for bit; FATES restarts match to round-off.

---

## 2. Building

```sh
cd rhessys
make clobber PGM=__none__
make                                  # legacy build -> rhessys7.5 (runs the unit tests)
```

| Build option | Command | Adds |
|---|---|---|
| FATES vegetation backend | `make fates=T` | the `-demog*` options (section 10). Needs `libfates.a`, built from the pinned FATES tag with the host patch: see `rhessys/fates/libfates/README.md`. `FATES_DIR` (default `../../fates_lib/build`) points to it. |
| WMFire | `make wmfire=T` (with FATES: `make fates=T wmfire=T`) | fire spread. Build `lib/libwmfire.so` first (`rhessys/fates/WMFIRE.md`); run with `LD_LIBRARY_PATH=<repo>/lib`. |

Tests:
- `bash Testing/stream_model/run_tests.sh`: the stream model against an independent implementation of its equations.
- `cd rhessys && make soil_adaptor_test`: the FATES soil adaptor.
- `rhessys/Testing/bit_identity_test.sh`: compares a run with a blessed reference output set.

---

## 3. State files and restarts

`output_current_state` writes every value carried from one day to the next at full precision (`%.17g`), including phenology timing, running means, decomposition scalars, saved sunlit/shade splits, N pools and the previous day's soil temperature. Pools that are missing from an older worldfile are recomputed from the others.

**Write states at hour 1.** A tec event at day D, hour H runs before hour H of day D. At hour 1 that is before anything of day D happens, so `Y M D 1 output_current_state` saves exactly the end of day D−1, and a run restarted from it with `-st Y M D 1` reproduces the continuous run bit for bit (checked on W8 for a year and on the CCR basin with `-strbgc -strtemp`). At any other hour the state is taken partway through day D (after its phenology and litterfall, before its soil biogeochemistry and stream routing), so a restart from it drifts from the continuous run; RHESSys prints a warning when it writes such a state.

**Editing a state file** (data assimilation, a manual harvest). Values are tag-keyed text. For any value, `-9999` means "recompute this from the other pools on read":
- vegetation C pools edited: set `epv.day_livestem_turnover`, `epv.day_livecroot_turnover`, `epv.day_deadleaf_turnover`, `phen.leaflitfallc`, `phen.frootlitfallc` and `phen.leaflitfallc_wstress` to `-9999`;
- a litter or soil C pool edited: set its N pool (`litter_ns.litr2n`, `soil_ns.soil1n`, …) to `-9999`; it resets to the fixed C:N;
- LAI is not a state: edit `cs.leafc` (and `ns.leafn`).

**Stream blocks.** With `-str`, the state file ends with these blocks, after the basins (one record per reach):

| Block | Written with | Record |
|---|---|---|
| `stream_routing_state` | `-str` | `reach_ID initial_flow previous_lateral_input water_depth reservoir_storage Qout previous_Qin` |
| `stream_benthic_state` | `-strbgc` | `reach_ID POC PON sed FPOC FPON SPOC SPON` (streambed stores, kg) |
| `stream_hold_state` | `-strbgc` | `reach_ID NO3 NH4 DON DOC DONr DOCr` (loads held in a dry reach, kg) |
| `stream_temperature_state` | `-strtemp` | `reach_ID T_mean T_gw_mem T_sub_mem` (°C) |

A record with the wrong number of values stops the run; regenerate state files written by earlier versions of the stream code. A worldfile without a block starts that part cold.

**FATES** writes its own restart files next to the state file (section 10.4).

---

## 4. Command-line options (quick reference)

| Option | Needs | What it does | Section |
|---|---|---|---|
| `-strbgc <file>` | `-str`, `-g` | in-stream processing of dissolved N and C, POC/PON and sediment | 5.3 |
| `-strtemp <file>` | `-str` | stream water temperature per reach | 5.4 |
| `-spinmode <ndep_mult> <years>` | | spin-up: N deposition × `ndep_mult` and no erosion detachment for the first `years` | 9.2 |
| `-demog <params.json> [1\|2\|3]` | `-g`, FATES build | FATES vegetation backend | 10 |
| `-demog_inv <ctrl file>` | `-demog` | initial stand from an inventory | 10.2 |
| `-demog_inv_legacy` | `-demog … 3`, `-demog_inv` | inventory stands matched to each patch's legacy vegetation at the cold start | 10.2 |
| `-demog_restart` | `-demog` | start FATES from `<world>.fates` + `<world>.fates_host` | 10.4 |
| `-demog_settings <file>` | `-demog` | FATES settings file | 10.3 |
| `-demog_mgmt <driver file>` | `-demog … 3` | forest management on FATES cohorts | 10.5 |
| `-demog_litter_direct` | `-demog … 3` | FATES litter and dead wood to the RHESSys pools the day they form | 10.6 |
| `-demog_legacy_roots` | `-demog … 3` | FATES roots behave as legacy roots | 10.6 |
| `-demog_wetcanopy` | `-demog` | FATES transpiration also excludes the wet-canopy drying time | 10.6 |
| `-demog_nlegacy`, `-demog_nprod` | `-demog … 3` | legacy-like FATES plant N claim | 10.6 |

`-str` is recognised by `valid_option`, so the value after it is no longer misread.

---

## 5. Streams

The stream model routes water, solutes and particles through the reach network and supplies the inflows of a downstream lake model. Its equations, sources and verification are in `STREAM_MODEL.md`.

### 5.1 Routing and output

With `-str`, every reach carries daily loads as well as water:
- NO3, NH4, DON and DOC (with `-g`) from its lateral-input patches and from the groundwater base flow of its neighbour hillslopes;
- sediment and the soil organic matter carried with it (section 6);
- leaf litter from stream-side patches (5.2).

Without `-strbgc` the loads are conservative: outlet load = upstream outlet loads + lateral load, split evenly among downstream neighbours. Every patch listed as a lateral input contributes, not only patches with STREAM drainage (with TOPMODEL routing, every patch's streamflow is its return flow).

`<prefix>_streamrouting.daily` (`-stro`) gains columns, in this order:

```
day month year reachID Qout lateralinput Qin waterdepth reservoir.store
[-g]       NO3_out NH4_out DON_out DOC_out sediment_out lateral_NO3 lateral_NH4 lateral_DON lateral_DOC lateral_sediment
[no -g]    sediment_out lateral_sediment
           POC_out PON_out lateral_POC lateral_PON lateral_POC_labile lateral_PON_labile lateral_POC_sed lateral_PON_sed
[-strbgc]  29 processing columns (5.3)
[-strtemp] 13 temperature columns (5.4)
```

Flows are m³/day and loads kg/day (N as N, C as C). `*_out` columns include upstream inputs; `lateral_*` columns hold only the reach's own lateral inputs. `lateral_POC/PON` = leaf litter + eroded soil organic matter (`lateral_POC/PON_sed`).

### 5.2 Leaf litter into streams

| Parameter (landuse def) | Default | Meaning |
|---|---|---|
| `stream_litter_overhang` | 0 (off) | each reach's stream-side patches send min(1, overhang × channel area / their total area) of the day's leaf litterfall into the reach as coarse POC/PON; channel area = top width × length. The patch litter pools are debited and the labile (litr1) part is tracked. |

### 5.3 In-stream processing: `-strbgc <file>`

Each reach removes, the same day, a share R = 1 − exp(−v·f_T/H_L) of each dissolved input, the uptake-velocity form of Wollheim et al. (2008), with H_L = Q/(w·L) and f_T = Q10^((T−20)/10). Pools are processed in chain order: refractory DOM, labile DOM (mineralised C → CO2, N → NH4), NH4 (nitrified to NO3), NO3 (denitrified). A streambed holds leaves, fine particulate organic matter (FPOM), sediment and sediment-bound soil organic matter, with particle spiraling after Webster et al. (1999). A dry reach (Q = 0) exports nothing: suspended input settles, dissolved loads are held and released with the next flow. Water temperature is the `-strtemp` T_mean; without `-strtemp`, 0.72 × basin air temperature + 2.99 (≥ 0 °C), an empirical fallback.

| Parameter | Default | Units | Meaning |
|---|---|---|---|
| `stream_Q10` | 2 | – | temperature factor |
| `stream_hg_width_a`, `stream_hg_width_b` | 0, 0.42 | m (m³/s)^−b, – | wetted width w = a·Q^b; a = 0 uses the reach bottom width |
| `stream_vf_DOM` | 0.1 | m/day | default for `stream_vf_DOC` and `stream_vf_DON` |
| `stream_vf_DOC`, `stream_vf_DON` | `stream_vf_DOM` | m/day | labile DOC, DON mineralisation |
| `stream_vf_DOMr` | 0 | m/day | refractory DOM mineralisation |
| `stream_lat_DOM_labile_frac` | 1 | – | share of lateral DOC/DON entering the labile pool; the rest is refractory (DOCr/DONr) |
| `stream_vf_nit` | 0.5 | m/day | nitrification |
| `stream_vf_denit` | 0.1 | m/day | denitrification |
| `stream_k_frag` | 0.0098 | 1/day at 20 °C | leaf breakdown on the bed |
| `stream_frag_wetted` | 0 | – | 1 = leaf breakdown × wetted share of the bankfull bed, (Q/Q_bf)^b |
| `stream_frag_f_dom`, `stream_frag_f_resp` | 0.15, 0.25 | – | shares of leaf breakdown leached to labile DOM and respired (C only); the rest becomes FPOM |
| `stream_k_fpom` | 0.00104 | 1/day at 20 °C | FPOM breakdown (respired) |
| `stream_e_max`, `stream_e_fpom` | 0.674, 1.28 | 1/day | transport rate k′ of leaves, of FPOM and sediment |
| `stream_export_p` | 0 | – | k′ × (min(Q,Q_bf)/Q_bf)^p; 0 = flow-independent |
| `stream_v_dep`, `stream_v_dep_fpom` | 2211.8, 100.2 | m/day | deposition velocity of leaves, of FPOM |
| `stream_v_sed` | 0 | m/day | settling of sediment and its soil organic matter (0 = pass-through) |
| `stream_bgc_lake_reaches` | none | file | reach IDs inside a lake or reservoir: loads pass through unprocessed |

Bankfull discharge Q_bf comes from Manning's equation on the stream-table geometry. Extra output columns:

```
benthic_POC benthic_PON benthic_sed POC_deposit POC_entrain sed_deposit sed_entrain Frag_C Frag_N
DOM_dec_C N_mineral stream_CO2 stream_denitrif stream_nitrif H_L w_wet DOCr_out DONr_out
lateral_DOCr lateral_DONr DOMr_dec_C benthic_FPOC benthic_FPON FPOM_prod_C Bed_resp_C
CPOC_out CPON_out benthic_SPOC SPOC_out benthic_SPON SPON_out
```

Bed stores are kg; fluxes kg/day; H_L m/day; w_wet m. A daily C, N and sediment mass balance is checked per reach and reported on stderr if it does not close.

### 5.4 Stream temperature: `-strtemp <file>`

Each reach's daily water temperature is the steady state of mixing plus surface heat exchange, the QUAL2K heat budget (Chapra et al.), solved exactly by Newton iteration: net shortwave under riparian shade, atmospheric and canopy longwave, emitted longwave, evaporation (Brady, Graves & Geyer wind function) and sensible heat (Bowen ratio). Water does not go below 0 °C. Sources: upstream inflow; hillslope groundwater at the running mean of max(air T, 0) over `stream_tau_gw` days + `stream_dT_gw`; patch streamflow at the running mean over `stream_tau_sub` days. Shade S = min(1, c_overhang·H_canopy/w)·(1 − exp(−k·PAI)) from the stream-side patches' strata.

| Parameter | Default | Meaning |
|---|---|---|
| `stream_tau_gw` | 365 days | groundwater running-mean time constant |
| `stream_dT_gw` | 1 °C | groundwater offset from its running mean |
| `stream_tau_sub` | 60 days | soil-water running-mean time constant |
| `stream_c_overhang` | 1 | shaded width share = min(1, c·H/w) |
| `stream_wind_fn_mult` | 1 | multiplier on the evaporation wind function |
| `stream_T_init`, `stream_T_gw_init` | 10, 12.5 °C | cold-start running means |
| `stream_temp_lake_reaches` | none | file of reach IDs inside a reservoir: mixing only |

Extra output columns: `T_mean T_lat T_up T_gw T_sub` (°C; −9999 = no flow), `shade` (0–1), `pai_rip` (m²/m²), `H_sw H_lw H_evap H_sens` (kJ/m²/day, + = into the water), `Q_lat_gw Q_lat_sub` (m³/day). For a reach entering a lake, use `T_mean` as the inflow temperature.

---

## 6. Erosion, sediment and particulate organic matter

Rain splash detaches sediment on each patch; overland flow carries it within a transport capacity, and what is not carried redeposits. Eroded soil organic C and N travel with the sediment (patch states `surface_sedC/N`) and reach the streams as `lateral_POC_sed/PON_sed`.

```
rainsplash (kg/m²/day) = 0.029 · rain_mm · soil_erodibility_K · C · [splash_saturated_factor if saturated to the surface]
C  = exp(−cover_canopy_k · LAI) · exp(−cover_litter_a · litter C)
Tc = sediment_transport_capacity_c · Qout^1.5 · sin(slope)^sediment_transport_slope_exp · exp(−sediment_transport_litter_b · litter C)
```

All parameters are in the soil def:

| Parameter | Default | Meaning |
|---|---|---|
| `soil_erodibility_K` | 0 (off) | erodibility in the splash equation |
| `cover_canopy_k` | 0.5 | LAI part of the cover factor |
| `cover_litter_a` | 0 | m²/kgC, litter-cover part of the cover factor (above-ground litr1–4) |
| `splash_saturated_factor` | 1 | splash multiplier on days saturated to the surface |
| `sediment_transport_capacity_c` | 0 (off) | overland-flow transport capacity coefficient |
| `sediment_transport_slope_exp` | 0 | slope exponent on the capacity |
| `sediment_transport_litter_b` | 0 | litter reduction of the capacity |
| `sediment_OC_mixing_mass` | 0 | kg soil/m²: sediment takes the share rainsplash/M of each soil pool |
| `sediment_OC_frac` | 0 | fixed kg C per kg sediment (alternative to the mixing mass) |

Patch, hillslope and basin daily output gain `streamflow_sediment`. Under the FATES backend, unfragmented FATES dead leaves count as litter cover.

---

## 7. Soil water, groundwater and nitrogen

| Parameter (def) | Default | Meaning |
|---|---|---|
| `gw_recharge_through_soil` (soil) | 0 | 1 = surface solutes in recharge water enter the soil first, and recharge carries soil-water NO3 to groundwater |
| `gw_NO3_recharge_frac` (soil) | 1 | multiplier on the soil-water NO3 concentration carried to groundwater |
| `gw_DOM_recharge_frac` (soil) | 0 | share of the soil-water DOC/DON concentration carried with recharge |
| `nitrif_NH4_coef` (soil) | 0.0105 | 1/ppm, NH4 dependence of nitrification |
| `nitrif_proportion`, `denitrif_proportion` (soil) | 1, 1 | scale the maximum nitrification and the denitrification rate |
| `soil_riparian` (soil) | 0 | 1 = riparian patch for `-gwtoriparian` (soil ID 42 is still riparian) |
| `gw_riparian_share` (hillslope) | −1 | with `-gwtoriparian`: share of groundwater outflow sent to the riparian patches' soil; the rest goes to base flow. −1 = riparian area / hillslope area; 1 = all outflow to riparian soil; 0 = same as no `-gwtoriparian` |

`gw.Qout` and the `gw.*out` solute outputs report the part that leaves to base flow.

---

## 8. Vegetation physiology and mortality

| Parameter (stratum def) | Default | Meaning |
|---|---|---|
| `epc.reserve_max_frac` | 0 (off) | N-limited surplus photosynthate is kept in `cpool` up to this share of plant biomass C. The reserve pays maintenance respiration, so short deficits do not trigger the all-or-nothing carbon-starvation kill. |
| `epc.starv_mort_scale` | 0 (off) | graded daily starvation mortality: killed share = min(1, (cpool_mort_fract·B − cpool) / (scale · live biomass C)); acts with the default variable mortality |

---

## 9. Climate, radiation and spin-up

### 9.1 Climate and radiation

| Item | Where | Notes |
|---|---|---|
| `radiation_slope_aspect` | zone def, default 0 | 1 = scale supplied (flat-surface) Kdown_direct/diffuse by each zone's computed sloped/flat clear-sky ratio |
| `atm_CO2` | zone def | now read (section 12) |
| input vpd | – | vapour pressure is floored at 1 % of saturation when vpd is an input (no NaN longwave) |

### 9.2 Spin-up mode: `-spinmode <ndep_mult> <years>`

For the first `<years>` of the run, NO3 and NH4 deposition are multiplied by `<ndep_mult>` and erosion detachment is off (redeposition still runs).

---

## 10. FATES vegetation backend (`-demog`)

FATES (cohorts, light competition, demography) can replace RHESSys's plant module. RHESSys keeps hydrology, soil biogeochemistry, routing, radiation and aerodynamics. It needs a FATES build (section 2) and `-g`.

### 10.1 Modes

| Mode | Command | What FATES does |
|---|---|---|
| 1 (default) | `-demog <params.json>` | read-only: FATES runs alongside; RHESSys results are unchanged |
| 2 | `-demog <params.json> 2` | FATES transpiration and canopy structure (LAI, SAI, height, sunlit share) drive RHESSys water and energy; legacy plant C/N still runs |
| 3 | `-demog <params.json> 3` | full coupling: FATES also takes N from RHESSys soil mineral N and returns litter and dead wood to RHESSys; the legacy strata become an inert shadow |

Use mode 2 to study the hydrologic effect of a FATES stand while soil C/N and stream chemistry stay on the legacy plants (and their calibration), or to calibrate FATES canopy physiology before turning N on. Use mode 3 when carbon, nitrogen or stream chemistry should follow the FATES stand, when N limitation matters, or for disturbance and management (TEC events, `-demog_mgmt` and WMFire act on FATES only in mode 3). RHESSys's plant-C outputs show the legacy strata in every mode; FATES plant C is in `<prefix>_fates_*.csv`.

### 10.2 Inputs

- **Parameter file (JSON):** the FATES parameter file; PFT names (`fates_pftname`) are used by the settings file.
- **Initial stand:** `-demog_inv <ctrl>`, ED2-style inventory. The control file is one header line, then `type latitude longitude pss-path css-path` lines (absolute paths, at most 256 characters). Patch file (`.pss`): `time patch trk age area`. Cohort file (`.css`): `time patch dbh height pft nplant` (dbh in cm, height 0 = from allometry, nplant in stems/m²). Without `-demog_inv`, FATES starts from bare ground.
- **Stands matched to the legacy vegetation:** `-demog_inv_legacy` (mode 3, cold start with `-demog_inv`). The inventory files then set only each site's size distribution; from the legacy strata of the start state (vegetated strata, weighted by cover fraction) the host sets, per site:
  - **phenology:** a site whose largest stratum is deciduous with no leaf C starts in FATES's cold state (last leaf-off on day of year 300), so its cold-deciduous cohorts start leaves-off;
  - **stem density:** every cohort's density is scaled by one factor so FATES wood C (structural + sapwood, above and below ground) equals legacy live + dead stem and coarse-root C;
  - **canopy trim:** one trim per site so FATES full-leaf C equals legacy leaf + leaf store + leaf transfer C, limited to [`fates_trim_limit`, 1]; leaf, fine-root, sapwood and structural C are reset to the trimmed targets, keeping each organ's N:C and P:C;
  - **storage:** storage C and N equal the legacy non-structural C (cpool, every store and transfer pool, growth-respiration store and transfer) and N (npool, retransn, every store and transfer pool), shared among cohorts by their storage targets and capped at target × (1 + `fates_cnp_store_ovrflw_frac`); storage P at its target.

  The host writes `<prefix>_fates_legacy_init.csv` (per site: inventory wood C, density factor, wood C, legacy wood C, legacy leaf C, trim wanted, full-leaf C, storage C set and wanted, storage N set and wanted). Restarts are unaffected.
- **Sites:** each vegetated patch is a FATES site; water and reservoir patches are skipped.

### 10.3 Settings file: `-demog_settings <file>`

One keyword per line; `#` starts a comment. Every keyword is optional (missing = stock FATES / off) and may appear once, except `mort_disturb`. Unknown keywords, bad values and unknown PFT names stop the run. Settings are not stored in restart files: give the same file again when restarting. Example: `rhessys/fates/fates_settings_example.txt`.

| Keyword | Values | Meaning |
|---|---|---|
| `regeneration_model` | `default` \| `trs` | FATES regeneration model; `trs` = Tree Recruitment Scheme with seedling dynamics |
| `daylength_factor` | `on` \| `off` | FATES day-length factor on photosynthetic capacity, (dayl/dayl_max)² |
| `disperse_cell` | m per flow-table unit | seed dispersal between neighbouring sites (patch centroids from the flow table × cell size) |
| `min_n` | stems/ha | cohorts below this density are terminated |
| `l2fr_max` | ratio | cap on FATES's dynamic leaf:fine-root ratio |
| `browse` | rate (1/yr), height (m), `pft,pft,…` | extra mortality of tree cohorts below the height, in the listed PFTs |
| `suppress` | g_crit (cm/yr), dbh_max (cm), min canopy layer, `pft:rate …` | growth-dependent mortality, rate × (1 − g/g_crit) for slow-growing cohorts below dbh_max in that canopy layer or below; unlisted PFTs 0 |
| `mort_disturb` | fraction (0–1), `patchID,patchID,…` | `fates_mort_disturb_frac` for these patches (repeatable) |
| `daylight_substeps` | 1–12 | FATES flux steps in the daylight period (default 1, one daylight-mean step). Light follows the cosine of the solar zenith angle, temperature a Parton & Logan (1981) day curve with the daylight mean kept, vapour pressure is constant; host transpiration is computed per step |
| `leaf_energy_balance` | `on` \| `off` | leaf temperature from a canopy energy balance (below) instead of air temperature; transpiration = its latent heat flux |
| `canopy_radiation_water` | `legacy` \| `fates` | `fates` (needs `ground_radiation fates`): shortwave absorbed by the canopy, and the share of rain and snow the canopy can intercept, from the FATES patches (below) |
| `ground_radiation` | `legacy` \| `fates` | `fates`: shortwave and PAR at the ground (snowpack, litter, soil) from the FATES canopy, summed over the FATES patches of each site as CLM does (below); `legacy` (default): Beer's law through the legacy strata on the site-mean LAI |
| `evergreen_seasonal` | drop fraction (0–<1), drop day, drop days, flush day, flush days | legacy-style needle phenology for the evergreen PFTs (below); the CCR legacy values are `0.4 260 30 91 30` (`veg_evergreen.def` leaf_turnover, day_leafoff, ndays_litfall, day_leafon, ndays_expand) |

**Seasonal evergreen needles (`evergreen_seasonal`).** FATES turns evergreen leaves over at a constant daily rate (`1/leaf_long`), so evergreen leaf area is flat through the year; legacy drops `leaf_turnover` of the needles in autumn and regrows them in spring. With this keyword the host sets a daily elongation factor for the evergreen PFTs (FATES host patch `rhessys_host_evg_seasonal`): 1 in summer, falling linearly to 1 − fraction over the drop days, held through winter, rising linearly back to 1 over the flush days. Needles above the day's target are dropped to litter with the usual nutrient retranslocation. The continuous evergreen leaf turnover is switched off, and the dropped needles are not replaced as maintenance turnover (FATES would otherwise regrow them from storage the next day and drop them again). Spring regrowth is ordinary allocation from the day's carbon gain toward the rising target, not a storage flush, so shaded cohorts regrow only what they can pay for. The cohort status stays leaves-on. Without the keyword FATES is unchanged (byte-identical output).

**Ground radiation (`ground_radiation fates`).** Each FATES patch's canopy transmits a share of the direct and diffuse light to the ground (FATES `ftdd`, `ftid`, `ftii` per band). The site value is the sum over FATES patches weighted by crown-covered area, plus the crown-free remainder at full transmission; with daylight sub-steps it is the flux-weighted daylight mean. After the legacy strata have run, the host sets the light at the ground to the light above the canopy times these transmissions (broadband from the visible and near-infrared values; PAR from the visible). Open and recently disturbed FATES patches therefore light the ground in proportion to their area, instead of being averaged into one Beer's-law canopy. Not changed: the shortwave absorbed by the legacy strata (canopy evaporation), and the rule when a canopy layer is below the snowpack or ponded water (then the legacy light is kept for that day). The run log reports the share of above-canopy shortwave reaching the ground with FATES and what the legacy strata would give.

**Canopy radiation and water (`canopy_radiation_water fates`).** The canopy terms that differ between FATES patches are taken from the patches each day and summed over the site, as CLM sums its patches:
- **Absorbed shortwave:** the light above the canopy times FATES's absorbed fractions (`fabd`, `fabi`), weighted by crown cover. Each legacy stratum gets its PAI share, replacing the legacy Beer's-law value. Canopy evaporation, sublimation and longwave use it. The light reflected to the sky is what neither the canopy nor the ground takes.
- **Interception:** rain and snow on the crown-free part of the site fall through. Each stratum's gap fraction for the day is 1 − FATES crown cover / total stratum cover.
- **Storage capacity:** stays the legacy value (specific capacity × PAI). It is linear in PAI, so its site value equals the sum over FATES patches.

The canopy water store stays per stratum, because FATES patches split and fuse every day. The option needs `ground_radiation fates`, so the canopy and the ground share one FATES light budget. The run log reports the share of the above-canopy shortwave absorbed by the canopy under FATES and under the legacy strata, and the mean FATES crown cover.

**Leaf energy balance.** In each daylight step the canopy leaf temperature T solves S + L(T) = H(T) + LE(T), as CLM's `CanopyFluxes` does, with FATES photosynthesis run again at each new T until T changes by < 0.01 K (at most 8 passes):
- S is the shortwave absorbed by the FATES canopy.
- L is the canopy net longwave in CLM's form, with the ground at air temperature and emissivity 1 − exp(−(LAI + SAI)).
- H = ρ c_p g_a (T − T_air), with g_a the legacy overstory aerodynamic conductance (`compute_ra_overstory` with the day's wind).
- LE = ρ c_p/γ · (e_sat(T) − e_a)/(1/g_c + 1/g_a), with g_c the FATES canopy conductance. ρ, c_p, λ and γ = c_p P/λ are taken from RHESSys `penman_monteith`, so FATES transpiration follows the legacy convention. That γ omits the 0.622 molecular-weight ratio of the standard psychrometric constant; the standard value would cut stomata-limited transpiration by about 40 %.

Simplifications against CLM: no canopy air space (leaves exchange with the reference air), no stability correction, and intercepted-water evaporation is left out (the host already removes rain time from transpiration time). The night step and the 24-hour temperature means (phenology, acclimation) stay at air temperature. On a site whose FATES radiation is not finite, the step keeps air temperature and Penman–Monteith. The run log ends with a summary: mean leaf − air temperature, the largest energy-balance residual, passes per step, and transpiration from LE against Penman–Monteith at air temperature. Both options are off by default and leave output unchanged when off.

### 10.4 Restart

At `output_current_state`, RHESSys also writes `<state>.fates` and `<state>.fates_host`. Read them back with `-w <state> -demog_restart`. FATES restarts match a continuous run to round-off. Sidecars from builds with a different host layout stop the run with a message.

### 10.5 Disturbance, management and fire (mode 3)

- **TEC events.** Removal ≥ 0.99 alone → clear-cut harvest through FATES logging (stems to wood product, slash to litter and dead wood); removal + kill on the same day → fire with uniform severity; removal < 0.99 alone → proportional thinning by leaf habit.
- **`-demog_mgmt <driver>`.** Dated thinning, harvest, understory or hardwood control, planting and replanting, prescribed fire (`rx_fire`) and resprouting on chosen patches, zones or hillslopes, with conditions (stand age, basal area, mean dbh). Output `<prefix>_fates_mgmt.csv`. Syntax: `rhessys/fates/MANAGEMENT.md`.
- **WMFire (`-firespread <cell size>`).** Fuels are built by the legacy fuel definition per FATES cohort (fire class GRASS/SHRUB/TREE from FATES's own parameters), and WMFire's height-based mortality is applied per cohort. See `rhessys/fates/WMFIRE.md`. The fire regime is not calibrated for CCR.
- **With `-demog_litter_direct`,** `rx_fire` and WMFire also burn the host dead fuel: burned fraction × 0.339 of the above-ground legacy CWD (the legacy rule), and for `rx_fire` the burned fraction × fine-fuel share of the surface litter.

### 10.6 Options

| Option | Meaning |
|---|---|
| `-demog_litter_direct` | FATES fine litter goes to RHESSys litr1–4 (surface and below ground) the day it falls, by the legacy filing rules; FATES dead wood goes, unfragmented, to the legacy CWD pools of the patch's largest tree stratum, which fragment at the legacy rate |
| `-demog_legacy_roots` | root depth of each stratum from FATES root C with the legacy update_rooting_depth equation, capped at the veg def `epc.max_root_depth`; FATES water uptake and stress only from the soil above that depth |
| `-demog_wetcanopy` | FATES transpiration excludes the daylight spent drying the wet canopy, as the legacy canopy does |
| `-demog_nlegacy` | legacy-like FATES plant N claim: potential growth N need + N store refill, no fine-root capacity term, split with microbial immobilisation as in legacy |
| `-demog_nprod` | growth N need at the N:C of the latest daily allocation |

Environment variables:

| Variable | Meaning |
|---|---|
| `RHESSYS_FATES_NREFILL_DAYS` | days to refill a cohort's N store (default 30; `-demog_nlegacy`) |
| `RHESSYS_FATES_NREFILL_MAX=1` | refill target is the maximum N store instead of the growth minimum |
| `RHESSYS_FATES_LITTER_OUT=1` | also write the FATES litter pools at each state output (`<state>.fates.litter`) |
| `RHESSYS_FATES_LITTER_INIT=<file>` | start the FATES litter pools from such a file (litter carry-over between spin-up stages) |
| `RHESSYS_FATES_COHORTS` | `all` or a list of patch IDs: cohort output (`<prefix>_fates_cohorts.csv`); default one site |
| `RHESSYS_FATES_COHORT_FREQ` | `monthly`, `yearly` (1 Jan) or `semiannual` (1 Jan + 1 Jul, default) |
| `RHESSYS_FATES_CBUDGET=1` | write the FATES carbon budget files |

### 10.7 Outputs and performance

| File | Contents |
|---|---|
| `<prefix>_fates_basin.csv` | daily area-weighted FATES and legacy GPP, transpiration, LAI, btran, canopy conductance, absorbed shortwave, biomass and litter C |
| `<prefix>_fates_flux.csv`, `_bc.csv` | daily fluxes and soil boundary conditions of the first FATES site |
| `<prefix>_fates_alloc.csv`, `_stock.csv`, `_mort.csv` | allocation, stocks and mortality |
| `<prefix>_fates.log` | FATES log, warnings and run totals |
| `<prefix>_fates_mgmt.csv` | management events (`-demog_mgmt`) |

FATES sites run in parallel (OpenMP): set `OMP_NUM_THREADS`. The "time cost" RHESSys prints is CPU time summed over threads. The end-of-run management totals in the FATES log can differ in the last digits between identical runs (summed in the parallel loop); per-site outputs do not.

**Known limitations.** P is prescribed (RHESSys has no P cycle). Soil biogeochemistry needs recalibrating after a FATES spin-up, because FATES litter chemistry and dead-wood rates differ from legacy.

---

## 11. Other output changes

- **Basin monthly and yearly** output gains `streamflow_NH4 streamflow_DON streamflow_DOC` (patch + groundwater export to streams, g/m²), `N_loss` (denitrification + stream NO3 + NH4 + DON + PON) and `streamflow_POC streamflow_PON` (leaf litter into streams + organic matter on eroded sediment).
- **Patch yearly** output gains `NO3_loss`, soil NO3 out − in (net lateral export).
- The always-on "output_filter_output_daily succeeded" message is gone.

---

## 12. Bug fixes that change results compared with upstream (no flag needed)

| Fix | Effect before the fix |
|---|---|
| root-litter immobilisation scaled by available mineral N (`update_decomp_root.c`) | the immobilisation shortfall created N |
| a negative cpool/npool kept as a debt in mortality (`update_mortality.c`) | npool was zeroed, deleting N |
| CWD fragmentation N at the pool's own N:C | CWD N went negative, creating litter N |
| `-climrepeat` | each repeat cycle started one day late |
| kinematic-wave channel geometry used slope^+0.5 | channel areas about slope^0.6 too small |
| `atm_CO2` zone key had a trailing space | the def value was never read (always 322 ppm) |
| NH4 deposition | went to the surface pool; now to soil NH4 |
| `FERT_TO_SOIL` | now the documented 66 % daily incorporation |
| `-gwtoriparian` | non-riparian groundwater outflow left the model; riparian soil got the square of its share; most solutes vanished |
| hillslope groundwater NH4, DON, DOC | zeroed at initialisation instead of read from the worldfile |
| yearly hillslope stream NO3 and NH4 | accumulators swapped |
| dead-leaf turnover | C4 grass rate, cap at the pool, uninitialised rates |
| stream routing (`-str`) | out-of-bounds write for reaches without a neighbouring hillslope; division by a zero reach length; hillslope groundwater base flow not routed through the reaches |
| input vpd | NaN longwave when vpd exceeded saturation |

**Consequence:** spin-ups made with upstream RHESSys are not in equilibrium with this code. Spin up again before comparing.
