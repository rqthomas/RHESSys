# libfates build recipe for the RHESSys FATES host

This folder holds everything needed to build `libfates.a` for RHESSys, apart from the FATES
source itself: `CMakeLists.txt` (standalone build), `shims/` (stand-ins for the CESM `shr_*` and
CLM seed-dispersal/MPI modules FATES expects from a climate model) and the host patch.

## Host patch

`rhessys_host_patches.patch` is applied to NGEET/fates at tag `sci.1.93.2_api.46.0.0`
(commit `ec37ae8b`) before libfates is built. It adds the hooks the RHESSys host
(`../rhessys_veg_host.c`, `../rhessys_fates.F90`, `../rhessys_fates_mgmt.F90`) uses:

- host-scheduled logging trigger, per-cohort harvest rates and whole above-ground harvest
  switch for the forest-management module (EDLoggingMortalityMod, EDPatchDynamicsMod,
  EDMortalityFunctionsMod)
- leaf export: the share of a site's fresh leaf litter the host takes out before it enters the
  FATES litter pool (e.g. stream-side leaves falling into the channel)
- canopy-structure fix: the scratch vectors are sized for the cohorts actually in the patch
  (EDCanopyStructureMod)
- per-site `fates_mort_disturb_frac` (2026-10-30): `ed_site_type%host_mort_disturb_frac` (< 0 = use the
  parameter), set by the host (`-demog_mort_disturb <frac> <patch IDs>`); used in Mortality_Derivative,
  disturbance_rates, spawn_patches and mortality_litter_fluxes (EDTypesMod, EDMortalityFunctionsMod,
  EDPatchDynamicsMod). Previous patch: rhessys_host_patches.patch.pre_mortdisturb
- browse mortality of small saplings (2026-10-30): EDMortalityFunctionsMod host_browse_rate / _height / _mask
  (rate <= 0 = off) add a rate (1/yr) to background mortality of tree cohorts below a height in the listed PFTs; set
  by the host (`-demog_browse <rate> <height m> <PFT list>`). Previous patch: rhessys_host_patches.patch.pre_browse
- phenology fix: growing degree days also accumulate in the `nevercold` state, so a site whose
  cold leaf-off comes more than 400 days after the previous one still leafs out (EDPhysiologyMod)
- inventory cohort age fix (2026-11-08): FatesInventoryInitMod sets `temp_cohort%coage = 0` (the stock
  code never sets it, so inventory cohorts carry uninitialised memory, often NaN; a NaN coage fails every
  fusion test in fuse_cohorts, and a stand with more size classes than fates_maxcohort aborts with
  "exceeded reasonable expectation of cohort fusion"). Previous patch: rhessys_host_patches.patch.pre_coage
- litter passthrough (2026-10-19; `host_litter_passthrough`, EDLoggingMortalityMod / EDPhysiologyMod CWDOut):
  all fine litter (leaf and fine-root fines, pool plus today's input) goes to the host the day it falls. Set by
  `-demog_litter_direct`.
- dead-wood passthrough (2026-12-14; `host_cwd_passthrough`, same modules): all coarse woody debris, above and
  below ground (pool plus today's input), goes to the host the day it forms; the host adds it to the legacy
  stratum CWD pools, which fragment at the legacy `kfrag`. Also set by `-demog_litter_direct`.
- leaf-to-fine-root cap (2026-10-24; `host_l2fr_max`, PRTAllometricCNPMod): upper bound on the dynamic l2fr
  (`-demog_l2fr_max`); <= 0 = none.
- extra termination density (2026-10-27; `host_min_npm2`, EDCohortDynamicsMod): cohorts below this density
  are terminated like min_npm2 (`-demog_min_n`, stems/ha); <= 0 = stock.
- suppression mortality (2026-11-01; `host_supp_*`, EDMortalityFunctionsMod): growth-dependent extra
  mortality for slow-growing small cohorts (`-demog_suppress`); gcrit <= 0 = off.
- Jenkins small-stem leaf allometry (2026-11-30; `allom_lmode` 6, FatesAllometryMod
  `d2blmax_2pwr_jenkins`): the 2par_pwr leaf biomass with the Jenkins et al. (2003) foliage-ratio shape
  below the diameter where it bottoms out; crown area as lmode 2. A parameter-file option, no host flag.

The patch is the diff of `fates_lib/src` (backup files `*.pre_*` excluded) against the stock tag; regenerated
2026-12-14 and checked that it applies cleanly and reproduces `fates_lib/src`. Previous patch:
rhessys_host_patches.patch.pre_cwdpass (lacks the dead-wood passthrough and lmode 6; still has the leaf-N:C Vcmax
option `-demog_nvcmax`, removed 2026-12-14 with the host flag).

With the hooks unused, FATES behaves like the stock tag. Apply from the FATES source folder:

## Build

From the parent folder of the RHESSys repo:

    git clone --depth 1 --branch sci.1.93.2_api.46.0.0 https://github.com/NGEET/fates.git fates_lib/src
    (cd fates_lib/src && patch -p1 < ../../RHESSys/rhessys/fates/libfates/rhessys_host_patches.patch)
    cmake -S RHESSys/rhessys/fates/libfates -B fates_lib/build && cmake --build fates_lib/build -j8
    cd RHESSys/rhessys && make clobber PGM=__none__ && make fates=T PGM=rhessys7.5_fates_strtemp

`FATES_SRC` defaults to `<parent>/fates_lib/src`; pass `-DFATES_SRC=<path>` for another source
folder. The makefile's default `FATES_DIR` is `../../fates_lib/build`. The CCR kit's
`build.sh --fates` runs these steps.
