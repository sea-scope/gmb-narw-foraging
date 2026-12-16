# The pipeline

Open `gmb-narw-foraging.Rproj`, then `source("run_narw.R")`. Each step reads the files the earlier steps wrote, so any single step can also be run on its own. The design behind each step is in [`../docs/methods.md`](../docs/methods.md).

## Steps

| Step | Script | Does | Writes |
|---|---|---|---|
| — | `00_settings.R` | the run settings (`SPUE_FILE`, `RET_METRIC`, `RET_SURVEYED_ONLY`, `RUN_TAG`) and the output folders; sourced by 01 and 06–12 | — |
| 1 | `01_load_spue.R` | annual SPUE (Aug 1 – Sep 30, GMB 150 m polygon), the 2-week bins, and which fortnights were surveyed | `spue_annual.csv`, `spue_bins.csv`, `spue_bins_effort.csv` |
| 2 | `02_load_connectivity.R` | backward particle tracking → fraction of GMB particles from each source, per release day | `connectivity_daily.csv` |
| 3 | `03_load_retention.R` | forward particle tracking from GMB → retention per SPUE day (trailing 28 days), both FVCOM eras; the release-level runs, with quality checks | `retention_spue_day.csv`, `retention_daily.csv` |
| 4 | `04_load_environment.R` | DFO *Calanus* biomass (daily-interpolated), satellite SST and chlorophyll (8-day) | `biomass_daily.csv`, `satellite_8day.csv` |
| 5 | `05_build_supply.R` | one supply value per year × FVCOM era × source, including CPR accumulation (WSS) | `supply_year.csv` |
| 6 | `06_build_annual.R` | analysis tables (GoM3 / GoM4 / pooled) and checks before fitting | `annual_gom3.csv`, `annual_gom4.csv`, `annual_pooled.csv`, `bin_terms.csv`; `06_*` checks |
| 7 | `07_indicator_screen.R` | Layer A: each of 18 indicators alone as a smooth, against 5 rules; shape, threshold, and the straight-line fit beside it | `07_screen.csv`, `07_screen_smooths.png` |
| 8 | `08_model_comparison.R` | Layer B: AICc comparison, 339 specifications (Tier 1) and 104 (Tier 2), every term a smooth, each also fitted as straight lines; shape, threshold and effect sizes | `08_*` |
| 9 | `09_figures.R` | figures: connectivity, WSS accumulation, effect sizes, model comparison | `09_*.png` |
| 10 | `10_perbin_models.R` | the 2-week analysis: 22 GAMs with a year random effect; random-effect-out, seasonal and projection sensitivities | `10_perbin_*` |
| 11 | `11_perbin_checks.R` | additions to the 2-week analysis (sensitivity): WSS accumulation on its own, drop-year refits, residual autocorrelation | `11_perbin_*` |
| 12 | `12_diagnostics.R` | checks on the annual models that 08 selects: drop-year refits, residual autocorrelation, an AR(1)-corrected fit, concurvity, basis size | `12_*` |

Outputs:

- prepared data: `data/narw/prepared/` (not in the repo; carries SPUE)
- tables: `summaries/narw/` (not in the repo; carries SPUE)
- figures: `plots/narw/` (in the repo, shared with NARWC's permission)

Table and figure names start with the step that wrote them.

## Standalone scripts

Not run by `run_narw.R`.

| Script | Does | Writes |
|---|---|---|
| `map_study_area.R` | study-area map for the project page: bathymetry, the Grand Manan Basin box and feature labels (marmap; internet on first run) | `site/img/map_gulf_of_maine.png` |

## Settings

All in `00_settings.R`.

- **`SPUE_FILE`**: which annual SPUE file is the response.
  - Main run: `SPUE_Aug2Sep_GMB150.csv`, the foraging window and the polygon every other GMB term uses.
  - The alternatives (critical habitat; Jul–Oct) are for sensitivity runs.
  - Local terms (SST, biomass, retention) are averaged over the same days as the chosen SPUE window.
- **`RET_METRIC`**: the retention predictor `ret_GMB`.
  - Main run: `occ150_28`. For each SPUE day, the share of the release made 28 days earlier (in GMB_200, 1 m above bottom) that is inside GMB_150 on the SPUE day. Particles that left and came back count. A bin or the annual window takes the mean over its SPUE days. Raw scale.
  - `frac150_28` (the share that never left) is the retention sensitivity.
- **`RET_SURVEYED_ONLY`**: FALSE in the main run. TRUE averages retention over the fortnights surveyed that year; it is meant for the Jul–Oct SPUE file.
- **`RUN_TAG`**: `""` for the main run.
  - A sensitivity run sets a tag and its listed setting(s). Its outputs then go to `data/narw/prepared/<tag>/`, `summaries/narw/<tag>/` and `plots/narw/<tag>/`, so the main outputs are never overwritten.
  - Rerun 01 and 06–12; steps 02–05 don't depend on the settings. Every step prints which run it is on.
  - The sensitivity runs are `sens_ret_frac150` and `sens_spue_crithab`.

## Inputs

| File | From |
|---|---|
| `SPUE_Aug2Sep_GMB150.csv` (+ 3 alternatives, `SPUE_2wk.csv`) | computed by D. Pendleton (NOAA Northeast Fisheries Science Center) from North Atlantic Right Whale Consortium data, with a README on provenance and polygons. Not in the repo: in the data folder (`settings.R`, `SPUE_RAW_DIR`) |
| `inputs/particle_tracking/combined_PT_data.csv` | backward particle tracking (connectivity); `gom-particle-tracking` |
| `inputs/particle_tracking/PT_retention_trailing28_GMB_superD_Jul.csv` | retention per SPUE day, both eras; built by `r/retention/GMB_retention_trailing28.R` in `gom-particle-tracking` |
| `inputs/particle_tracking/PT_retention_GMB_superD_Forward_Jul.csv`, `PT_retention_GMB_gom4_superD_Forward_Jul.csv` | the release-level forward runs (GoM3, GoM4); quality checks and the record |
| `inputs/data_products/cpr_wss_annual_index.csv`, `cpr_wss_daily.csv` | Western Scotian Shelf CPR index and daily values; `gom-plankton-data-products/cpr` |
| `inputs/data_products/DFO_biomass_summary.csv` | DFO *C. finmarchicus* biomass model, per polygon; `gom-plankton-data-products/spm_biomass` |
| `inputs/data_products/satellite_summary.csv` | satellite SST and chlorophyll, 8-day, per polygon; `gom-plankton-data-products/satellite` |

Source repo and commit for each copy: [`../inputs/MANIFEST.md`](../inputs/MANIFEST.md).
