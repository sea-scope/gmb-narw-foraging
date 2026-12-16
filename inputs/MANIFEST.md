# Inputs: where each file comes from

The public inputs to the analysis, copied from the two sea-scope repos that build them. The copies are byte-identical to the source files at the commits below.

To refresh after a source repo changes: copy the file again, update its row (commit, date), rerun `run_narw.R` from the top.

The right whale SPUE files are not here: they are NARWC data, kept outside the repo (`settings.R`).

## From `sea-scope/gom-plankton-data-products` (commit `54dc6e5`, copied 2026-11-13)

| File here | Path in the source repo | Read by |
|---|---|---|
| `data_products/DFO_biomass_summary.csv` | `spm_biomass/summaries/DFO_biomass_summary.csv` | `R/04_load_environment.R` |
| `data_products/satellite_summary.csv` | `satellite/summaries/satellite_summary.csv` | `R/04_load_environment.R` |
| `data_products/cpr_wss_annual_index.csv` | `cpr/data/cpr_wss_annual_index.csv` | `R/06_build_annual.R`, `R/10_perbin_models.R` |
| `data_products/cpr_wss_daily.csv` | `cpr/data/cpr_wss_daily.csv` | `R/05_build_supply.R` |

## From `sea-scope/gom-particle-tracking` (commit `c2e1fcd`, copied 2026-11-13)

| File here | Path in the source repo | Read by |
|---|---|---|
| `particle_tracking/combined_PT_data.csv` | `outputs/connectivity/combined_PT_data.csv` | `R/02_load_connectivity.R` |
| `particle_tracking/PT_retention_trailing28_GMB_superD_Jul.csv` | `outputs/retention/PT_retention_trailing28_GMB_superD_Jul.csv` | `R/03_load_retention.R` (the retention input) |
| `particle_tracking/PT_retention_GMB_superD_Forward_Jul.csv` | `outputs/retention/PT_retention_GMB_superD_Forward_Jul.csv` | `R/03_load_retention.R` (GoM3 release-level runs) |
| `particle_tracking/PT_retention_GMB_gom4_superD_Forward_Jul.csv` | `outputs/retention/PT_retention_GMB_gom4_superD_Forward_Jul.csv` | `R/03_load_retention.R` (GoM4 release-level runs) |

## Not in the repo (data folder, `settings.R`)

| File | Data folder path | Read by | Why not public |
|---|---|---|---|
| SPUE files (`SPUE_Aug2Sep_GMB150.csv`, 3 alternatives, `SPUE_2wk.csv`, README), computed by D. Pendleton (NOAA Northeast Fisheries Science Center) | `narw_spue/` | `R/01_load_spue.R` | NARWC data-sharing terms |
