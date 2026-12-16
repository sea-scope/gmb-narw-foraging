## run_narw.R
##
## Runs the right whale foraging-habitat analysis at Grand Manan Basin, start
## to finish. Open gmb-narw-foraging.Rproj first so paths resolve from the repo
## root.
##
## Each step reads the files written by the steps before it, so any step can
## also be opened and run on its own. Full description: R/README.md.
##
## The settings live in R/00_settings.R, which 01 and 06-12 source:
##   SPUE_FILE           which annual SPUE file is the response
##   RET_METRIC          retention measure (occ150_28: share in the basin after 28 days)
##   RET_SURVEYED_ONLY   retention over surveyed fortnights only (Jul-Oct sensitivity)
##   RUN_TAG             "" = the main run; a tag sends a sensitivity run's outputs
##                       to their own subfolders. For a sensitivity run, rerun 01 and 06-12.
## The path to the SPUE files (outside the repo) is in settings.R. The public
## inputs (data products, particle tracking) are in inputs/, listed in
## inputs/MANIFEST.md.

source("R/01_load_spue.R")             # response: annual SPUE
source("R/02_load_connectivity.R")     # particle tracking: supply to GMB by release day
source("R/03_load_retention.R")        # particle tracking: retention per SPUE day (both eras)
source("R/04_load_environment.R")      # DFO Calanus biomass, satellite SST and chl
source("R/05_build_supply.R")          # supply per year x era x source, incl. CPR accumulation
source("R/06_build_annual.R")          # analysis tables + checks
source("R/07_indicator_screen.R")      # Layer A: each indicator alone, as a smooth
source("R/08_model_comparison.R")      # Layer B: AICc model comparison, all terms smooth
source("R/09_figures.R")               # figures
source("R/10_perbin_models.R")         # the 2-week analysis
source("R/11_perbin_checks.R")         # 2-week additions: WSS accumulation alone, drop-year, residuals
source("R/12_diagnostics.R")           # checks on the selected annual models

cat("\nPipeline complete.\n")
