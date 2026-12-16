## 00_settings.R
##
## The run settings, in one place. Steps 01 and 06-12 source this file, so a
## sensitivity run means editing this file only.
##
## MAIN RUN:
##   SPUE_FILE         = "SPUE_Aug2Sep_GMB150.csv"  annual SPUE, Aug 1 - Sep 30, GMB 150 m polygon
##   RET_METRIC        = "occ150_28"                retention: fraction of a GMB_200 release inside
##                                                  GMB_150 28 days later (trailing 28-day window;
##                                                  raw scale) -- 03 and 06 headers
##   RET_SURVEYED_ONLY = FALSE                      average retention over every SPUE day in the
##                                                  window, surveyed or not. TRUE averages over
##                                                  surveyed fortnights only; it is meant for the
##                                                  Jul-Oct SPUE file, where July and October were
##                                                  surveyed in only about a third of the years.
##   RUN_TAG           = ""                         "" = the main run
##
## SENSITIVITY RUNS -- reported beside the main result, never promoted to it.
## Set RUN_TAG to the run's name and change the setting(s) listed. The run's
## outputs then go to subfolders named by the tag:
##   data/narw/prepared/<tag>/   summaries/narw/<tag>/   plots/narw/<tag>/
## so the main outputs are never overwritten. Rerun 01 and 06-12 (02-05 do not
## depend on these settings). Set everything back to the main values afterwards;
## every step prints which run it is on.
##
##   RUN_TAG = "sens_ret_frac150"    RET_METRIC = "frac150_28"
##       retention as the fraction that never left GMB_150 in the 28 days.
##       Run 01 and 06-12 (retention changes at bin level too).
##   RUN_TAG = "sens_spue_crithab"   SPUE_FILE  = "SPUE_Aug2Sep_CritHab.csv"
##       SPUE for the Bay of Fundy critical habitat polygon.
##       Run 01 and 06-09: step 10 always uses the 2-week GMB 150 m file, so it
##       would reproduce the main run.
##
## Retention look-back: 28 days, for an ecological reason -- a longer window
## gives prey more opportunity to accumulate in, or leave, the basin. No second
## look-back is fitted: that would be a search for the better-performing
## variable, not a sensitivity.

## Main run
SPUE_FILE         <- "SPUE_Aug2Sep_GMB150.csv"
RET_METRIC        <- "occ150_28"
RET_SURVEYED_ONLY <- FALSE
RUN_TAG           <- ""

## Sensitivity: retention as the fraction that never left GMB_150
# SPUE_FILE         <- "SPUE_Aug2Sep_GMB150.csv"
# RET_METRIC        <- "frac150_28"
# RET_SURVEYED_ONLY <- FALSE
# RUN_TAG           <- "sens_ret_frac150"

## Sensitivity: SPUE for the critical habitat polygon
# SPUE_FILE         <- "SPUE_Aug2Sep_CritHab.csv"
# RET_METRIC        <- "occ150_28"
# RET_SURVEYED_ONLY <- FALSE
# RUN_TAG           <- "sens_spue_crithab"


## ---------------------------------------------------------------------------
## Folders
## ---------------------------------------------------------------------------
## base_prep holds the shared inputs written by 02-05 (connectivity, retention,
## biomass and satellite, CPR, supply), which are the same for every run.
## Everything that depends on the settings -- SPUE (01), the analysis tables
## (06), and the tables and figures from 06-12 -- goes to the run's own folders.

base_prep <- "data/narw/prepared"
run_prep  <- if (RUN_TAG == "") base_prep        else file.path(base_prep, RUN_TAG)
out_summ  <- if (RUN_TAG == "") "summaries/narw" else file.path("summaries/narw", RUN_TAG)
out_plots <- if (RUN_TAG == "") "plots/narw"     else file.path("plots/narw", RUN_TAG)
for (d in c(run_prep, out_summ, out_plots)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

cat("Run:", if (RUN_TAG == "") "MAIN" else paste0("SENSITIVITY '", RUN_TAG, "'"),
    "| SPUE:", SPUE_FILE, "| retention:", RET_METRIC,
    if (RET_SURVEYED_ONLY) "(surveyed bins only)" else "", "\n")
