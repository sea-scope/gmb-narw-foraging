## 01_load_spue.R  (step 1 of 12)
##
## The response: right whale sightings per unit effort (SPUE) at Grand Manan
## Basin, one value per year.
##
## Source: annual SPUE files computed by D. Pendleton (NOAA Northeast Fisheries Science Center)
## from North Atlantic Right Whale Consortium survey data. Each value is
## effort-weighted over the whole window (total sightings / total effort).
## 0 = effort but no whales (a real zero). Four versions -- two windows x two
## polygons. Provenance and polygon coordinates are in the README beside the
## files. The files are NARWC data and are not in this repo: they live in the
## data folder (settings.R, SPUE_RAW_DIR).
##
##   SPUE_Aug2Sep_GMB150.csv    Aug 1 - Sep 30, GMB 150 m isobath polygon   <- DEFAULT
##   SPUE_Aug2Sep_CritHab.csv   Aug 1 - Sep 30, BoF critical habitat
##   SPUE_Jul2Oct_GMB150.csv    Jul 1 - Oct 31, GMB 150 m isobath polygon
##   SPUE_Jul2Oct_CritHab.csv   Jul 1 - Oct 31, BoF critical habitat
##
## Why the default:
##   - Aug-Sep is the foraging window. Survey effort outside Aug-Sep is
##     collinear with year, and there is little July or October survey data.
##   - The GMB 150 m polygon is the one every other GMB term uses
##     (connectivity, SST, biomass, retention).
## The critical habitat and Jul-Oct versions are sensitivity checks: set
## SPUE_FILE and a RUN_TAG in 00_settings.R, then rerun 01 and 06-12.
##
## The 2-week file (SPUE_2wk.csv) is also read, for three things:
##   - the record of how many fortnights in each year's window had effort;
##   - the within-season variance check in 06 and the 2-week analysis (10);
##   - which fortnights were surveyed each year, all nine (Jul 1 - Oct 31), for
##     the Jul-Oct sensitivity, where retention is averaged over surveyed
##     fortnights only (RET_SURVEYED_ONLY, 00_settings.R).
##
## Writes (to the run's folder: data/narw/prepared/ for the main run, or
## data/narw/prepared/<RUN_TAG>/ for a sensitivity run -- see 00_settings.R)
##   spue_annual.csv        one row per year: the response, with its window
##   spue_bins.csv          surveyed 2-week bins 3-7 (for 06's checks and 10)
##   spue_bins_effort.csv   all nine 2-week bins per year, surveyed TRUE / FALSE

library(dplyr)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("settings.R")        # SPUE_RAW_DIR: the SPUE files, outside the repo
source("R/00_settings.R")   # SPUE_FILE, RUN_TAG and the output folders

spue_dir  <- SPUE_RAW_DIR
keep_bins <- 3:7                           # 2-week bins in the foraging window (~Jul 29 - Oct 6)
out_dir   <- run_prep                      # data/narw/prepared/ for the main run


## ===========================================================================
## 1. Annual SPUE
## ===========================================================================
## season_id is "YEAR_DOYSTART_DOYEND"; the window shifts by one day in leap
## years (Aug 1 is day 213, or 214 in a leap year). doy_start / doy_end are
## kept so 06 can average the predictors over exactly the same days.

annual_raw <- read.csv(file.path(spue_dir, SPUE_FILE), stringsAsFactors = FALSE)
id_parts   <- strsplit(annual_raw$season_id, "_", fixed = TRUE)

spue_annual <- annual_raw %>%
  mutate(year      = as.integer(sapply(id_parts, `[`, 1)),
         doy_start = as.integer(sapply(id_parts, `[`, 2)),
         doy_end   = as.integer(sapply(id_parts, `[`, 3)),
         spue      = suppressWarnings(as.numeric(spue)),
         spue_source = SPUE_FILE) %>%
  select(year, doy_start, doy_end, spue, spue_source) %>%
  arrange(year)

cat("annual SPUE from", SPUE_FILE, ":", nrow(spue_annual), "years (",
    min(spue_annual$year), "-", max(spue_annual$year), ") | missing:", sum(is.na(spue_annual$spue)),
    "| zero:", sum(spue_annual$spue == 0, na.rm = TRUE), "\n")
cat("window (day of year):", paste(unique(paste(spue_annual$doy_start, spue_annual$doy_end, sep = "-")), collapse = ", "), "\n")

## The other three versions, side by side, for reference.
all_files <- c("SPUE_Aug2Sep_GMB150.csv", "SPUE_Aug2Sep_CritHab.csv",
               "SPUE_Jul2Oct_GMB150.csv", "SPUE_Jul2Oct_CritHab.csv")
versions <- data.frame(year = spue_annual$year)
for (f in all_files) {
  v <- read.csv(file.path(spue_dir, f), stringsAsFactors = FALSE)
  versions[[sub("SPUE_(.*)\\.csv", "\\1", f)]] <- suppressWarnings(as.numeric(v$spue))[
    match(versions$year, as.integer(sapply(strsplit(v$season_id, "_"), `[`, 1)))]
}
cat("\nthe four SPUE versions -- Spearman correlation across years:\n")
print(round(cor(versions[, -1], method = "spearman", use = "pairwise.complete.obs"), 3))


## ===========================================================================
## 2. The 2-week bins (record and within-season check only)
## ===========================================================================

bins_raw  <- read.csv(file.path(spue_dir, "SPUE_2wk.csv"), stringsAsFactors = FALSE)
bin_parts <- strsplit(bins_raw$season_id, "_", fixed = TRUE)

spue_bins <- bins_raw %>%
  mutate(year      = as.integer(sapply(bin_parts, `[`, 1)),
         doy_start = as.integer(sapply(bin_parts, `[`, 2)),
         doy_end   = as.integer(sapply(bin_parts, `[`, 3)),
         spue      = suppressWarnings(as.numeric(spue))) %>%
  arrange(year, doy_start) %>%
  group_by(year) %>% mutate(bin = row_number()) %>% ungroup() %>%   # bin index within year (leap-year safe)
  filter(bin %in% keep_bins, !is.na(spue)) %>%                    # foraging-window bins with effort
  mutate(span_days = doy_end - doy_start + 1L,
         doy_mid   = (doy_start + doy_end) / 2) %>%
  select(year, bin, doy_start, doy_end, doy_mid, span_days, spue)

## All nine fortnights (Jul 1 - Oct 31), with whether each had survey effort
## (NA in the SPUE file = no effort). Used by 06 only when RET_SURVEYED_ONLY is
## TRUE (the Jul-Oct sensitivity).
bins_effort <- bins_raw %>%
  mutate(year      = as.integer(sapply(bin_parts, `[`, 1)),
         doy_start = as.integer(sapply(bin_parts, `[`, 2)),
         doy_end   = as.integer(sapply(bin_parts, `[`, 3)),
         surveyed  = !is.na(suppressWarnings(as.numeric(spue)))) %>%
  arrange(year, doy_start) %>%
  group_by(year) %>% mutate(bin = row_number()) %>% ungroup() %>%
  select(year, bin, doy_start, doy_end, surveyed)

cat("\nyears with effort in each of the nine fortnights (bin 1 = Jul 1-14):\n")
print(as.data.frame(bins_effort %>% group_by(bin) %>%
  summarise(first_day = min(doy_start), years_surveyed = sum(surveyed), years = n(), .groups = "drop")))

## How many of the five fortnights had survey effort each year.
spue_annual <- spue_annual %>%
  left_join(spue_bins %>% count(year, name = "n_bins_surveyed"), by = "year")

cat("\nyears with fewer than 5 surveyed fortnights:\n")
print(as.data.frame(spue_annual %>% filter(n_bins_surveyed < 5) %>% select(year, n_bins_surveyed, spue)))


## ===========================================================================
## 3. Write
## ===========================================================================

write.csv(spue_annual, file.path(out_dir, "spue_annual.csv"), row.names = FALSE)
write.csv(spue_bins,   file.path(out_dir, "spue_bins.csv"),   row.names = FALSE)
write.csv(bins_effort, file.path(out_dir, "spue_bins_effort.csv"), row.names = FALSE)
cat("\nwrote spue_annual.csv (", SPUE_FILE, "), spue_bins.csv and spue_bins_effort.csv to", out_dir, "\n")
