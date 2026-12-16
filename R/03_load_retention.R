## 03_load_retention.R  (step 3 of 12)
##
## How well Grand Manan Basin holds deep Calanus: forward particle tracking
## from inside the basin, particles held 1 m above the bottom (diapause depth).
##
## THE PREDICTOR (chosen on the properties of the measure alone; no candidate
## was fitted against SPUE to choose it):
##   occ150_28 = for each SPUE day t, the release made on day t - 28 (2,509
##               particles seeded in GMB_200, 1 m above bottom): the fraction of
##               its particles inside GMB_150 (the 150 m isobath = the SPUE
##               polygon) on day 28, i.e. on the SPUE day itself. Particles that
##               left and came back count. Raw scale, no transform.
##   A 2-week bin or the annual window takes the mean over its SPUE days -- one
##   release per SPUE day (bin 3, Jul 29 - Aug 11 -> releases Jul 1-14; the
##   annual Aug 1 - Sep 30 window -> releases Jul 4 - Sep 2).
##   Why 28 days: a longer window gives prey more opportunity to accumulate in,
##   or leave, the basin; 28 days is also the longest look-back the
##   Jul 1 - Sep 30 releases allow for bin 3. No shorter look-back is fitted (a
##   second look-back would be a search for the better variable, not a
##   sensitivity).
##   Sensitivity: frac150_28 = fraction that never left GMB_150 by day 28.
##   Carried for the record, not a candidate: occ200_mean28 (GMB_200).
## Why occupancy of GMB_150: presence in the whale polygon on the SPUE day is
## what matters, brief crossings of the 150 m line do not; the measure is
## well-behaved untransformed; it has real bin-level variance in both FVCOM
## eras; and GoM3 and GoM4 are on the same scale (2016 ratio 1.05; no GoM4 year
## outside the GoM3 range, though the 2016 day-to-day correlation is -0.03).
##
## Sources (inputs/particle_tracking/, copied from the gom-particle-tracking repo; inputs/MANIFEST.md):
##   PT_retention_trailing28_GMB_superD_Jul.csv    THE INPUT. One row per era x
##       year x SPUE day, SPUE days Jul 29 - Oct 28, both eras (2016 in both).
##       Built by r/retention/GMB_retention_trailing28.R in gom-particle-tracking
##       from the release-level files below. Its span is the input's extent,
##       NOT an analysis window: 06 keeps only the SPUE days inside each window
##       (annual Aug 1 - Sep 30; 2-week bins 3-7, Jul 29 - Oct 6). Days after
##       Oct 6 are used only by the Jul-Oct sensitivity.
##   PT_retention_GMB_superD_Forward_Jul.csv (GoM3 1987-2016) and
##   PT_retention_GMB_gom4_superD_Forward_Jul.csv (GoM4 2016-2022): the
##       release-level runs (daily releases Jul 1 - Sep 30, 2,509 particles each,
##       61 daily snapshots). Read for quality checks and the record.
## Eras are used as for connectivity: fitted on GoM3, with the projection onto
## 2017-2020 and the pooled era check reported after.
##
## Release-level measures carried in retention_daily.csv (record only):
##   exp200       mean days inside GMB_200 over 60 days, counting returns
##   ret150_mean  mean days to first exit from GMB_150, capped at 60
##   ret150_frac  fraction never leaving GMB_150 in 60 days
##   exp150       exposure for GMB_150
##   ret200_mean / ret200_median   first exit from GMB_200 (tidal, ~2-3 days)
##
## Writes
##   data/narw/prepared/retention_daily.csv     one row per era x release day (record)
##   data/narw/prepared/retention_spue_day.csv  one row per era x SPUE day (THE INPUT to 06)

library(dplyr)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

in_ret_gom3 <- "inputs/particle_tracking/PT_retention_GMB_superD_Forward_Jul.csv"
in_ret_gom4 <- "inputs/particle_tracking/PT_retention_GMB_gom4_superD_Forward_Jul.csv"   # GoM4, 2016-2022
in_ret_t28  <- "inputs/particle_tracking/PT_retention_trailing28_GMB_superD_Jul.csv"     # the input: retention per SPUE day
out_dir     <- "data/narw/prepared"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)


## ===========================================================================
## 1. Read
## ===========================================================================
## check.names = FALSE keeps the four column names that contain spaces as they
## are (e.g. `mean particle depth`). NaN in the file reads as NaN, which is.na()
## treats as missing.

ret_raw <- bind_rows(read.csv(in_ret_gom3, check.names = FALSE, stringsAsFactors = FALSE),
                     read.csv(in_ret_gom4, check.names = FALSE, stringsAsFactors = FALSE))
cat("retention file(s):", nrow(ret_raw), "rows | experiments:",
    paste(unique(ret_raw$Experiment), collapse = ", "), "\n")


## ===========================================================================
## 2. Quality checks
## ===========================================================================
## Every release should have 61 daily snapshots (day 0-60) and no particles
## with missing positions. A truncated or missing run has all retention
## columns NaN.

cat("\nreleases per year:\n");                 print(table(ret_raw$Year))
cat("n_snapshots != 61:", sum(ret_raw$n_snapshots != 61), "\n")
cat("n_bad_particles > 0:", sum(ret_raw$n_bad_particles > 0), "\n")
cat("duplicate Experiment + Excel_Date:", sum(duplicated(ret_raw[, c("Experiment", "Excel_Date")])), "\n")
cat("missing values per retention column:\n")
print(sapply(ret_raw[, c("exposure_200", "exposure_150", "mean_ret_150", "median_ret_150", "frac_ret_150",
                         "mean_ret_200", "median_ret_200", "frac_ret_200")],
             function(x) sum(is.na(x))))


## ===========================================================================
## 3. Tidy columns
## ===========================================================================

ret <- ret_raw %>%
  mutate(era   = ifelse(grepl("gom4", Experiment, ignore.case = TRUE), "GoM4", "GoM3"),
         date  = as.Date(sprintf("%d-%02d-%02d", Year, Month, Day)),
         doy   = as.integer(format(date, "%j"))) %>%
  transmute(era, experiment = Experiment, year = Year, month = Month, day = Day, doy,
            ret150_mean    = mean_ret_150,
            ret150_frac    = frac_ret_150,
            ret200_mean    = mean_ret_200,
            ret200_median  = median_ret_200,
            exp150         = exposure_150,
            exp200         = exposure_200) %>%
  arrange(era, year, doy)

cat("\nretention measures, all releases (quantiles):\n")
print(round(sapply(ret[, c("exp200", "exp150", "ret150_mean", "ret150_frac", "ret200_mean")],
                   quantile, probs = c(0, 0.1, 0.5, 0.9, 1), na.rm = TRUE), 2))


## ===========================================================================
## 4. The input: retention per SPUE day (trailing 28 days)
## ===========================================================================
## One row per era x year x SPUE day. Checks: 92 SPUE days (Jul 29 - Oct 28)
## per era x year, no duplicates, no missing values, and every release made
## exactly 28 days before its SPUE day.

t28 <- read.csv(in_ret_t28, stringsAsFactors = FALSE) %>%
  mutate(spue_date    = as.Date(spue_date),
         release_date = as.Date(release_date))

cat("\ntrailing-28 file:", nrow(t28), "rows\n")
print(as.data.frame(t28 %>% group_by(era) %>%
  summarise(years = paste0(min(year), "-", max(year)), n_years = n_distinct(year),
            spue_days_per_year = paste(unique(table(year)), collapse = "/"),
            first_spue_day = format(min(spue_date), "%b %d"), last_spue_day = format(max(spue_date), "%b %d"),
            .groups = "drop")))
cat("duplicate era + SPUE day:", sum(duplicated(t28[, c("era", "spue_date")])), "\n")
cat("release not 28 days before the SPUE day:", sum(as.numeric(t28$spue_date - t28$release_date) != 28), "\n")
cat("missing values:\n")
print(sapply(t28[, c("occ150_28", "frac150_28", "occ200_mean28")], function(x) sum(is.na(x))))

ret_day <- t28 %>%
  transmute(era, year, spue_date, spue_doy, release_date,
            occ150_28, frac150_28, occ200_mean28) %>%
  arrange(era, year, spue_doy)

cat("\noccupancy at day 28, all SPUE days (quantiles):\n")
print(round(sapply(ret_day[, c("occ150_28", "frac150_28")], quantile, probs = c(0, 0.1, 0.5, 0.9, 1)), 3))


## ===========================================================================
## 5. Write
## ===========================================================================

write.csv(ret,     file.path(out_dir, "retention_daily.csv"),    row.names = FALSE)
write.csv(ret_day, file.path(out_dir, "retention_spue_day.csv"), row.names = FALSE)
cat("\nwrote retention_daily.csv:", nrow(ret), "rows (release level, record) and retention_spue_day.csv:",
    nrow(ret_day), "rows (per SPUE day, the input to 06),",
    paste(unique(ret_day$era), collapse = "/"), min(ret_day$year), "-", max(ret_day$year), "\n")
