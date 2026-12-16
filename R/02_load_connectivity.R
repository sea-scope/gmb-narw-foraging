## 02_load_connectivity.R  (step 2 of 12)
##
## Upstream supply to Grand Manan Basin from the CINAR FVCOM particle tracking:
## for each release day, the fraction of particles found at GMB that came from
## each upstream source.
##
## Source: inputs/particle_tracking/combined_PT_data.csv (CINAR particle-tracking summaries,
## FISCM on FVCOM GoM3 1987-2016 and GoM4 2016-2022).
##
## How the experiments work (from the CINAR particle-tracking methods and
## PT_seasonal.R):
##   - "*_Back" experiments seed particles inside GMB on the RELEASE day and
##     track them backward in time.
##   - A region column (WSS, JB, Browns, ...) is the number of those particles
##     that were in that region DD days before release (DD = drift duration,
##     10-60 days in 10-day steps).
##   - The date columns are the release day at GMB, not an arrival day.
##   - Region values are particle COUNTS out of `Particles` (2509 per release),
##     although the CINAR methods doc calls them percentages. So
##     conn_frac = count / Particles.
##
## Which experiment and region feeds each source :
##   JB      deep supply     GMB_D_Back  (GoM3) / GMB_gom4_D_Back  (GoM4), region JB
##   WSS     surface supply  GMB_15_Back (GoM3) / GMB_gom4_15_Back (GoM4), region WSS
##   Browns  surface supply  GMB_15_Back (GoM3) / GMB_gom4_15_Back (GoM4), region Browns
## EGOM is not a source: it lies downstream of GMB.
## Release windows in these runs: surface Apr 1 - May 31; deep Jun 1 - Jul 31.
##
## All drift durations are kept here. The one used per source (JB 30 d,
## WSS 20 d, Browns 50 d GoM3 / 40 d GoM4) is carried in `dd_locked` and
## applied in 05_build_supply.R.
##
## The era comes from the experiment name: GoM3 and GoM4 are separate FVCOM
## runs, and both cover 2016. The two disagree for 2016 (checked in
## 06_build_annual.R), so they are kept apart throughout.
##
## Writes
##   data/narw/prepared/connectivity_daily.csv   one row per source x era x year x release day x DD

library(dplyr)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

in_pt   <- "inputs/particle_tracking/combined_PT_data.csv"
out_dir <- "data/narw/prepared"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)


## ===========================================================================
## 1. Read the particle-tracking summary
## ===========================================================================
## ~160k rows, ~20 MB: takes a few seconds.

pt <- read.csv(in_pt, stringsAsFactors = FALSE)
cat("combined_PT_data.csv:", nrow(pt), "rows,", n_distinct(pt$EXPERIMENT), "experiments\n")


## ===========================================================================
## 2. The source-to-experiment map
## ===========================================================================

conn_map <- data.frame(
  source     = c("JB",         "JB",              "WSS",         "WSS",              "Browns",      "Browns"),
  layer      = c("diapause",   "diapause",        "surface",     "surface",          "surface",     "surface"),
  era        = c("GoM3",       "GoM4",            "GoM3",        "GoM4",             "GoM3",        "GoM4"),
  experiment = c("GMB_D_Back", "GMB_gom4_D_Back", "GMB_15_Back", "GMB_gom4_15_Back", "GMB_15_Back", "GMB_gom4_15_Back"),
  region     = c("JB",         "JB",              "WSS",         "WSS",              "Browns",      "Browns"),
  dd_locked  = c(30L,          30L,               20L,           20L,                50L,           40L),
  stringsAsFactors = FALSE
)

missing_exp <- setdiff(conn_map$experiment, unique(pt$EXPERIMENT))
if (length(missing_exp) > 0) stop("experiments missing from ", in_pt, ": ", paste(missing_exp, collapse = ", "))


## ===========================================================================
## 3. Pull each source x era from its experiment and region column
## ===========================================================================
## One pass per row of conn_map (6 rows). Each pass takes the experiment's rows
## and reads the count from that source's region column.

pieces <- list()
for (i in seq_len(nrow(conn_map))) {
  m   <- conn_map[i, ]
  sub <- pt[pt$EXPERIMENT == m$experiment, ]
  release_date <- as.Date(sprintf("%d-%02d-%02d", sub$Year, sub$Month, sub$Day))

  pieces[[i]] <- data.frame(
    source        = m$source,
    layer         = m$layer,
    era           = m$era,
    experiment    = m$experiment,
    year          = sub$Year,
    release_month = sub$Month,
    release_doy   = as.integer(format(release_date, "%j")),
    dd            = as.integer(sub$DD),
    dd_locked     = m$dd_locked,
    region_count  = as.numeric(sub[[m$region]]),
    n_particles   = as.numeric(sub$Particles),
    stringsAsFactors = FALSE
  )
}

conn <- bind_rows(pieces) %>%
  mutate(conn_frac = region_count / n_particles) %>%
  arrange(source, era, year, dd, release_doy)


## ===========================================================================
## 4. Checks
## ===========================================================================

dups <- conn %>% count(source, era, year, release_doy, dd) %>% filter(n > 1)
cat("duplicate source x era x year x release day x DD rows (should be 0):", nrow(dups), "\n")
cat("particles per release:", paste(sort(unique(conn$n_particles)), collapse = ", "), "\n")

cat("\ncoverage:\n")
print(as.data.frame(conn %>%
  group_by(source, layer, era, experiment, dd_locked) %>%
  summarise(years       = paste0(min(year), "-", max(year)),
            release_doy = paste0(min(release_doy), "-", max(release_doy)),
            DDs         = paste(sort(unique(dd)), collapse = ","),
            rows        = n(),
            .groups = "drop")))


## ===========================================================================
## 5. Write
## ===========================================================================

write.csv(conn, file.path(out_dir, "connectivity_daily.csv"), row.names = FALSE)
cat("\nwrote connectivity_daily.csv:", nrow(conn), "rows\n")
