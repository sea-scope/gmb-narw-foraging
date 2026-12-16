## 04_load_environment.R  (step 4 of 12)
##
## Calanus biomass, SST and chlorophyll for Grand Manan Basin and the upstream
## sources, taken from the gom-plankton-data-products repo.
##
## Sources
##   inputs/data_products/DFO_biomass_summary.csv   DFO / Plourde C. finmarchicus
##       model, monthly means per polygon, 1999-2024. mean_cfin_0_80 =
##       0-80 m layer; mean_cfin_below_80 = below 80 m.
##   inputs/data_products/satellite_summary.csv satellite products,
##       8-day composites per polygon. SST 1982+, chlorophyll 1998+.
##
## What is kept:
##   biomass  GMB150 below 80 m   local, diapause habitat
##            JB     below 80 m   deep source (diapausing Calanus)
##            WSS    0-80 m       surface source (spring growth)
##            Browns 0-80 m       surface source
##   SST      GMB150 only. Not at the sources: the DFO biomass model is itself
##            driven by temperature, so source SST would duplicate source biomass.
##   chl      WSS and Browns only (surface production at the surface sources).
##
## Biomass is monthly. Each monthly value is placed at the 15th of the month and
## linearly interpolated to daily values between those anchors (no
## extrapolation beyond the first and last month), so it can be looked up on
## any day. Satellite stays at its native 8-day windows.
##
## Writes
##   data/narw/prepared/biomass_daily.csv     one row per polygon x depth x day
##   data/narw/prepared/satellite_8day.csv    one row per polygon x variable x 8-day window

library(dplyr)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

in_bio  <- "inputs/data_products/DFO_biomass_summary.csv"
in_sat  <- "inputs/data_products/satellite_summary.csv"
out_dir <- "data/narw/prepared"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)


## ===========================================================================
## 1. Biomass: monthly -> daily
## ===========================================================================

bio_raw <- read.csv(in_bio, stringsAsFactors = FALSE)

bio_keep <- data.frame(
  polygon = c("GMB150",   "JB",       "WSS",  "Browns"),
  depth   = c("below_80", "below_80", "0_80", "0_80"),
  stringsAsFactors = FALSE
)

bio_pieces <- list()
for (i in seq_len(nrow(bio_keep))) {
  poly  <- bio_keep$polygon[i]
  depth <- bio_keep$depth[i]

  ## the monthly series for this polygon and depth layer
  monthly <- bio_raw %>%
    filter(polygon == poly) %>%
    transmute(year = fYear, month, value = .data[[paste0("mean_cfin_", depth)]]) %>%
    arrange(year, month)

  ## mid-month anchors, then a daily grid between the first and last anchor
  anchor <- as.Date(sprintf("%d-%02d-15", monthly$year, monthly$month))
  days   <- seq(min(anchor), max(anchor), by = "day")
  daily  <- approx(x = as.numeric(anchor), y = monthly$value, xout = as.numeric(days), rule = 1)$y

  bio_pieces[[i]] <- data.frame(polygon = poly, depth = depth, date = days,
                                year = as.integer(format(days, "%Y")),
                                doy  = as.integer(format(days, "%j")),
                                biomass = daily, stringsAsFactors = FALSE)
}

bio_daily <- bind_rows(bio_pieces) %>% filter(!is.na(biomass))

cat("biomass, daily:\n")
print(as.data.frame(bio_daily %>% group_by(polygon, depth) %>%
  summarise(first = min(date), last = max(date), days = n(), .groups = "drop")))


## ===========================================================================
## 2. Satellite: SST at GMB, chlorophyll at WSS and Browns
## ===========================================================================
## doy_mid = the middle day of each 8-day window, used to decide which windows
## fall inside a 2-week SPUE bin (06_build_annual.R).

sat_raw <- read.csv(in_sat, stringsAsFactors = FALSE)

sat_8day <- sat_raw %>%
  filter(geography_set == "cinar",
         (variable == "sst"     & polygon_id == "GMB150") |
         (variable == "chlor_a" & polygon_id %in% c("WSS", "Browns"))) %>%
  transmute(polygon = polygon_id, variable, year, window_num,
            doy_start = window_doy_start, doy_mid = window_doy_start + 3L,
            value = value_mean, value_sd, n_pixel_obs) %>%
  filter(!is.na(value)) %>%
  arrange(variable, polygon, year, doy_start)

cat("\nsatellite, 8-day:\n")
print(as.data.frame(sat_8day %>% group_by(variable, polygon) %>%
  summarise(years = paste0(min(year), "-", max(year)), windows = n(), .groups = "drop")))


## ===========================================================================
## 3. Write
## ===========================================================================

write.csv(bio_daily, file.path(out_dir, "biomass_daily.csv"),  row.names = FALSE)
write.csv(sat_8day,  file.path(out_dir, "satellite_8day.csv"), row.names = FALSE)
cat("\nwrote biomass_daily.csv and satellite_8day.csv to", out_dir, "\n")
