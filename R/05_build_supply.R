## 05_build_supply.R  (step 5 of 12)
##
## One supply value per year x FVCOM era x source: how much Calanus reached
## Grand Manan Basin from each upstream source in the spring before the
## foraging season.
##
## The logic:
##   For each release day tau at GMB in the source's release window, with the
##   source's drift duration DD:
##     the particles left the source on day tau - DD (the "source date");
##     conn(tau)    = fraction of GMB particles that came from the source
##     biomass(tau) = DFO Calanus biomass at the source on the source date
##     chl(tau)     = chlorophyll at the source in the 8-day window holding the
##                    source date (WSS and Browns only)
##   The year's values are the means over its release days:
##     conn_yr  = mean conn          bio_yr = mean biomass     chl_yr = mean chl
##     accum_yr = mean(biomass x conn) -- the biomass actually delivered
##
## CPR accumulation, WSS only: the same recipe with the Continuous Plankton
## Recorder (CPR) in place of DFO biomass. On each WSS release day, the CPR
## value on the source date (from the CPR daily table: that biological year's
## level x the seasonal cycle, at night) times that day's connectivity,
## averaged over the release days:
##     cpr_accum_cfin_yr   = mean(CPR C. fin   x conn)   ind / 100 m3 delivered
##     cpr_accum_energy_yr = mean(CPR energy   x conn)   J / 100 m3 delivered
## Linear scale, like accum_yr. The seasonal cycle rises through Mar-May, so
## later releases weigh more, as with DFO. Years with no CPR tows (biological
## years 2018-2020) are NA.
##
## Release windows and drift durations:
##   WSS     Apr-May releases, DD 20 d             source dates ~Mar 12 - May 11
##   Browns  May releases only, DD 50 d (GoM3)     source dates ~Mar 12 - Apr 11
##                              DD 40 d (GoM4)     source dates ~Mar 22 - Apr 21
##           May only, so the source dates line up with WSS rather than reaching
##           back to mid-February, when there is little upstream Calanus.
##   JB      Jun-Jul releases, DD 30 d             source dates ~May 2 - Jul 1
## Release months are matched by calendar month, which avoids the leap-year
## shift in day of year.
##
## Biomass starts in 1999 and chlorophyll in 1998, so bio_yr / chl_yr / accum_yr
## are empty before then; conn_yr covers every particle-tracking year.
##
## Reads   data/narw/prepared/{connectivity_daily, biomass_daily, satellite_8day}.csv
##         inputs/data_products/cpr_wss_daily.csv   (CPR daily values, gom-plankton-data-products/cpr)
## Writes  data/narw/prepared/supply_year.csv   one row per year x era x source

library(dplyr)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

prep_dir <- "data/narw/prepared"

conn <- read.csv(file.path(prep_dir, "connectivity_daily.csv"), stringsAsFactors = FALSE)
bio  <- read.csv(file.path(prep_dir, "biomass_daily.csv"),      stringsAsFactors = FALSE)
sat  <- read.csv(file.path(prep_dir, "satellite_8day.csv"),     stringsAsFactors = FALSE)
cpr_day <- read.csv("inputs/data_products/cpr_wss_daily.csv", stringsAsFactors = FALSE)


## ===========================================================================
## 1. Which release days count for each source
## ===========================================================================

source_spec <- data.frame(
  source      = c("JB",       "WSS",  "Browns"),
  bio_polygon = c("JB",       "WSS",  "Browns"),
  bio_depth   = c("below_80", "0_80", "0_80"),
  has_chl     = c(FALSE,      TRUE,   TRUE),
  stringsAsFactors = FALSE
)

release_months <- data.frame(
  source        = c("JB", "JB", "WSS", "WSS", "Browns"),
  release_month = c(6L,   7L,   4L,    5L,    5L)
)

## Keep only the chosen drift duration (dd == dd_locked, set per source and
## era in 02_load_connectivity.R) and the source's release months.
rel <- conn %>%
  filter(dd == dd_locked) %>%
  semi_join(release_months, by = c("source", "release_month")) %>%
  left_join(source_spec, by = "source")

cat("release days used, per source x era (per year, typical):\n")
print(as.data.frame(rel %>% count(source, era, year) %>%
  group_by(source, era) %>% summarise(years = n(), days_per_year = median(n), .groups = "drop")))


## ===========================================================================
## 2. The source date for each release day
## ===========================================================================
## release date minus the drift duration. Done on calendar dates, so a source
## date that falls in the previous calendar year would be handled correctly
## (none do with these windows).

rel <- rel %>%
  mutate(release_date = as.Date(sprintf("%d-01-01", year)) + (release_doy - 1L),
         source_date  = release_date - dd,
         source_year  = as.integer(format(source_date, "%Y")),
         source_doy   = as.integer(format(source_date, "%j")),
         chl_window   = 8L * ((source_doy - 1L) %/% 8L) + 1L)   # start day of the 8-day window holding the source date


## ===========================================================================
## 3. Look up biomass and chlorophyll at the source on the source date
## ===========================================================================

rel <- rel %>%
  left_join(bio %>% select(bio_polygon = polygon, bio_depth = depth,
                           source_year = year, source_doy = doy, biomass),
            by = c("bio_polygon", "bio_depth", "source_year", "source_doy")) %>%
  left_join(sat %>% filter(variable == "chlor_a") %>%
              select(bio_polygon = polygon, source_year = year, chl_window = doy_start, chl = value),
            by = c("bio_polygon", "source_year", "chl_window")) %>%
  mutate(chl = ifelse(has_chl, chl, NA_real_))

## CPR on the source date, WSS only (the CPR is a WSS series). The biological
## year runs Aug - Jul, so a source date before August belongs to its calendar
## year; all WSS source dates (Mar - May) do.
rel <- rel %>%
  mutate(source_month = as.integer(format(source_date, "%m")),
         cpr_bio_year = ifelse(source_month >= 8, source_year + 1L, source_year)) %>%
  left_join(cpr_day %>% select(cpr_bio_year = bio_year, source_doy = doy, cpr_cfin = cfin_day, cpr_energy = energy_day),
            by = c("cpr_bio_year", "source_doy")) %>%
  mutate(cpr_cfin   = ifelse(source == "WSS", cpr_cfin,   NA_real_),
         cpr_energy = ifelse(source == "WSS", cpr_energy, NA_real_))


## ===========================================================================
## 4. Collapse to one value per year x era x source
## ===========================================================================
## A mean over values that are all missing is set to NA rather than NaN.

supply <- rel %>%
  mutate(delivered        = biomass    * conn_frac,
         delivered_cfin   = cpr_cfin   * conn_frac,
         delivered_energy = cpr_energy * conn_frac) %>%
  group_by(year, era, source, layer) %>%
  summarise(dd_used        = first(dd),
            conn_yr        = mean(conn_frac, na.rm = TRUE),
            bio_yr         = if (all(is.na(biomass)))   NA_real_ else mean(biomass,   na.rm = TRUE),
            chl_yr         = if (all(is.na(chl)))       NA_real_ else mean(chl,       na.rm = TRUE),
            accum_yr       = if (all(is.na(delivered))) NA_real_ else mean(delivered, na.rm = TRUE),
            cpr_accum_cfin_yr   = if (all(is.na(delivered_cfin)))   NA_real_ else mean(delivered_cfin,   na.rm = TRUE),
            cpr_accum_energy_yr = if (all(is.na(delivered_energy))) NA_real_ else mean(delivered_energy, na.rm = TRUE),
            n_release_days = n(),
            n_bio_obs      = sum(!is.na(biomass)),
            n_chl_obs      = sum(!is.na(chl)),
            n_cpr_obs      = sum(!is.na(cpr_cfin)),
            .groups = "drop") %>%
  arrange(source, era, year)

cat("\nCPR accumulation (WSS): years with a value, by era:\n")
print(as.data.frame(supply %>% filter(source == "WSS", !is.na(cpr_accum_cfin_yr)) %>%
  group_by(era) %>% summarise(years = paste0(min(year), "-", max(year)), n = n(), .groups = "drop")))
cat("Spearman, GoM3 WSS years: CPR C. fin accumulation vs DFO accumulation",
    with(supply %>% filter(source == "WSS", era == "GoM3"),
         round(cor(cpr_accum_cfin_yr, accum_yr, method = "spearman", use = "complete.obs"), 2)),
    "| vs connectivity",
    with(supply %>% filter(source == "WSS", era == "GoM3"),
         round(cor(cpr_accum_cfin_yr, conn_yr, method = "spearman", use = "complete.obs"), 2)), "\n")

cat("\nsupply table:", nrow(supply), "rows\n")
print(as.data.frame(supply %>% group_by(source, era) %>%
  summarise(years = paste0(min(year), "-", max(year)), n = n(),
            with_biomass = sum(!is.na(bio_yr)), .groups = "drop")))


## ===========================================================================
## 5. Write
## ===========================================================================

write.csv(supply, file.path(prep_dir, "supply_year.csv"), row.names = FALSE)
cat("\nwrote supply_year.csv\n")
