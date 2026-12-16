## 06_build_annual.R  (step 6 of 12)
##
## Assemble the analysis tables: one row per year, with annual SPUE, the GMB
## local terms, retention, the upstream supply values and the CPR. Then check
## them before any model is fitted.
##
## Three tables, because the two FVCOM versions cannot be treated as one series
## (section 5a: for 2016, simulated by both, connectivity disagrees in level and
## in day-to-day pattern):
##   annual_gom3.csv    1987-2016, every particle-tracking value from GoM3
##                      (2016 included with its GoM3 values). The fitting table
##                      for the FVCOM-based indicators and for Layer B.
##   annual_gom4.csv    2016-2020, GoM4 connectivity and GoM4 retention. The
##                      projection target (07, 08 and 10 use 2017-2020).
##   annual_pooled.csv  1987-2020, era by date (GoM4 from 2016). One row per
##                      year: the all-years fitting table for the indicators that
##                      do not come from FVCOM (07), and the era check.
##
## The 18 indicators. FVCOM-based = contain particle tracking:
##   at GMB          SST_GMB, bio_GMB, ret_GMB (FVCOM)
##   connectivity    conn_yr_WSS, conn_yr_JB, conn_yr_Browns (FVCOM)
##   DFO biomass     bio_yr_WSS, bio_yr_JB, bio_yr_Browns
##   CPR (WSS)       cpr_cfin_WSS, cpr_energy_WSS
##   chlorophyll     chl_yr_WSS, chl_yr_Browns
##   accumulation    accum_yr_WSS, accum_yr_JB, accum_yr_Browns (FVCOM)
##   CPR accum.      cpr_accum_cfin_WSS, cpr_accum_energy_WSS (FVCOM)
##
## Annual local terms are averaged over the SAME days as annual SPUE -- each
## year's SPUE window from 01 (Aug 1 - Sep 30 in the main run) -- so predictor
## and response describe the same period:
##   SST_GMB    mean of the 8-day SST windows whose middle day falls in the window
##   bio_GMB    mean daily GMB biomass (below 80 m) over the window
##   ret_GMB    mean retention over the window's SPUE days (below)
## Bin-level terms are built too: for the within-season variance check in 5d,
## and as the input to the 2-week analysis in 10_perbin_models.R.
##
## RETENTION (definition and reasons in the 03 header). RET_METRIC (00_settings.R) picks the measure:
## occ150_28 in the main run -- for each SPUE day, the fraction of the release
## made 28 days earlier that is inside GMB_150 on the SPUE day. A bin or the
## annual window takes the MEAN OVER ITS SPUE DAYS (filtered on the SPUE day,
## not the release day): 14 days per bin, 61 for Aug 1 - Sep 30. Raw scale.
## frac150_28 is the sensitivity. occ200_mean28 is carried for the
## record only. Eras as for connectivity: GoM3 values to 2016, GoM4 from 2017
## in the bin table; joined by year and era in the annual tables.
## RET_SURVEYED_ONLY = TRUE (the Jul-Oct sensitivity only) keeps just the SPUE
## days inside 2-week bins that had survey effort that year. ret_coverage =
## the share of the window's days that went into the mean.
##
## CPR. cpr_cfin_WSS and cpr_energy_WSS are the annual index (from gom-plankton-data-products): the
## biological-year level (tows Aug of the year before - Jul of the SPUE year),
## log scale; the same values in all three tables (not an FVCOM product).
## cpr_n_tows and cpr_few_tows (1-3 tows; GoM3: 2008) travel with them. CPR
## accumulation comes from 05 (WSS connectivity x the CPR on each source date).
##
## Reads   the run's folder (01):  {spue_bins, spue_annual, spue_bins_effort}.csv
##         data/narw/prepared/ (02-05, shared by every run):
##           {retention_spue_day, biomass_daily, satellite_8day,
##            supply_year, connectivity_daily}.csv
##         inputs/data_products/cpr_wss_annual_index.csv (CPR index, gom-plankton-data-products/cpr)
## Writes  the run's folder: {annual_gom3, annual_gom4, annual_pooled, bin_terms}.csv
##         06_{coverage, trend_persistence, variance_split, collinearity_spearman,
##           fvcom_2016_overlap, fvcom_2016_retention}.csv
##           to the run's summaries folder
##         06_{annual_series, collinearity, fvcom_2016_daily}.png to the run's plots folder
## (Run folders: data/narw/prepared/, summaries/narw/, plots/narw/ for the main
## run; a <RUN_TAG>/ subfolder of each for a sensitivity run -- 00_settings.R.)

library(dplyr)
library(tidyr)
library(ggplot2)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RET_METRIC, RET_SURVEYED_ONLY, RUN_TAG and the output folders

theme_r <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))

spue_bins   <- read.csv(file.path(run_prep,  "spue_bins.csv"),          stringsAsFactors = FALSE)
spue_annual <- read.csv(file.path(run_prep,  "spue_annual.csv"),        stringsAsFactors = FALSE)
spue_effort <- read.csv(file.path(run_prep,  "spue_bins_effort.csv"),   stringsAsFactors = FALSE)
ret_day     <- read.csv(file.path(base_prep, "retention_spue_day.csv"), stringsAsFactors = FALSE)
bio         <- read.csv(file.path(base_prep, "biomass_daily.csv"),      stringsAsFactors = FALSE)
sat         <- read.csv(file.path(base_prep, "satellite_8day.csv"),     stringsAsFactors = FALSE)
supply      <- read.csv(file.path(base_prep, "supply_year.csv"),        stringsAsFactors = FALSE)
conn        <- read.csv(file.path(base_prep, "connectivity_daily.csv"), stringsAsFactors = FALSE)
if (unique(spue_annual$spue_source) != SPUE_FILE) {
  stop("spue_annual.csv in ", run_prep, " was built from ", unique(spue_annual$spue_source),
       ", but 00_settings.R says ", SPUE_FILE, " -- rerun 01 first.")
}
cpr_file <- "inputs/data_products/cpr_wss_annual_index.csv"
if (!"cpr_accum_cfin_yr" %in% names(supply)) stop("supply_year.csv has no CPR accumulation -- rerun 05.")

ret_measures   <- c("occ150_28", "frac150_28", "occ200_mean28")   # carried in the tables
ret_candidates <- c("occ150_28", "frac150_28")                    # main + the sensitivity
if (!RET_METRIC %in% ret_candidates) stop("RET_METRIC must be one of: ", paste(ret_candidates, collapse = ", "))
cat("retention:", RET_METRIC, "| mean over SPUE days", if (RET_SURVEYED_ONLY) "in surveyed 2-week bins only" else "", "\n")


## ===========================================================================
## 1. Bin-level local terms (for the within-season check in 5d, and 10)
## ===========================================================================
## merge(..., by = "year") pairs every surveyed bin with every SST window /
## biomass day / SPUE day of the same year; the filter then keeps the ones that
## fall inside the bin.

bins <- spue_bins %>% select(year, bin, doy_start, doy_end)

sst_bins <- merge(bins, sat %>% filter(variable == "sst", polygon == "GMB150") %>%
                    select(year, doy_mid, value), by = "year") %>%
  filter(doy_mid >= doy_start, doy_mid <= doy_end) %>%
  group_by(year, bin) %>%
  summarise(SST_GMB = mean(value), .groups = "drop")

bio_bins <- merge(bins, bio %>% filter(polygon == "GMB150", depth == "below_80") %>%
                    select(year, doy, biomass), by = "year") %>%
  filter(doy >= doy_start, doy <= doy_end) %>%
  group_by(year, bin) %>%
  summarise(bio_GMB = mean(biomass), .groups = "drop")

## Retention per bin, per FVCOM era: the mean over the bin's SPUE days (one
## release per SPUE day, made 28 days before it). bin_terms has one row per bin
## with no era column, so each year takes the era the per-bin analysis (10)
## uses for it: GoM3 up to 2016 (2016 with its GoM3 values), GoM4 from 2017
## (the projection target); ret_era records which.
ret_in_bins <- merge(bins, ret_day %>% select(era, year, spue_doy, all_of(ret_measures)), by = "year") %>%
  filter(spue_doy >= doy_start, spue_doy <= doy_end)

ret_bins <- ret_in_bins %>%
  group_by(era, year, bin) %>%
  summarise(across(all_of(ret_measures), mean), ret_n_days = n(), .groups = "drop")

bin_terms <- bins %>%
  left_join(sst_bins, by = c("year", "bin")) %>%
  left_join(bio_bins, by = c("year", "bin")) %>%
  left_join(ret_bins %>% filter((era == "GoM3" & year <= 2016) | (era == "GoM4" & year >= 2017)) %>%
              rename(ret_era = era), by = c("year", "bin")) %>%
  mutate(ret_GMB = .data[[RET_METRIC]], ret_metric = RET_METRIC)

cat("bin-level terms:", nrow(bin_terms), "surveyed bins. Per bin: years surveyed, and the fewest / most SPUE days\n",
    "that went into a bin's retention mean (expect 14 / 14):\n")
print(as.data.frame(bin_terms %>% group_by(bin) %>%
  summarise(years_surveyed = n(), ret_days_min = min(ret_n_days), ret_days_max = max(ret_n_days), .groups = "drop")))


## ===========================================================================
## 2. Annual local terms, over each year's SPUE window
## ===========================================================================

win <- spue_annual %>% select(year, doy_start, doy_end)

sst_annual <- merge(win, sat %>% filter(variable == "sst", polygon == "GMB150") %>%
                      select(year, doy_mid, value), by = "year") %>%
  filter(doy_mid >= doy_start, doy_mid <= doy_end) %>%
  group_by(year) %>%
  summarise(SST_GMB = mean(value), .groups = "drop")

bio_annual <- merge(win, bio %>% filter(polygon == "GMB150", depth == "below_80") %>%
                      select(year, doy, biomass), by = "year") %>%
  filter(doy >= doy_start, doy <= doy_end) %>%
  group_by(year) %>%
  summarise(bio_GMB = mean(biomass), .groups = "drop")

local_annual <- spue_annual %>%
  left_join(sst_annual, by = "year") %>%
  left_join(bio_annual, by = "year")

## Retention: mean over the SPUE days in the window, per FVCOM era (GoM3
## 1987-2016, GoM4 2016-2022). The tables below join it by year AND era.
ret_in_window <- merge(win, ret_day %>% select(era, year, spue_doy, all_of(ret_measures)), by = "year") %>%
  filter(spue_doy >= doy_start, spue_doy <= doy_end)

## Jul-Oct sensitivity only: keep the SPUE days that fall in a 2-week bin with
## survey effort that year, so retention describes the days the SPUE counted.
if (RET_SURVEYED_ONLY) {
  surveyed_days <- merge(spue_effort %>% filter(surveyed) %>% select(year, b_start = doy_start, b_end = doy_end),
                         ret_day %>% distinct(year, spue_doy), by = "year") %>%
    filter(spue_doy >= b_start, spue_doy <= b_end) %>%
    distinct(year, spue_doy)
  n_before <- nrow(ret_in_window)
  ret_in_window <- ret_in_window %>% semi_join(surveyed_days, by = c("year", "spue_doy"))
  cat("surveyed-bin mask: kept", nrow(ret_in_window), "of", n_before, "era x SPUE-day rows\n")
}

ret_annual <- ret_in_window %>%
  group_by(era, year) %>%
  summarise(across(all_of(ret_measures), mean), ret_n_days = n(), .groups = "drop") %>%
  left_join(win %>% transmute(year, window_days = doy_end - doy_start + 1L), by = "year") %>%
  mutate(ret_coverage = ret_n_days / window_days) %>%
  select(-window_days)

cat("\nretention SPUE days per year in the window:", paste(sort(unique(ret_annual$ret_n_days)), collapse = ", "),
    "| coverage of the window:", paste(round(range(ret_annual$ret_coverage), 2), collapse = " - "), "\n")
cat("annual", RET_METRIC, "by FVCOM era:\n")
print(as.data.frame(ret_annual %>%
  group_by(era) %>%
  summarise(years = paste0(min(year), "-", max(year)),
            mean = mean(.data[[RET_METRIC]]), sd = sd(.data[[RET_METRIC]]),
            min  = min(.data[[RET_METRIC]]),  max = max(.data[[RET_METRIC]]), .groups = "drop")), digits = 3)


## ===========================================================================
## 3. Supply, wide: one column per variable x source; CPR
## ===========================================================================
## chl_yr_JB is dropped: chlorophyll is defined for the surface sources only.
## CPR accumulation exists for WSS only.

supply_wide <- supply %>%
  select(year, era, source, conn_yr, bio_yr, chl_yr, accum_yr) %>%
  pivot_wider(names_from = source, values_from = c(conn_yr, bio_yr, chl_yr, accum_yr)) %>%
  select(-chl_yr_JB) %>%
  left_join(supply %>% filter(source == "WSS") %>%
              select(year, era, cpr_accum_cfin_WSS = cpr_accum_cfin_yr, cpr_accum_energy_WSS = cpr_accum_energy_yr),
            by = c("year", "era"))

cpr_index <- read.csv(cpr_file, stringsAsFactors = FALSE) %>%
  transmute(year           = bio_year,
            cpr_cfin_WSS   = cfin_gam_night_log,
            cpr_energy_WSS = energy_gam_night_log10,
            cpr_n_tows     = n_tows,
            cpr_few_tows   = few_tows)


## ===========================================================================
## 4. The three tables
## ===========================================================================
## ret_GMB = the retention measure chosen in RET_METRIC; ret_metric records
## which one, so every downstream output can say what it used.

annual_gom3 <- local_annual %>%
  filter(year <= 2016) %>%
  mutate(era = "GoM3") %>%
  left_join(supply_wide, by = c("year", "era")) %>%
  left_join(ret_annual,  by = c("year", "era")) %>%
  left_join(cpr_index,   by = "year") %>%
  mutate(ret_GMB = .data[[RET_METRIC]], ret_metric = RET_METRIC)

annual_gom4 <- local_annual %>%
  filter(year >= 2016) %>%
  mutate(era = "GoM4") %>%
  left_join(supply_wide, by = c("year", "era")) %>%
  left_join(ret_annual,  by = c("year", "era")) %>%
  left_join(cpr_index,   by = "year") %>%
  mutate(ret_GMB = .data[[RET_METRIC]], ret_metric = RET_METRIC)

annual_pooled <- local_annual %>%
  mutate(era = ifelse(year >= 2016, "GoM4", "GoM3")) %>%
  left_join(supply_wide, by = c("year", "era")) %>%
  left_join(ret_annual,  by = c("year", "era")) %>%
  left_join(cpr_index,   by = "year") %>%
  mutate(ret_GMB = .data[[RET_METRIC]], ret_metric = RET_METRIC)

## The 18 indicators, in the order used throughout 07-09, and the FVCOM-based
## ones (fitted on GoM3 years only in 07).
indicators <- c("SST_GMB", "bio_GMB", "ret_GMB",
                "conn_yr_WSS",  "conn_yr_JB",  "conn_yr_Browns",
                "bio_yr_WSS",   "bio_yr_JB",   "bio_yr_Browns",
                "cpr_cfin_WSS", "cpr_energy_WSS",
                "chl_yr_WSS",   "chl_yr_Browns",
                "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
                "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")
fvcom_inds <- c("ret_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
                "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
                "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")
cpr_cols   <- c("cpr_cfin_WSS", "cpr_energy_WSS", "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")

cat("\ntables: gom3", nrow(annual_gom3), "years | gom4", nrow(annual_gom4),
    "| pooled", nrow(annual_pooled), "| retention measure:", RET_METRIC, "\n")
cat("CPR: GoM3 years with an index value:", sum(!is.na(annual_gom3$cpr_cfin_WSS)), "of", nrow(annual_gom3),
    "| 2017-2020 with a value:", paste(annual_gom4$year[annual_gom4$year >= 2017 & !is.na(annual_gom4$cpr_cfin_WSS)], collapse = ", "),
    "| flagged (1-3 tows):", paste(annual_pooled$year[annual_pooled$cpr_few_tows %in% TRUE], collapse = ", "), "\n")


## ===========================================================================
## 5. Checks
## ===========================================================================

## 5a. The 2016 overlap -- the same year simulated by both FVCOM versions.
## Any difference is the model version, not the circulation. Day by day through
## each source's release window at matched drift duration; Browns at both of its
## drift durations so the version effect can be read apart from the DD choice.
## ratio = GoM4 mean / GoM3 mean; r_daily = do the versions rise and fall together.
c16 <- conn %>%
  filter(year == 2016,
         (source == "WSS"    & release_month %in% 4:5 & dd == 20) |
         (source == "JB"     & release_month %in% 6:7 & dd == 30) |
         (source == "Browns" & release_month == 5     & dd %in% c(40, 50))) %>%
  mutate(panel = paste0(source, ", DD ", dd),
         date  = as.Date("2016-01-01") + (release_doy - 1L))

c16_summary <- c16 %>%
  select(panel, release_doy, era, conn_frac) %>%
  pivot_wider(names_from = era, values_from = conn_frac) %>%
  group_by(panel) %>%
  summarise(n_days    = sum(!is.na(GoM3) & !is.na(GoM4)),
            mean_GoM3 = mean(GoM3, na.rm = TRUE),
            mean_GoM4 = mean(GoM4, na.rm = TRUE),
            ratio     = mean_GoM4 / mean_GoM3,
            r_daily   = cor(GoM3, GoM4, use = "complete.obs"),
            .groups   = "drop")
cat("\n2016, GoM3 vs GoM4 connectivity at matched drift duration:\n")
print(as.data.frame(c16_summary), digits = 3)

p_c16 <- ggplot(c16, aes(date, conn_frac, colour = era)) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~ panel, scales = "free_x") +
  scale_colour_manual(values = c(GoM3 = "grey35", GoM4 = "#D55E00")) +
  labs(title = "2016: the same year simulated by both FVCOM versions",
       subtitle = "Backward connectivity to GMB by release day; differences are model version, not circulation",
       x = "release date at GMB", y = "fraction of particles from source", colour = "FVCOM era") +
  theme_r
ggsave(file.path(out_plots, "06_fvcom_2016_daily.png"), p_c16, width = 10, height = 6, dpi = 150)

## 5a (retention). The same comparison for retention per SPUE day, 2016, both
## measures, over all SPUE days in the file (Jul 29 - Oct 28) and over the SPUE
## window. (Expected: occ150_28 ratio about 1.05, day-to-day r about -0.03 --
## GoM4 continues the GoM3 scale but not its pattern.)
r16_wide <- ret_day %>%
  filter(year == 2016) %>%
  select(era, spue_doy, occ150_28, frac150_28) %>%
  pivot_wider(names_from = era, values_from = c(occ150_28, frac150_28))

win16 <- spue_annual %>% filter(year == 2016)
r16_windows <- list("all SPUE days, Jul 29 - Oct 28" = c(1L, 366L),
                    "SPUE window"                    = c(win16$doy_start, win16$doy_end))

r16_rows <- list()
for (w in names(r16_windows)) {
  for (m in c("occ150_28", "frac150_28")) {
    x  <- r16_wide %>% filter(spue_doy >= r16_windows[[w]][1], spue_doy <= r16_windows[[w]][2])
    g3 <- x[[paste0(m, "_GoM3")]]
    g4 <- x[[paste0(m, "_GoM4")]]
    r16_rows[[paste(w, m)]] <- data.frame(
      window = w, measure = m, n_days = sum(!is.na(g3) & !is.na(g4)),
      mean_GoM3 = mean(g3, na.rm = TRUE), mean_GoM4 = mean(g4, na.rm = TRUE),
      ratio     = mean(g4, na.rm = TRUE) / mean(g3, na.rm = TRUE),
      r_daily   = cor(g3, g4, use = "complete.obs"),
      row.names = NULL)
  }
}
ret16_summary <- bind_rows(r16_rows)
cat("\n2016, GoM3 vs GoM4 retention per SPUE day:\n")
print(ret16_summary, digits = 3)

## 5b. Coverage of each indicator's main-fit rows (07): GoM3 years for the
## FVCOM-based indicators, every year with a value for the others.
## flagged_years = CPR years resting on 1-3 tows.
cov_rows <- list()
for (v in indicators) {
  tab <- if (v %in% fvcom_inds) annual_gom3 else annual_pooled
  x   <- tab[!is.na(tab[[v]]), ]
  cov_rows[[v]] <- data.frame(
    indicator     = v,
    main_fit      = if (v %in% fvcom_inds) "GoM3 years" else "all years",
    n_years       = nrow(x), first_year = min(x$year), last_year = max(x$year),
    n_zero_spue   = sum(x$spue == 0),
    flagged_years = if (v %in% cpr_cols) paste(x$year[x$cpr_few_tows %in% TRUE], collapse = " ") else "",
    row.names = NULL)
}
coverage <- bind_rows(cov_rows)
cat("\ncoverage of each indicator's main-fit rows:\n"); print(coverage)

## 5c. Trend and persistence, on each indicator's main-fit rows, plus SPUE on
## both year sets. Two series that both trend will correlate whether or not one
## drives the other.
##   rho_year = Spearman correlation with year; ac1 = lag-1 autocorrelation
##   (near 1 = smooth, trend-like; near 0 = independent year to year).
trend_rows <- list()
for (v in c("spue (GoM3 years)", "spue (all years)", indicators)) {
  tab <- if (v == "spue (GoM3 years)" || v %in% fvcom_inds) annual_gom3 else annual_pooled
  col <- if (grepl("^spue", v)) "spue" else v
  x   <- tab[!is.na(tab[[col]]), ] %>% arrange(year)
  x$value <- x[[col]]
  x <- x %>% mutate(prev = lag(value), gap = year - lag(year))
  trend_rows[[v]] <- data.frame(
    indicator = v, years = paste0(min(x$year), "-", max(x$year)), n_years = nrow(x),
    rho_year  = cor(x$year, x$value, method = "spearman"),
    ac1       = cor(x$value[x$gap %in% 1], x$prev[x$gap %in% 1]),
    row.names = NULL)
}
trend <- bind_rows(trend_rows) %>% arrange(desc(abs(rho_year)))
cat("\ntrend and persistence (main-fit rows):\n"); print(trend, digits = 2)

## 5d. How much of each bin-level term's variation is between years (kept by
## the annual means) rather than within the season (lost). Retention is kept
## to its GoM3 bins (to 2016): GoM4 continues the scale but not the GoM3
## pattern (5a), so mixing the two would blur the split.
vsplit <- bin_terms %>%
  select(year, SST_GMB, bio_GMB, ret_GMB) %>%
  pivot_longer(-year, names_to = "term", values_to = "value") %>%
  filter(!is.na(value), !(term == "ret_GMB" & year > 2016)) %>%
  group_by(term, year) %>% mutate(year_mean = mean(value)) %>%
  group_by(term) %>% mutate(grand_mean = mean(value)) %>%
  summarise(n_bins = n(),
            ss_between = sum((year_mean - grand_mean)^2),
            ss_within  = sum((value - year_mean)^2), .groups = "drop") %>%
  mutate(between_share = ss_between / (ss_between + ss_within))
cat("\nbetween-year share of bin-level variation (retention = ", RET_METRIC, "):\n", sep = "")
print(as.data.frame(vsplit), digits = 3)

## 5e. Collinearity among the 18 indicators (GoM3 table; Spearman, pairwise
## complete -- pairs with DFO biomass or chl use 1999-2016, others 1987-2016).
cm <- cor(annual_gom3[, indicators], method = "spearman", use = "pairwise.complete.obs")
cm_long <- as.data.frame(as.table(cm)); names(cm_long) <- c("x", "y", "rho")
cat("\npairs with |rho| >= 0.8:\n")
print(cm_long %>% filter(as.integer(x) < as.integer(y), abs(rho) >= 0.8) %>% arrange(desc(abs(rho))), digits = 2)
cat("\nCPR terms against the other WSS terms (GoM3 table, Spearman):\n")
print(round(cm[cpr_cols, c("conn_yr_WSS", "bio_yr_WSS", "chl_yr_WSS", "accum_yr_WSS", cpr_cols)], 2))

p_cm <- ggplot(cm_long, aes(x, y, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) +
  labs(title = "Annual indicators, GoM3 years: Spearman correlation (pairwise complete)",
       subtitle = paste0("ret_GMB = ", RET_METRIC), x = NULL, y = NULL) +
  theme_r + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_plots, "06_collinearity.png"), p_cm, width = 11, height = 10, dpi = 150)

## 5f. The annual series, side by side. Grey band = the literature regime-shift
## window (2008-2012); dashed line = FVCOM era split; orange = GoM4 values.
series <- bind_rows(
  annual_gom3 %>% transmute(year, era, panel = "SPUE", value = spue),
  annual_gom4 %>% filter(year >= 2017) %>% transmute(year, era, panel = "SPUE", value = spue),
  annual_gom3 %>% select(year, era, all_of(indicators)) %>%
    pivot_longer(all_of(indicators), names_to = "panel", values_to = "value"),
  annual_gom4 %>% filter(year >= 2017) %>% select(year, era, all_of(indicators)) %>%
    pivot_longer(all_of(indicators), names_to = "panel", values_to = "value")
) %>% filter(!is.na(value))
series$panel <- factor(series$panel, levels = c("SPUE", indicators))

p_series <- ggplot(series, aes(year, value)) +
  annotate("rect", xmin = 2008, xmax = 2012, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) +
  geom_vline(xintercept = 2016.5, linetype = "dashed", colour = "grey40") +
  geom_line(colour = "grey55") +
  geom_point(aes(colour = era), size = 1.2) +
  scale_colour_manual(values = c(GoM3 = "black", GoM4 = "#D55E00")) +
  facet_wrap(~ panel, ncol = 3, scales = "free_y") +
  labs(title = "Annual series",
       subtitle = paste0("Grey band: regime-shift window 2008-2012 (literature). Dashed: FVCOM era split. ret_GMB = ", RET_METRIC, "."),
       x = NULL, y = NULL, colour = "FVCOM era") +
  theme_r
ggsave(file.path(out_plots, "06_annual_series.png"), p_series, width = 11, height = 16, dpi = 150)


## ===========================================================================
## 6. Write
## ===========================================================================

write.csv(annual_gom3,   file.path(run_prep, "annual_gom3.csv"),   row.names = FALSE)
write.csv(annual_gom4,   file.path(run_prep, "annual_gom4.csv"),   row.names = FALSE)
write.csv(annual_pooled, file.path(run_prep, "annual_pooled.csv"), row.names = FALSE)
write.csv(bin_terms,     file.path(run_prep, "bin_terms.csv"),     row.names = FALSE)

write.csv(coverage,      file.path(out_summ, "06_coverage.csv"),                  row.names = FALSE)
write.csv(trend,         file.path(out_summ, "06_trend_persistence.csv"),         row.names = FALSE)
write.csv(vsplit,        file.path(out_summ, "06_variance_split.csv"),            row.names = FALSE)
write.csv(round(cm, 3),  file.path(out_summ, "06_collinearity_spearman.csv"))
write.csv(c16_summary,   file.path(out_summ, "06_fvcom_2016_overlap.csv"),        row.names = FALSE)
write.csv(ret16_summary, file.path(out_summ, "06_fvcom_2016_retention.csv"),      row.names = FALSE)

cat("\nwrote annual_gom3 / annual_gom4 / annual_pooled / bin_terms to", run_prep,
    "and the 06_ checks to", out_summ, "and", out_plots, "\n")
