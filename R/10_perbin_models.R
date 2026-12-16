## 10_perbin_models.R  (step 10 of 12 -- the 2-week analysis)
##
## The same question at a finer time scale: SPUE in 2-week bins within each
## season, so the annual and within-season results can be compared.
##   - response: SPUE in 2-week bins 3-7 (~Jul 29 - Oct 6), GMB 150 m polygon;
##   - bin-level terms: SST, GMB biomass and retention for each fortnight (from
##     06; retention = occ150_28, the mean over the bin's 14 SPUE days of the
##     share of a release made 28 days earlier that is inside GMB_150 on the
##     SPUE day -- RET_METRIC, 00_settings.R);
##   - supply: the same year-level values as the annual analysis, CPR included
##     (one value per year, shared by the year's bins, like every other
##     upstream term: CPR tows are too sparse for a fortnightly value, about
##     30 a year with many empty months);
##   - models: Tweedie GAMs, REML, select = TRUE (smooths shrink to zero when
##     they carry nothing), k = 5 (4 for the full model), s(year_f, bs = "re")
##     in every supply-bearing model. 12 base models (section 2), plus a CPR
##     version of each model with a DFO WSS term: every model containing DFO
##     WSS biomass gets a CPR C. fin and a CPR energy version with the CPR in
##     its place, and every model containing DFO WSS accumulation gets the two
##     CPR accumulation versions. 12 base models + 10 CPR versions = 22.
##
## Why this scale: retention is the one hypothesis that works within the
## season ("does the basin hold Calanus around this fortnight?"). The annual
## analysis averages away the within-season half of retention's variation.
##
## Reading each smooth (three numbers):
##   EDF   complexity; ~0 = shrunk out by select = TRUE (no effect)
##   p     approximate test that the smooth is not flat
##   fold  exp(max - min) of the term's contribution on the log scale: how many
##         times SPUE changes across the observed range of the predictor,
##         holding the other terms fixed. dir = whether SPUE rises or falls
##         with the predictor.
## AIC and deviance explained are reported but are NOT headline numbers: with
## the year random effect in, they mostly reflect the random effect. The term
## table is the result.
##
## Design choices, fixed before fitting:
##   1  The main fit is GoM3-only (1999-2016 bins with complete data): GoM3
##      and GoM4 connectivity cannot be pooled as one series (06, section 5a).
##      One pooled fit of the WSS model with an era term is kept as an era
##      check.
##   2  m_local_re -- the local model WITH the year random effect. It asks
##      whether SST, biomass and retention track SPUE from fortnight to
##      fortnight within a year, beyond each year's average. That is the
##      within-season test of retention.
##
## Sensitivities (fixed before fitting):
##   - year RE removed (do biomass and chl "revive" without it?)
##   - seasonal term added (bin as a factor). Without it, a per-bin SST effect
##     can be seasonal timing -- later, warmer fortnights have more whales.
##     With bin in the model, SST and retention are measured against the usual
##     seasonal pattern.
##   - projection of the GoM3 fits onto the 2017-2020 bins: every model with
##     predictors, on the GoM4 bins where all its predictors exist (CPR models:
##     2017 only -- no CPR tows Aug 2017 - Jul 2020). n_outside counts the bins
##     with any predictor outside its GoM3 range (extrapolation).
##
## Reads   data/narw/prepared/{spue_bins, bin_terms, supply_year}.csv,
##         inputs/data_products/cpr_wss_annual_index.csv
## Writes  summaries/narw/10_perbin_{scoreboard, terms, re_sensitivity,
##           season_sensitivity, projection}.csv
##         plots/narw/10_perbin_fold.png

## Folders: the main run reads and writes data/narw/prepared/, summaries/narw/ and
## plots/narw/; a sensitivity run uses a <RUN_TAG>/ subfolder of each (00_settings.R).

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RUN_TAG and the run's folders (run_prep, out_summ, out_plots)

K <- 5L


## ===========================================================================
## 1. The per-bin tables
## ===========================================================================

spue_bins <- read.csv(file.path(run_prep,  "spue_bins.csv"),   stringsAsFactors = FALSE)   # 01, this run
bin_terms <- read.csv(file.path(run_prep,  "bin_terms.csv"),   stringsAsFactors = FALSE)   # 06, this run
supply    <- read.csv(file.path(base_prep, "supply_year.csv"), stringsAsFactors = FALSE)   # 05, shared

cat("retention:", unique(na.omit(bin_terms$ret_metric)), "\n")

## Supply as in 06: one column per variable x source, plus CPR accumulation
## (WSS only).
supply_wide <- supply %>%
  select(year, era, source, conn_yr, bio_yr, chl_yr, accum_yr) %>%
  pivot_wider(names_from = source, values_from = c(conn_yr, bio_yr, chl_yr, accum_yr)) %>%
  select(-chl_yr_JB) %>%
  left_join(supply %>% filter(source == "WSS") %>%
              select(year, era, cpr_accum_cfin_WSS = cpr_accum_cfin_yr, cpr_accum_energy_WSS = cpr_accum_energy_yr),
            by = c("year", "era"))

## The CPR annual index, as in 06 (biological year = the SPUE year; log scale).
## Not an FVCOM product, so joined by year alone.
cpr_index <- read.csv("inputs/data_products/cpr_wss_annual_index.csv", stringsAsFactors = FALSE) %>%
  transmute(year = bio_year, cpr_cfin_WSS = cfin_gam_night_log, cpr_energy_WSS = energy_gam_night_log10)

bins_all <- spue_bins %>%
  select(year, bin, spue) %>%
  left_join(bin_terms %>% select(year, bin, SST_GMB, bio_GMB, ret_GMB), by = c("year", "bin")) %>%
  left_join(cpr_index, by = "year")

## GoM3: 1987-2016, GoM3 supply (2016 included with its GoM3 values).
bins_gom3 <- bins_all %>% filter(year <= 2016) %>% mutate(era = "GoM3") %>%
  left_join(supply_wide, by = c("year", "era"))

## GoM4: the 2017-2020 projection target, GoM4 supply and GoM4 retention (06
## takes bin retention from GoM4 for 2017 on).
bins_gom4 <- bins_all %>% filter(year >= 2017) %>% mutate(era = "GoM4") %>%
  left_join(supply_wide, by = c("year", "era"))

## Pooled, era by date (GoM4 from 2016) -- for the one era-check fit.
bins_pooled <- bins_all %>% mutate(era = ifelse(year >= 2016, "GoM4", "GoM3")) %>%
  left_join(supply_wide, by = c("year", "era")) %>%
  mutate(era = factor(era, levels = c("GoM3", "GoM4")))

all_vars <- c("SST_GMB", "bio_GMB", "ret_GMB",
              "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
              "bio_yr_WSS", "bio_yr_JB", "bio_yr_Browns",
              "cpr_cfin_WSS", "cpr_energy_WSS",
              "chl_yr_WSS", "chl_yr_Browns",
              "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
              "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")

## Main fitting rows: GoM3 bins where every variable exists (DFO biomass and
## chl start in 1999; the CPR covers every GoM3 year), so every model is fitted
## to the same bins and AIC compares.
d <- bins_gom3 %>% filter(if_all(all_of(all_vars), ~ !is.na(.x))) %>%
  mutate(year_f = factor(year), bin_f = factor(bin))
cat("main fitting rows:", nrow(d), "bins in", n_distinct(d$year), "years (", min(d$year), "-", max(d$year), ")\n")


## ===========================================================================
## 2. The model set (12 base models, including m_local_re, plus the CPR versions)
## ===========================================================================
## Written out in full so each model can be read as it stands. CPR versions
## take the base model's name plus _cprC (CPR C. finmarchicus), _cprE (CPR
## energy), _cprCacc or _cprEacc (CPR accumulation): the DFO WSS term is
## replaced, nothing else changes.

specs <- list(
  m0          = spue ~ 1,
  m0_re       = spue ~ s(year_f, bs = "re"),
  m_local     = spue ~ s(SST_GMB, k = K) + s(bio_GMB, k = K) + s(ret_GMB, k = K),
  m_local_re  = spue ~ s(SST_GMB, k = K) + s(bio_GMB, k = K) + s(ret_GMB, k = K) + s(year_f, bs = "re"),
  m_snap_JB   = spue ~ s(SST_GMB, k = K) + s(bio_yr_JB, k = K) + s(conn_yr_JB, k = K) + s(year_f, bs = "re"),
  m_snap_WSS  = spue ~ s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                       s(year_f, bs = "re"),
  m_snap_Browns = spue ~ s(SST_GMB, k = K) + s(bio_yr_Browns, k = K) + s(chl_yr_Browns, k = K) +
                         s(conn_yr_Browns, k = K) + s(year_f, bs = "re"),
  m_snap_JB_WSS = spue ~ s(SST_GMB, k = K) + s(bio_yr_JB, k = K) + s(conn_yr_JB, k = K) +
                         s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_snap_JB_Browns = spue ~ s(SST_GMB, k = K) + s(bio_yr_JB, k = K) + s(conn_yr_JB, k = K) +
                            s(bio_yr_Browns, k = K) + s(chl_yr_Browns, k = K) + s(conn_yr_Browns, k = K) +
                            s(year_f, bs = "re"),
  m_snap_WSS_Browns = spue ~ s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                             s(bio_yr_Browns, k = K) + s(chl_yr_Browns, k = K) + s(conn_yr_Browns, k = K) +
                             s(year_f, bs = "re"),
  m_snap_full = spue ~ s(SST_GMB, k = 4) + s(ret_GMB, k = 4) +
                       s(bio_yr_JB, k = 4) + s(conn_yr_JB, k = 4) +
                       s(bio_yr_WSS, k = 4) + s(chl_yr_WSS, k = 4) + s(conn_yr_WSS, k = 4) +
                       s(bio_yr_Browns, k = 4) + s(chl_yr_Browns, k = 4) + s(conn_yr_Browns, k = 4) +
                       s(year_f, bs = "re"),
  m_accum_full = spue ~ s(SST_GMB, k = K) + s(ret_GMB, k = K) +
                        s(accum_yr_JB, k = K) + s(accum_yr_WSS, k = K) + s(accum_yr_Browns, k = K) +
                        s(year_f, bs = "re"),

  ## CPR versions: bio_yr_WSS -> cpr_cfin_WSS / cpr_energy_WSS
  m_snap_WSS_cprC = spue ~ s(SST_GMB, k = K) + s(cpr_cfin_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                           s(year_f, bs = "re"),
  m_snap_WSS_cprE = spue ~ s(SST_GMB, k = K) + s(cpr_energy_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                           s(year_f, bs = "re"),
  m_snap_JB_WSS_cprC = spue ~ s(SST_GMB, k = K) + s(bio_yr_JB, k = K) + s(conn_yr_JB, k = K) +
                              s(cpr_cfin_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_snap_JB_WSS_cprE = spue ~ s(SST_GMB, k = K) + s(bio_yr_JB, k = K) + s(conn_yr_JB, k = K) +
                              s(cpr_energy_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_snap_WSS_Browns_cprC = spue ~ s(SST_GMB, k = K) + s(cpr_cfin_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                                  s(bio_yr_Browns, k = K) + s(chl_yr_Browns, k = K) + s(conn_yr_Browns, k = K) +
                                  s(year_f, bs = "re"),
  m_snap_WSS_Browns_cprE = spue ~ s(SST_GMB, k = K) + s(cpr_energy_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                                  s(bio_yr_Browns, k = K) + s(chl_yr_Browns, k = K) + s(conn_yr_Browns, k = K) +
                                  s(year_f, bs = "re"),
  m_snap_full_cprC = spue ~ s(SST_GMB, k = 4) + s(ret_GMB, k = 4) +
                            s(bio_yr_JB, k = 4) + s(conn_yr_JB, k = 4) +
                            s(cpr_cfin_WSS, k = 4) + s(chl_yr_WSS, k = 4) + s(conn_yr_WSS, k = 4) +
                            s(bio_yr_Browns, k = 4) + s(chl_yr_Browns, k = 4) + s(conn_yr_Browns, k = 4) +
                            s(year_f, bs = "re"),
  m_snap_full_cprE = spue ~ s(SST_GMB, k = 4) + s(ret_GMB, k = 4) +
                            s(bio_yr_JB, k = 4) + s(conn_yr_JB, k = 4) +
                            s(cpr_energy_WSS, k = 4) + s(chl_yr_WSS, k = 4) + s(conn_yr_WSS, k = 4) +
                            s(bio_yr_Browns, k = 4) + s(chl_yr_Browns, k = 4) + s(conn_yr_Browns, k = 4) +
                            s(year_f, bs = "re"),

  ## CPR versions: accum_yr_WSS -> cpr_accum_cfin_WSS / cpr_accum_energy_WSS
  m_accum_full_cprCacc = spue ~ s(SST_GMB, k = K) + s(ret_GMB, k = K) +
                                s(accum_yr_JB, k = K) + s(cpr_accum_cfin_WSS, k = K) + s(accum_yr_Browns, k = K) +
                                s(year_f, bs = "re"),
  m_accum_full_cprEacc = spue ~ s(SST_GMB, k = K) + s(ret_GMB, k = K) +
                                s(accum_yr_JB, k = K) + s(cpr_accum_energy_WSS, k = K) + s(accum_yr_Browns, k = K) +
                                s(year_f, bs = "re")
)
cat("models:", length(specs), "(12 base models + 10 CPR versions)\n")


## ===========================================================================
## 3. Fit, and read every smooth
## ===========================================================================

fits <- list(); score_rows <- list(); term_rows <- list()

for (nm in names(specs)) {
  cat("fit:", nm, "\n")
  fit <- gam(specs[[nm]], family = tw(), data = d, method = "REML", select = TRUE)
  fits[[nm]] <- fit

  st <- summary(fit)$s.table              # rows = smooths: edf, Ref.df, F, p-value
  re_edf <- if ("s(year_f)" %in% rownames(st)) st["s(year_f)", "edf"] else NA_real_

  score_rows[[nm]] <- data.frame(model = nm, n = nrow(d), AIC = AIC(fit),
                                 dev_expl = summary(fit)$dev.expl,
                                 tweedie_p = fit$family$getTheta(TRUE),
                                 year_re_edf = re_edf, row.names = NULL)

  ## Per-smooth readout (year RE excluded). fold = exp(range of the term's
  ## contribution); dir from the sign of its correlation with the predictor.
  smooths <- setdiff(rownames(st), "s(year_f)")
  if (length(smooths) > 0) {
    tp <- predict(fit, type = "terms")
    for (s_nm in smooths) {
      var  <- sub("^s\\((.*)\\)$", "\\1", s_nm)
      contrib <- tp[, s_nm]
      term_rows[[paste(nm, s_nm)]] <- data.frame(
        model = nm, term = var,
        edf   = st[s_nm, "edf"],
        p     = st[s_nm, "p-value"],
        fold  = exp(max(contrib) - min(contrib)),
        dir   = ifelse(exp(max(contrib) - min(contrib)) < 1.05, "flat",
                       ifelse(cor(d[[var]], contrib) > 0, "up", "down")),
        row.names = NULL)
    }
  }
}

scoreboard <- bind_rows(score_rows) %>%
  mutate(dAIC_vs_m0 = AIC - AIC[model == "m0"], dAIC_vs_m0_re = AIC - AIC[model == "m0_re"])
terms_tab <- bind_rows(term_rows)

cat("\n---- Scoreboard (AIC is NOT the headline with the year RE in; see header) ----\n")
print(scoreboard %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

cat("\n---- Every smooth: EDF, p, fold-change across the observed range ----\n")
print(as.data.frame(terms_tab %>% mutate(across(c(edf, p, fold), ~ signif(.x, 3)))))

cat("\n---- Retention, in every model that has it ----\n")
print(as.data.frame(terms_tab %>% filter(term == "ret_GMB")), digits = 3)


## ===========================================================================
## 4. Sensitivity: year random effect removed
## ===========================================================================
## With the RE out, year-level terms (biomass, chl,
## connectivity) no longer compete with free per-year intercepts -- but the 5
## bins of a year are then treated as 5 independent tests of one year-level
## value (pseudoreplication), so the RE-out result is over-confident. Shown for
## the WSS model and the local model.

no_re_specs <- list(
  m_snap_WSS = spue ~ s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K),
  m_local_re = spue ~ s(SST_GMB, k = K) + s(bio_GMB, k = K) + s(ret_GMB, k = K)
)

re_rows <- list()
for (nm in names(no_re_specs)) {
  fit_no  <- gam(no_re_specs[[nm]], family = tw(), data = d, method = "REML", select = TRUE)
  st_in   <- summary(fits[[nm]])$s.table
  st_out  <- summary(fit_no)$s.table
  for (s_nm in setdiff(rownames(st_out), "s(year_f)")) {
    re_rows[[paste(nm, s_nm)]] <- data.frame(model = nm, term = s_nm,
                                             edf_RE_in = st_in[s_nm, "edf"], p_RE_in = st_in[s_nm, "p-value"],
                                             edf_RE_out = st_out[s_nm, "edf"], p_RE_out = st_out[s_nm, "p-value"],
                                             row.names = NULL)
  }
}
re_tab <- bind_rows(re_rows)
cat("\n---- Year RE in vs out ----\n"); print(re_tab, digits = 3)


## ===========================================================================
## 5. Sensitivity: seasonal term (bin as a factor)
## ===========================================================================
## Each fortnight gets its own baseline, so a remaining SST or retention effect
## is relative to the usual seasonal pattern rather than the pattern itself.

season_specs <- list(
  m_local_re = spue ~ bin_f + s(SST_GMB, k = K) + s(bio_GMB, k = K) + s(ret_GMB, k = K) + s(year_f, bs = "re"),
  m_snap_WSS = spue ~ bin_f + s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) +
                      s(conn_yr_WSS, k = K) + s(year_f, bs = "re")
)

season_rows <- list()
for (nm in names(season_specs)) {
  fit_bin <- gam(season_specs[[nm]], family = tw(), data = d, method = "REML", select = TRUE)
  st0 <- summary(fits[[nm]])$s.table
  st1 <- summary(fit_bin)$s.table
  for (s_nm in setdiff(rownames(st1), "s(year_f)")) {
    season_rows[[paste(nm, s_nm)]] <- data.frame(model = nm, term = s_nm,
                                                 edf_no_bin = st0[s_nm, "edf"], p_no_bin = st0[s_nm, "p-value"],
                                                 edf_with_bin = st1[s_nm, "edf"], p_with_bin = st1[s_nm, "p-value"],
                                                 row.names = NULL)
  }
  cat("\n", nm, "+ bin: seasonal baselines (link scale, relative to bin 3):\n")
  print(round(summary(fit_bin)$p.table, 3))
}
season_tab <- bind_rows(season_rows)
cat("\n---- Seasonal term out vs in ----\n"); print(season_tab, digits = 3)


## ===========================================================================
## 6. Projection onto 2017-2020, and one pooled fit with an era term
## ===========================================================================
## Projection: every model with predictors (all but m0 and m0_re), predicted
## for the GoM4 bins with the year random effect set to zero (new years have
## no RE level of their own). Each model uses the GoM4 bins where all ITS
## predictors exist: the base models share the same bins; the CPR models have
## 2017 only (no CPR tows Aug 2017 - Jul 2020), so n_bins and years are shown.
## n_outside = bins with any of the model's predictors outside the range it had
## in the GoM3 fitting rows (d) -- extrapolation.

g4_all <- bins_gom4 %>%
  mutate(year_f = factor(levels(d$year_f)[1], levels = levels(d$year_f)), bin_f = factor(bin))

proj_rows <- list()
for (nm in setdiff(names(specs), c("m0", "m0_re"))) {
  ## The model's predictors. all.vars() also returns K (the basis size in
  ## s(x, k = K)), so keep only names that are data columns.
  vars_nm <- intersect(setdiff(all.vars(specs[[nm]]), c("spue", "year_f", "bin_f")), names(d))
  g4      <- g4_all %>% filter(if_all(all_of(vars_nm), ~ !is.na(.x)))

  out4 <- rep(FALSE, nrow(g4))
  for (x in vars_nm) out4 <- out4 | g4[[x]] < min(d[[x]]) | g4[[x]] > max(d[[x]])

  pred <- as.numeric(predict(fits[[nm]], newdata = g4, type = "response", exclude = "s(year_f)"))
  proj_rows[[nm]] <- data.frame(model = nm, n_bins = nrow(g4), years = paste(unique(g4$year), collapse = " "),
                                n_outside = sum(out4),
                                has_retention = "ret_GMB" %in% vars_nm,
                                has_cpr = any(grepl("^cpr_", vars_nm)),
                                obs_mean = mean(g4$spue), pred_mean = mean(pred),
                                rho = if (nrow(g4) > 2) cor(g4$spue, pred, method = "spearman") else NA_real_,
                                row.names = NULL)
}
proj_tab <- bind_rows(proj_rows)
cat("\n---- Projection, GoM3 fits -> 2017-2020 bins ----\n"); print(proj_tab, digits = 3)

## Era check: the WSS model fitted on all years pooled, with an era term, to
## see whether the WSS connectivity smooth holds across both FVCOM eras.
dp <- bins_pooled %>% filter(if_all(all_of(c("SST_GMB", "bio_yr_WSS", "chl_yr_WSS", "conn_yr_WSS")), ~ !is.na(.x))) %>%
  mutate(year_f = factor(year))
fit_pool <- gam(spue ~ era + s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) +
                  s(conn_yr_WSS, k = K) + s(year_f, bs = "re"),
                family = tw(), data = dp, method = "REML", select = TRUE)
cat("\n---- m_snap_WSS pooled with era (era check), n =", nrow(dp), "bins ----\n")
print(summary(fit_pool)$s.table, digits = 3)


## ===========================================================================
## 7. Write tables and the summary figure
## ===========================================================================

write.csv(scoreboard, file.path(out_summ, "10_perbin_scoreboard.csv"),         row.names = FALSE)
write.csv(terms_tab,  file.path(out_summ, "10_perbin_terms.csv"),              row.names = FALSE)
write.csv(re_tab,     file.path(out_summ, "10_perbin_re_sensitivity.csv"),     row.names = FALSE)
write.csv(season_tab, file.path(out_summ, "10_perbin_season_sensitivity.csv"), row.names = FALSE)
write.csv(proj_tab,   file.path(out_summ, "10_perbin_projection.csv"),         row.names = FALSE)

## Fold-change of every smooth in every model. Filled = p < 0.05 and EDF > 0.5
## (a detectable, non-shrunk shape); open = shrunk or not distinguishable from flat.
fold_plot <- terms_tab %>%
  mutate(detected = ifelse(p < 0.05 & edf > 0.5, "p < 0.05, not shrunk", "shrunk or n.s."),
         model = factor(model, levels = rev(names(specs))))

p_fold <- ggplot(fold_plot, aes(fold, model, shape = detected)) +
  geom_vline(xintercept = 1, colour = "grey60") +
  geom_point(size = 2.2) +
  scale_shape_manual(values = c("p < 0.05, not shrunk" = 16, "shrunk or n.s." = 1), name = NULL) +
  scale_x_log10() +
  facet_wrap(~ term, ncol = 4) +
  labs(title = "2-week analysis: fold-change of each smooth across its observed range",
       subtitle = paste0("GoM3 bins ", min(d$year), "-", max(d$year), " (n = ", nrow(d), "). Retention = ",
                         unique(na.omit(bin_terms$ret_metric)), "."),
       x = "fold-change in SPUE, lowest to highest predictor value (log scale)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))
ggsave(file.path(out_plots, "10_perbin_fold.png"), p_fold, width = 13, height = 13, dpi = 150)

cat("\nwrote 10_perbin_ tables to", out_summ, "and 10_perbin_fold.png to", out_plots, "\n")
