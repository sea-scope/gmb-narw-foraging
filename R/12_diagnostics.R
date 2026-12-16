## 12_diagnostics.R  (step 12 of 12 -- checks on the selected models)
##
## Checks on the models that the annual comparison (08) selects: every
## specification within 2 AICc of the best in its tier, plus WSS connectivity
## alone (the best model of the straight-line comparison). Run after 08.
##
## STATUS. Diagnostic only: nothing here selects, drops or re-ranks a model.
##
## 1. Dropping years. Each model is refitted with every year left out in turn.
##    Per term: the range of edf and p over those refits, the year whose
##    removal weakens it most, and how many refits leave p < 0.05. Tier 1
##    also: which of {WSS accumulation, WSS connectivity, intercept only} has
##    the lowest AICc when each year is left out.
##    (The leave-one-year-out prediction skill is in 08_{tier}_loyo.csv.)
##
## 2. Residual autocorrelation. Years are consecutive in both tiers. Lag-1
##    autocorrelation of the deviance residuals with a Ljung-Box test (lags
##    1-3), next to the same for log(1 + SPUE) itself and for the
##    intercept-only residuals. If a model's residuals are less autocorrelated
##    than SPUE, the predictors carry the year-to-year persistence; what
##    remains makes the p-values and intervals somewhat too optimistic.
##    n_eff_ratio = (1 - r1) / (1 + r1): the rough share of the years that
##    count as independent at that lag-1 value.
##
## 2b. Autocorrelation-corrected fit (sensitivity). The same model refitted
##    with AR(1) errors: each year's residual is correlated phi with the
##    previous year's, phi estimated with the model (mgcv::gamm, corAR1 over
##    year). gamm cannot estimate the Tweedie power, so it is fixed at the
##    value the main fit estimated, and it fits by penalised quasi-likelihood
##    (PQL), not ML: there is no likelihood, so no AICc and no re-ranking.
##    The comparison is therefore gamm without AR(1) against gamm with it --
##    like for like -- with the main (ML) fit alongside. Per term: edf, p and
##    fold (SPUE multiplier across the fitted years) in each; per model: phi
##    and the lag-1 autocorrelation left in the residuals.
##    converged_* = FALSE: the PQL optimiser gave a convergence warning; do
##    not read that row.
##    Read as: does the term keep its shape and its p-value once the
##    year-to-year persistence is given to the errors?
##
## 3. Overlap between predictors (models with two or more terms): worst-case
##    concurvity (mgcv::concurvity, 0 = none, 1 = one term is a function of
##    the others) and the largest pairwise |Spearman|.
##
## 4. Basis size. mgcv::k.check p-value per term (low = k may be too small),
##    and the same model refitted with k = 6: change in edf and in AICc.
##    Little change = k = 4 is not what limits the curve.
##
## Reads   data/narw/prepared/annual_gom3.csv
##         summaries/narw/08_{tier1,tier2}_aicc_table.csv
## Writes  summaries/narw/12_{drop_year, drop_year_tier1_best, residual_acf,
##           ar1_sensitivity, concurvity, basis_size}.csv
##         plots/narw/12_drop_year.png, 12_residuals.png

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)
library(nlme)               # corAR1, used by mgcv::gamm

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RUN_TAG and the run's folders (run_prep, out_summ, out_plots)

SMOOTH_K <- 4               # as 08

theme_r <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))


## ===========================================================================
## 0. Data (as 08) and the models to check
## ===========================================================================

gom3 <- read.csv(file.path(run_prep, "annual_gom3.csv"), stringsAsFactors = FALSE)

cpr_v   <- c("cpr_cfin_WSS", "cpr_energy_WSS", "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")
t1_vars <- c("SST_GMB", "ret_GMB", "bio_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
             "bio_yr_WSS", "bio_yr_JB", "bio_yr_Browns", "chl_yr_WSS", "chl_yr_Browns",
             "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns", cpr_v)
t2_vars <- c("SST_GMB", "ret_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns", cpr_v)

for (v in t1_vars) gom3[[paste0("z_", v)]] <- (gom3[[v]] - mean(gom3[[v]], na.rm = TRUE)) / sd(gom3[[v]], na.rm = TRUE)

dat_of <- list("Tier 1" = gom3 %>% filter(if_all(all_of(t1_vars), ~ !is.na(.x))) %>% arrange(year),
               "Tier 2" = gom3 %>% filter(if_all(all_of(t2_vars), ~ !is.na(.x))) %>% arrange(year))
for (tier in names(dat_of)) stopifnot(all(diff(dat_of[[tier]]$year) == 1))   # consecutive years: lags are real lags

spec_formula <- function(v, k = SMOOTH_K) {
  if (length(v) == 0) spue ~ 1 else reformulate(sprintf("s(z_%s, k = %d)", v, k), response = "spue")
}
fit_tw <- function(fm, dat) gam(fm, family = tw(), data = dat, method = "ML")
aicc   <- function(fit, n) { k <- attr(logLik(fit), "df"); AIC(fit) + 2 * k * (k + 1) / (n - k - 1) }

tabs <- list("Tier 1" = read.csv(file.path(out_summ, "08_tier1_aicc_table.csv"), stringsAsFactors = FALSE),
             "Tier 2" = read.csv(file.path(out_summ, "08_tier2_aicc_table.csv"), stringsAsFactors = FALSE))
models <- bind_rows(lapply(names(tabs), function(tier)
  tabs[[tier]] %>% filter((dAICc < 2 & n_terms > 0) | label == "conn_yr_WSS") %>%
    transmute(tier = tier, model = label, dAICc)))
vars_of <- function(model) strsplit(model, " + ", fixed = TRUE)[[1]]
cat("models checked:\n"); print(models, digits = 2)


## ===========================================================================
## 1. Dropping years
## ===========================================================================

drop_rows <- list()
for (i in seq_len(nrow(models))) {
  tier <- models$tier[i]; v <- vars_of(models$model[i]); dat <- dat_of[[tier]]
  full <- summary(fit_tw(spec_formula(v), dat))$s.table
  for (yr in dat$year) {
    st <- summary(fit_tw(spec_formula(v), dat %>% filter(year != yr)))$s.table
    drop_rows[[length(drop_rows) + 1]] <- data.frame(
      tier = tier, model = models$model[i], term = v, dropped = yr,
      edf = st[, "edf"], p = st[, "p-value"], edf_all = full[, "edf"], p_all = full[, "p-value"], row.names = NULL)
  }
}
drop_all <- bind_rows(drop_rows)
drop_tab <- drop_all %>% group_by(tier, model, term) %>%
  summarise(n_years = n(), edf_all = first(edf_all), p_all = first(p_all),
            edf_min = min(edf), edf_max = max(edf), p_median = median(p), p_max = max(p),
            year_p_max = dropped[which.max(p)], n_p_below_05 = sum(p < 0.05), .groups = "drop") %>%
  left_join(models, by = c("tier", "model")) %>% arrange(tier, dAICc, term)
cat("\n---- Dropping each year in turn: is each term still there? ----\n")
print(as.data.frame(drop_tab %>% select(tier, model, term, edf_all, p_all, edf_min, edf_max, p_median, p_max, year_p_max, n_p_below_05, n_years)), digits = 3)

## Tier 1: which of the three single models leads when each year is left out?
t1 <- dat_of[["Tier 1"]]
lead_tab <- bind_rows(lapply(t1$year, function(yr) {
  d <- t1 %>% filter(year != yr); n <- nrow(d)
  a <- c(accum_yr_WSS = aicc(fit_tw(spec_formula("accum_yr_WSS"), d), n),
         conn_yr_WSS  = aicc(fit_tw(spec_formula("conn_yr_WSS"),  d), n),
         intercept    = aicc(fit_tw(spec_formula(character(0)),   d), n))
  data.frame(dropped = yr, best = names(a)[which.min(a)],
             accum_minus_conn = a[["accum_yr_WSS"]] - a[["conn_yr_WSS"]],
             accum_minus_null = a[["accum_yr_WSS"]] - a[["intercept"]],
             conn_minus_null  = a[["conn_yr_WSS"]]  - a[["intercept"]], row.names = NULL)
}))
cat("\n---- Tier 1, each year left out: AICc differences (negative = the first is better) ----\n")
print(lead_tab, digits = 3)
cat("lowest AICc of the three, over the 18 refits:\n"); print(table(lead_tab$best))


## ===========================================================================
## 2. Residual autocorrelation
## ===========================================================================

acf_row <- function(x, tier, what) {
  r  <- acf(x, lag.max = 3, plot = FALSE)$acf[2:4]
  lb <- Box.test(x, lag = 3, type = "Ljung-Box")
  data.frame(tier = tier, series = what, n = length(x), r1 = r[1], r2 = r[2], r3 = r[3],
             ljung_box_p = lb$p.value, n_eff_ratio = (1 - r[1]) / (1 + r[1]), row.names = NULL)
}
acf_rows <- list(); resid_rows <- list()
for (tier in names(dat_of)) {
  dat <- dat_of[[tier]]
  acf_rows[[length(acf_rows) + 1]] <- acf_row(log1p(dat$spue), tier, "log(1 + SPUE) itself")
  acf_rows[[length(acf_rows) + 1]] <- acf_row(residuals(fit_tw(spue ~ 1, dat), type = "deviance"), tier, "(intercept only)")
  for (m in models$model[models$tier == tier]) {
    res <- residuals(fit_tw(spec_formula(vars_of(m)), dat), type = "deviance")
    acf_rows[[length(acf_rows) + 1]] <- acf_row(res, tier, m)
    resid_rows[[length(resid_rows) + 1]] <- data.frame(tier = tier, model = m, year = dat$year, resid = res)
  }
}
acf_tab <- bind_rows(acf_rows)
cat("\n---- Autocorrelation: SPUE, and the deviance residuals of each model ----\n")
print(acf_tab, digits = 2)


## ===========================================================================
## 2b. Autocorrelation-corrected fit (sensitivity)
## ===========================================================================

fold_of <- function(g) apply(predict(g, type = "terms"), 2, function(x) exp(diff(range(x))))
ar1_rows <- list()
for (i in seq_len(nrow(models))) {
  tier <- models$tier[i]; v <- vars_of(models$model[i]); dat <- dat_of[[tier]]
  f_ml  <- fit_tw(spec_formula(v), dat)
  tw_p  <- f_ml$family$getTheta(TRUE)                       # Tweedie power of the main fit
  fam   <- Tweedie(p = tw_p, link = power(0))               # power(0) = log link
  ## A fit whose optimiser did not converge is kept but flagged (converged_*).
  warned <- c(noar = FALSE, ar1 = FALSE)
  quiet  <- function(which, expr) withCallingHandlers(
    tryCatch(expr, error = function(e) NULL),
    warning = function(w) { warned[[which]] <<- TRUE; invokeRestart("muffleWarning") })
  g0 <- quiet("noar", gamm(spec_formula(v), family = fam, data = dat, verbosePQL = FALSE))
  g1 <- quiet("ar1",  gamm(spec_formula(v), family = fam, data = dat, verbosePQL = FALSE,
                           correlation = corAR1(form = ~ year)))
  if (warned[["ar1"]]) {                       # second try with the other optimiser; keep the first if that fails
    warned[["ar1"]] <- FALSE
    g1b <- quiet("ar1", gamm(spec_formula(v), family = fam, data = dat, verbosePQL = FALSE,
                             correlation = corAR1(form = ~ year), control = lmeControl(opt = "optim")))
    if (is.null(g1b)) warned[["ar1"]] <- TRUE else g1 <- g1b
  }
  if (is.null(g0) || is.null(g1)) { cat("gamm failed:", tier, models$model[i], "\n"); next }
  phi <- as.numeric(coef(g1$lme$modelStruct$corStruct, unconstrained = FALSE))
  phi_ci <- tryCatch(intervals(g1$lme, which = "var-cov")$corStruct[1, c("lower", "upper")],
                     error = function(e) c(lower = NA_real_, upper = NA_real_))
  r1 <- function(g) acf(residuals(g$lme, type = "normalized"), lag.max = 1, plot = FALSE)$acf[2]
  ar1_rows[[length(ar1_rows) + 1]] <- data.frame(
    tier = tier, model = models$model[i], term = v, tweedie_p = tw_p,
    phi = phi, phi_lo = phi_ci[["lower"]], phi_hi = phi_ci[["upper"]],
    edf_ml   = summary(f_ml)$s.table[, "edf"],   p_ml   = summary(f_ml)$s.table[, "p-value"],   fold_ml   = fold_of(f_ml),
    edf_noar = summary(g0$gam)$s.table[, "edf"], p_noar = summary(g0$gam)$s.table[, "p-value"], fold_noar = fold_of(g0$gam),
    edf_ar1  = summary(g1$gam)$s.table[, "edf"], p_ar1  = summary(g1$gam)$s.table[, "p-value"], fold_ar1  = fold_of(g1$gam),
    resid_r1_noar = r1(g0), resid_r1_ar1 = r1(g1),
    converged_noar = !warned[["noar"]], converged_ar1 = !warned[["ar1"]], row.names = NULL)
}
ar1_tab <- bind_rows(ar1_rows)
cat("\n---- AR(1) sensitivity: main fit (ML), gamm without AR(1), gamm with AR(1) ----\n")
print(as.data.frame(ar1_tab %>% select(tier, model, term, phi, phi_lo, phi_hi, edf_ml, edf_noar, edf_ar1, p_ml, p_noar, p_ar1)), digits = 2)
print(as.data.frame(ar1_tab %>% select(tier, model, term, fold_ml, fold_noar, fold_ar1, resid_r1_noar, resid_r1_ar1, converged_noar, converged_ar1)), digits = 2)


## ===========================================================================
## 3. Overlap between predictors
## ===========================================================================

conc_rows <- list()
for (i in which(lengths(lapply(models$model, vars_of)) > 1)) {
  tier <- models$tier[i]; v <- vars_of(models$model[i]); dat <- dat_of[[tier]]
  cc  <- concurvity(fit_tw(spec_formula(v), dat), full = TRUE)["worst", -1]
  rho <- abs(cor(dat[, v], method = "spearman")); diag(rho) <- 0
  conc_rows[[length(conc_rows) + 1]] <- data.frame(tier = tier, model = models$model[i], term = v,
                                                    concurvity_worst = as.numeric(cc),
                                                    max_abs_spearman = apply(rho, 1, max), row.names = NULL)
}
conc_tab <- bind_rows(conc_rows)
cat("\n---- Overlap between predictors (models with 2+ terms) ----\n")
print(conc_tab, digits = 2)


## ===========================================================================
## 4. Basis size
## ===========================================================================

set.seed(1)                                   # k.check uses a permutation test
k_rows <- list()
for (i in seq_len(nrow(models))) {
  tier <- models$tier[i]; v <- vars_of(models$model[i]); dat <- dat_of[[tier]]; n <- nrow(dat)
  f4 <- fit_tw(spec_formula(v), dat); f6 <- fit_tw(spec_formula(v, k = 6), dat)
  kc <- k.check(f4)
  k_rows[[i]] <- data.frame(tier = tier, model = models$model[i], term = v,
                            edf_k4 = summary(f4)$s.table[, "edf"], k_check_p = kc[, "p-value"],
                            edf_k6 = summary(f6)$s.table[, "edf"],
                            AICc_k6_minus_k4 = aicc(f6, n) - aicc(f4, n), row.names = NULL)
}
k_tab <- bind_rows(k_rows)
cat("\n---- Basis size: k.check, and the same model with k = 6 ----\n")
print(k_tab, digits = 3)


## ===========================================================================
## 5. Write
## ===========================================================================

write.csv(drop_tab, file.path(out_summ, "12_drop_year.csv"),            row.names = FALSE)
write.csv(lead_tab, file.path(out_summ, "12_drop_year_tier1_best.csv"), row.names = FALSE)
write.csv(acf_tab,  file.path(out_summ, "12_residual_acf.csv"),         row.names = FALSE)
write.csv(ar1_tab,  file.path(out_summ, "12_ar1_sensitivity.csv"),      row.names = FALSE)
write.csv(conc_tab, file.path(out_summ, "12_concurvity.csv"),           row.names = FALSE)
write.csv(k_tab,    file.path(out_summ, "12_basis_size.csv"),           row.names = FALSE)

## p of each term with each year left out. Filled point = all years.
drop_plot <- drop_all %>% mutate(panel = paste0(tier, ": ", model, "\n", term))
p_drop <- ggplot(drop_plot, aes(dropped, p)) +
  geom_hline(yintercept = 0.05, linetype = 2, colour = "firebrick") +
  geom_hline(aes(yintercept = p_all), colour = "grey50") +
  geom_point(size = 1.4) +
  geom_text(data = drop_plot %>% group_by(panel) %>% slice_max(p, n = 2), aes(label = dropped),
            size = 2.8, vjust = -0.7, colour = "grey25") +
  scale_y_sqrt(breaks = c(0.01, 0.05, 0.1, 0.25, 0.5, 1), limits = c(0, 1.1)) +
  facet_wrap(~ panel, ncol = 4) +
  labs(title = "Does each term survive leaving a year out?",
       subtitle = "p-value of the term (test: the curve is flat) with the year on the x-axis left out. Grey line: all years. Dashed: 0.05.\nLabelled: the two years whose removal weakens the term most.",
       x = "year left out", y = "p (square-root axis)") +
  theme_r + theme(strip.text = element_text(size = 7.5))
ggsave(file.path(out_plots, "12_drop_year.png"), p_drop, width = 14, height = 10, dpi = 150)

p_res <- ggplot(bind_rows(resid_rows) %>% mutate(panel = paste0(tier, ": ", model)), aes(year, resid)) +
  annotate("rect", xmin = 2008, xmax = 2012, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(colour = "grey60") + geom_point(size = 1.3) +
  facet_wrap(~ panel, ncol = 3, scales = "free_x") +
  labs(title = "Residuals through time",
       subtitle = "Deviance residuals of each selected model. Runs of the same sign = year-to-year persistence the model does not explain.\nGrey band: 2008-2012.",
       x = NULL, y = "deviance residual") +
  theme_r + theme(strip.text = element_text(size = 8))
ggsave(file.path(out_plots, "12_residuals.png"), p_res, width = 13, height = 9, dpi = 150)

cat("\nwrote 12_ tables to", out_summ, "and 12_ figures to", out_plots, "\n")
