## 11_perbin_checks.R  (step 11 of 12 -- additions to the 2-week analysis)
##
## Three additions to 10_perbin_models.R, prompted by the annual comparison
## with smooths (08) and its checks (12). 10 already fits smooths and is not
## refitted or changed here.
##
## STATUS. Sensitivity only: the model set of 10 was fixed before fitting and
## stays the 2-week result.
##
## Fitting is exactly that of 10: the same bins (GoM3, 1999-2016, every
## variable present), Tweedie GAMs, REML, select = TRUE, k = 5,
## s(year_f, bs = "re") in every model. Reading a smooth is as in 10: EDF (~0 =
## shrunk out), p, fold = exp(range of the term's contribution).
##
## 1. WSS accumulation on its own. In the annual comparison with smooths, WSS
##    accumulation (DFO biomass x connectivity) leads Tier 1. In 10 it appears
##    only in m_accum_full, next to SST, retention and the JB and Browns
##    accumulations, so 10 cannot say whether it stands on its own at this
##    scale. Added, each with SST and the year random effect as in m_snap_*:
##      m_conn_WSS        SST + WSS connectivity
##      m_accum_WSS       SST + WSS accumulation
##      m_conn_accum_WSS  SST + both (does either survive the other?)
##      m_accum_WSS_ret   SST + retention + WSS accumulation (retention is a
##                        fortnight-level term here, so unlike the annual fit
##                        it is not tied to accumulation by 2012 and 2013 alone)
##    m_snap_WSS, m_accum_full and m_local_re are refitted from 10 for
##    reference (identical fits).
##
## 2. Dropping years. Each model refitted with every year (all its bins) left
##    out in turn. Per term: the range of p, how many refits keep p < 0.05,
##    and the year whose removal weakens it most. Then two joint drops, the
##    years that carry the annual curves: 2012 + 2013 (highest retention,
##    lowest accumulation) and 2012 + 2013 + 2015 (the three lowest
##    accumulation years).
##
## 3. Residual autocorrelation. Two kinds at this scale:
##      within a season   deviance residual of a bin against the previous
##                        fortnight's in the same year (lag 1; the year random
##                        effect does not deal with this)
##      between years     the year's mean residual, and the fitted year
##                        effect, against the previous year's
##    Positive within-season autocorrelation means the 5 bins of a year carry
##    fewer than 5 independent observations of a fortnight-level term
##    (retention, SST): its p-value is too optimistic.
##
## Reads   data/narw/prepared/{spue_bins, bin_terms, supply_year}.csv,
##         inputs/data_products/cpr_wss_annual_index.csv
## Writes  summaries/narw/11_perbin_{terms, drop_year, drop_joint,
##           residual_acf}.csv
##         plots/narw/11_perbin_curves.png, 11_perbin_drop_year.png

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RUN_TAG and the run's folders (run_prep, out_summ, out_plots)

K <- 5L                     # as 10

theme_r <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))


## ===========================================================================
## 0. The per-bin table (as 10, section 1: the same fitting rows)
## ===========================================================================

spue_bins <- read.csv(file.path(run_prep,  "spue_bins.csv"),   stringsAsFactors = FALSE)
bin_terms <- read.csv(file.path(run_prep,  "bin_terms.csv"),   stringsAsFactors = FALSE)
supply    <- read.csv(file.path(base_prep, "supply_year.csv"), stringsAsFactors = FALSE)

supply_wide <- supply %>%
  select(year, era, source, conn_yr, bio_yr, chl_yr, accum_yr) %>%
  pivot_wider(names_from = source, values_from = c(conn_yr, bio_yr, chl_yr, accum_yr)) %>%
  select(-chl_yr_JB) %>%
  left_join(supply %>% filter(source == "WSS") %>%
              select(year, era, cpr_accum_cfin_WSS = cpr_accum_cfin_yr, cpr_accum_energy_WSS = cpr_accum_energy_yr),
            by = c("year", "era"))
cpr_index <- read.csv("inputs/data_products/cpr_wss_annual_index.csv", stringsAsFactors = FALSE) %>%
  transmute(year = bio_year, cpr_cfin_WSS = cfin_gam_night_log, cpr_energy_WSS = energy_gam_night_log10)

all_vars <- c("SST_GMB", "bio_GMB", "ret_GMB",
              "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
              "bio_yr_WSS", "bio_yr_JB", "bio_yr_Browns",
              "cpr_cfin_WSS", "cpr_energy_WSS",
              "chl_yr_WSS", "chl_yr_Browns",
              "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
              "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")

d <- spue_bins %>% select(year, bin, spue) %>%
  left_join(bin_terms %>% select(year, bin, SST_GMB, bio_GMB, ret_GMB), by = c("year", "bin")) %>%
  left_join(cpr_index, by = "year") %>%
  filter(year <= 2016) %>% mutate(era = "GoM3") %>%
  left_join(supply_wide, by = c("year", "era")) %>%
  filter(if_all(all_of(all_vars), ~ !is.na(.x))) %>%
  arrange(year, bin) %>%
  mutate(year_f = factor(year))
cat("fitting rows:", nrow(d), "bins in", n_distinct(d$year), "years (", min(d$year), "-", max(d$year), ")\n")


## ===========================================================================
## 1. Models and term readout
## ===========================================================================

specs <- list(
  ## from 10, for reference
  m_snap_WSS   = spue ~ s(SST_GMB, k = K) + s(bio_yr_WSS, k = K) + s(chl_yr_WSS, k = K) + s(conn_yr_WSS, k = K) +
                        s(year_f, bs = "re"),
  m_accum_full = spue ~ s(SST_GMB, k = K) + s(ret_GMB, k = K) +
                        s(accum_yr_JB, k = K) + s(accum_yr_WSS, k = K) + s(accum_yr_Browns, k = K) +
                        s(year_f, bs = "re"),
  m_local_re   = spue ~ s(SST_GMB, k = K) + s(bio_GMB, k = K) + s(ret_GMB, k = K) + s(year_f, bs = "re"),
  ## added here
  m_conn_WSS       = spue ~ s(SST_GMB, k = K) + s(conn_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_accum_WSS      = spue ~ s(SST_GMB, k = K) + s(accum_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_conn_accum_WSS = spue ~ s(SST_GMB, k = K) + s(conn_yr_WSS, k = K) + s(accum_yr_WSS, k = K) + s(year_f, bs = "re"),
  m_accum_WSS_ret  = spue ~ s(SST_GMB, k = K) + s(ret_GMB, k = K) + s(accum_yr_WSS, k = K) + s(year_f, bs = "re")
)
added <- c("m_conn_WSS", "m_accum_WSS", "m_conn_accum_WSS", "m_accum_WSS_ret")

fit_bin <- function(fm, dat) gam(fm, family = tw(), data = dat, method = "REML", select = TRUE)

## Every smooth of a fit except the year effect: edf, p, fold, direction.
read_terms <- function(fit, dat) {
  st <- summary(fit)$s.table
  tp <- predict(fit, type = "terms")
  bind_rows(lapply(setdiff(rownames(st), "s(year_f)"), function(s_nm) {
    var <- sub("^s\\((.*)\\)$", "\\1", s_nm); contrib <- tp[, s_nm]
    fold <- exp(max(contrib) - min(contrib))
    data.frame(term = var, edf = st[s_nm, "edf"], p = st[s_nm, "p-value"], fold = fold,
               dir = ifelse(fold < 1.05, "flat", ifelse(cor(dat[[var]], contrib) > 0, "up", "down")), row.names = NULL)
  }))
}

fits <- lapply(specs, fit_bin, dat = d)
terms_tab <- bind_rows(lapply(names(fits), function(nm)
  cbind(model = nm, source = ifelse(nm %in% added, "added in 11", "from 10"), read_terms(fits[[nm]], d),
        year_re_edf = summary(fits[[nm]])$s.table["s(year_f)", "edf"], AIC = AIC(fits[[nm]]))))
cat("\n---- Every smooth: EDF, p, fold (AIC is not the headline with the year effect in; see 10) ----\n")
print(as.data.frame(terms_tab %>% mutate(across(c(edf, p, fold, year_re_edf, AIC), ~ signif(.x, 3)))))


## ===========================================================================
## 2. Dropping years
## ===========================================================================

drop_fit <- function(nm, years_out) {
  dd <- d %>% filter(!year %in% years_out) %>% mutate(year_f = droplevels(year_f))
  read_terms(fit_bin(specs[[nm]], dd), dd)
}

drop_all <- bind_rows(lapply(names(specs), function(nm) {
  cat("drop-year refits:", nm, "\n")
  bind_rows(lapply(unique(d$year), function(yr) cbind(model = nm, dropped = yr, drop_fit(nm, yr))))
}))
drop_tab <- drop_all %>% group_by(model, term) %>%
  summarise(n_years = n(), p_median = median(p), p_max = max(p), year_p_max = dropped[which.max(p)],
            n_p_below_05 = sum(p < 0.05), n_shrunk_out = sum(edf < 0.5),
            fold_min = min(fold), fold_max = max(fold), .groups = "drop") %>%
  left_join(terms_tab %>% select(model, term, edf_all = edf, p_all = p, fold_all = fold), by = c("model", "term")) %>%
  mutate(model = factor(model, levels = names(specs))) %>% arrange(model, term) %>%
  select(model, term, edf_all, p_all, fold_all, p_median, p_max, year_p_max, n_p_below_05, n_shrunk_out, n_years, fold_min, fold_max)
cat("\n---- Each year left out in turn: is each term still there? ----\n")
print(as.data.frame(drop_tab), digits = 3)

joint_sets <- list("2012 + 2013" = c(2012, 2013), "2012 + 2013 + 2015" = c(2012, 2013, 2015))
joint_tab <- bind_rows(lapply(names(joint_sets), function(js)
  bind_rows(lapply(names(specs), function(nm) cbind(model = nm, dropped = js, drop_fit(nm, joint_sets[[js]])))))) %>%
  left_join(terms_tab %>% select(model, term, edf_all = edf, p_all = p, fold_all = fold), by = c("model", "term")) %>%
  select(model, term, dropped, edf_all, p_all, fold_all, edf, p, fold, dir)
cat("\n---- Joint drops: the years that carry the annual curves ----\n")
print(as.data.frame(joint_tab %>% filter(term %in% c("ret_GMB", "accum_yr_WSS", "conn_yr_WSS"))), digits = 3)


## ===========================================================================
## 3. Residual autocorrelation
## ===========================================================================

acf_tab <- bind_rows(lapply(names(fits), function(nm) {
  r <- d %>% mutate(res = residuals(fits[[nm]], type = "deviance"))
  ## within a season: this fortnight's residual against the previous fortnight's
  pairs <- r %>% inner_join(r %>% transmute(year, bin = bin + 1, res_prev = res), by = c("year", "bin"))
  ct    <- cor.test(pairs$res, pairs$res_prev)
  ## between years: the year's mean residual, and the fitted year effect
  yr    <- r %>% group_by(year) %>% summarise(res = mean(res), .groups = "drop") %>% arrange(year)
  stopifnot(all(diff(yr$year) == 1))
  re    <- coef(fits[[nm]])[grep("s(year_f)", names(coef(fits[[nm]])), fixed = TRUE)]
  data.frame(model = nm, n_bin_pairs = nrow(pairs), within_season_r1 = unname(ct$estimate), within_season_p = ct$p.value,
             year_mean_resid_r1 = acf(yr$res, lag.max = 1, plot = FALSE)$acf[2],
             year_effect_r1 = acf(re, lag.max = 1, plot = FALSE)$acf[2],
             year_effect_sd = sd(re), row.names = NULL)
}))
cat("\n---- Residual autocorrelation: within a season (lag 1 fortnight) and between years ----\n")
print(acf_tab, digits = 2)


## ===========================================================================
## 4. Write tables and figures
## ===========================================================================

write.csv(terms_tab, file.path(out_summ, "11_perbin_terms.csv"),        row.names = FALSE)
write.csv(drop_tab,  file.path(out_summ, "11_perbin_drop_year.csv"),    row.names = FALSE)
write.csv(joint_tab, file.path(out_summ, "11_perbin_drop_joint.csv"),   row.names = FALSE)
write.csv(acf_tab,   file.path(out_summ, "11_perbin_residual_acf.csv"), row.names = FALSE)

## 4a. The three curves in question, each from the simplest model holding it:
## SPUE multiplier relative to the term's average contribution, with 95% band.
## Rug: the bins (connectivity and accumulation have one value per year).
curve_of <- function(nm, var, label) {
  fit <- fits[[nm]]
  nd  <- d[rep(1, 200), ]
  nd[[var]] <- seq(min(d[[var]]), max(d[[var]]), length.out = 200)
  pr  <- predict(fit, newdata = nd, type = "terms", terms = paste0("s(", var, ")"), se.fit = TRUE)
  st  <- summary(fit)$s.table[paste0("s(", var, ")"), ]
  data.frame(panel = sprintf("%s\n%s: edf %.2f, p %.3f", label, nm, st[["edf"]], st[["p-value"]]),
             x = nd[[var]], fit = exp(pr$fit[, 1]),
             lo = exp(pr$fit[, 1] - 1.96 * pr$se.fit[, 1]), hi = exp(pr$fit[, 1] + 1.96 * pr$se.fit[, 1]))
}
curve_specs <- list(c("m_conn_WSS", "conn_yr_WSS", "WSS connectivity"),
                    c("m_accum_WSS", "accum_yr_WSS", "WSS accumulation"),
                    c("m_local_re", "ret_GMB", "Retention (fortnight)"),
                    c("m_accum_WSS_ret", "ret_GMB", "Retention, with WSS accumulation"))
curves <- bind_rows(lapply(curve_specs, function(cs) curve_of(cs[1], cs[2], cs[3])))
curves$panel <- factor(curves$panel, levels = unique(curves$panel))
rugs <- bind_rows(lapply(seq_along(curve_specs), function(i)
  data.frame(panel = levels(curves$panel)[i], x = d[[curve_specs[[i]][2]]])))
rugs$panel <- factor(rugs$panel, levels = levels(curves$panel))

p_curves <- ggplot(curves, aes(x)) +
  geom_hline(yintercept = 1, colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(aes(y = fit)) +
  geom_rug(data = rugs, aes(x), sides = "b", colour = "grey30", alpha = 0.5) +
  scale_y_log10() +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  labs(title = "2-week analysis: the fitted curves",
       subtitle = sprintf("GoM3 bins %d-%d (n = %d), year random effect in every model. SPUE multiplier relative to the term's average, 95%% band (log axis).\nA flat line at 1 = the term was shrunk out. Ticks: the bins.", min(d$year), max(d$year), nrow(d)),
       x = "indicator (original units)", y = "SPUE multiplier") +
  theme_r
ggsave(file.path(out_plots, "11_perbin_curves.png"), p_curves, width = 11, height = 8, dpi = 150)

## 4b. p of the terms in question with each year left out.
keep <- data.frame(model = c("m_conn_WSS", "m_accum_WSS", "m_snap_WSS", "m_local_re", "m_accum_WSS_ret", "m_accum_WSS_ret"),
                   term  = c("conn_yr_WSS", "accum_yr_WSS", "conn_yr_WSS", "ret_GMB", "ret_GMB", "accum_yr_WSS"))
drop_plot <- drop_all %>% inner_join(keep, by = c("model", "term")) %>%
  left_join(terms_tab %>% select(model, term, p_all = p), by = c("model", "term")) %>%
  mutate(panel = factor(paste0(model, "\n", term), levels = paste0(keep$model, "\n", keep$term)))
p_drop <- ggplot(drop_plot, aes(dropped, p)) +
  geom_hline(yintercept = 0.05, linetype = 2, colour = "firebrick") +
  geom_hline(aes(yintercept = p_all), colour = "grey50") +
  geom_point(size = 1.5) +
  geom_text(data = drop_plot %>% group_by(panel) %>% slice_max(p, n = 2, with_ties = FALSE), aes(label = dropped),
            size = 2.8, vjust = -0.7, colour = "grey25") +
  scale_y_sqrt(breaks = c(0.01, 0.05, 0.1, 0.25, 0.5, 1), limits = c(0, 1.1)) +
  facet_wrap(~ panel, ncol = 3) +
  labs(title = "2-week analysis: does each term survive leaving a year out?",
       subtitle = "p-value of the term with all bins of the year on the x-axis left out. Grey line: all years. Dashed: 0.05.\nLabelled: the two years whose removal weakens the term most.",
       x = "year left out", y = "p (square-root axis)") +
  theme_r
ggsave(file.path(out_plots, "11_perbin_drop_year.png"), p_drop, width = 11, height = 7.5, dpi = 150)

cat("\nwrote 11_perbin_ tables to", out_summ, "and figures to", out_plots, "\n")
