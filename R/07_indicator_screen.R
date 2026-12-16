## 07_indicator_screen.R  (step 7 of 12 -- Layer A)
##
## Each indicator on its own: is it worth anything as a predictor of annual
## right whale use of Grand Manan Basin? A supporting check; the hypothesis
## test is the model comparison in 08.
##
## One model per indicator:
##     log(E[annual SPUE]) = a + s(z(indicator), k = 4)
## Tweedie GAM, log link, method = "ML". z() = the indicator rescaled to mean
## 0, SD 1 over its main-fit years (below). s(., k = 4) is a smooth curve with
## at most 3 effective degrees of freedom (edf). A straight line is not
## penalised, so edf = 1 means the data support no curvature and the fit is a
## straight line (on the log scale); edf between 1 and 3 means a curve.
##
## Why a smooth: a prey response is expected to have a threshold or a plateau,
## which a straight line on the log scale cannot show. The smooth lets the data
## choose. For comparison, each indicator is also fitted as a straight line,
## and that result is kept in the table beside the smooth (fold_linear,
## p_linear, loyo_skill_linear, dAICc_vs_linear).
##
## The 18 indicators: SST, GMB biomass and retention at the basin;
## connectivity, DFO biomass, chlorophyll and accumulation (biomass x
## connectivity) for the upstream sources; the two CPR indices and the two CPR
## accumulations. All screened by the same code, in one table, with one Holm
## correction.
##
## Decision rule. Rules 3-5 use the curve's NET DIRECTION: fold_ends = fitted
## SPUE at the indicator's highest value
## divided by fitted SPUE at its lowest value. Above 1 = SPUE is higher at the
## top of the range than at the bottom. An indicator counts as useful only if
## all five hold:
##   1  p < 0.05 after Holm adjustment across the 18 (p = the test that the
##      curve is flat)
##   2  leave-one-year-out skill > 0
##   3  the same net direction with a linear year term added
##   4  no single dropped year reverses the net direction
##   5  a sensible net direction (supply, biomass, CPR, chlorophyll and
##      retention expected to raise SPUE; SST has no expected direction)
## For a straight line the net direction is simply the side of 1 its
## fold-change is on.
## A curve can rise and then fall with the net direction still up, so the
## shape is reported beside the rules (from the slope of the curve and its 95%
## interval, gratia::derivatives): flat / rising, straight / rising, curved /
## falling / rising then falling; and the threshold, the lowest value where
## the curve is demonstrably rising.
##
## MAIN FIT -- which years. Each indicator is fitted on
## every year where it is one consistent series:
##   FVCOM-based indicators (retention, connectivity, accumulation, CPR
##     accumulation): GoM3 years only (annual_gom3.csv, 1987-2016). GoM3 and
##     GoM4 are not on one scale (06, section 5a). The GoM3 fit is then
##     projected onto 2017-2020 (GoM4 values) and compared with observed SPUE;
##     proj_n_outside counts the 2017-2020 values outside the GoM3 range.
##   All other indicators (SST, GMB biomass, DFO biomass, chlorophyll, CPR
##     index): every year with a value, 1987-2020 (annual_pooled.csv), no era
##     term.
##
## The era check on the selected models is in 08 (section 6), and the
## comparison of indicators on matched years is Tier 1 of 08.
##
## About 100 small model fits per indicator (mostly leave-one-year-out); a
## minute or two.
##
## Reads   data/narw/prepared/annual_{gom3, gom4, pooled}.csv
## Writes  summaries/narw/07_screen.csv
##         plots/narw/07_screen_smooths.png

## Folders: the main run reads and writes data/narw/prepared/, summaries/narw/ and
## plots/narw/; a sensitivity run uses a <RUN_TAG>/ subfolder of each (00_settings.R).

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)
library(gratia)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RUN_TAG and the run's folders (run_prep, out_summ, out_plots)

SMOOTH_K <- 4               # basis dimension of the smooth (at most 3 edf)

theme_r <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))


## ===========================================================================
## 1. Read and rescale
## ===========================================================================

gom3   <- read.csv(file.path(run_prep, "annual_gom3.csv"),   stringsAsFactors = FALSE)
pooled <- read.csv(file.path(run_prep, "annual_pooled.csv"), stringsAsFactors = FALSE)
gom4   <- read.csv(file.path(run_prep, "annual_gom4.csv"),   stringsAsFactors = FALSE) %>% filter(year >= 2017)

indicators <- c("SST_GMB", "bio_GMB", "ret_GMB",
                "conn_yr_WSS",  "conn_yr_JB",  "conn_yr_Browns",
                "bio_yr_WSS",   "bio_yr_JB",   "bio_yr_Browns",
                "cpr_cfin_WSS", "cpr_energy_WSS",
                "chl_yr_WSS",   "chl_yr_Browns",
                "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
                "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")

## FVCOM-based indicators are fitted on GoM3 years, the rest on all years.
fvcom <- setNames(indicators %in% c("ret_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
                                    "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
                                    "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS"), indicators)

gom3$yr   <- (gom3$year   - 2000) / 10       # linear year term, per decade
pooled$yr <- (pooled$year - 2000) / 10

fit_tw <- function(fm, dat) gam(fm, family = tw(), data = dat, method = "ML")
aicc   <- function(fit, n) { k <- attr(logLik(fit), "df"); AIC(fit) + 2 * k * (k + 1) / (n - k - 1) }
fm_s   <- as.formula(sprintf("spue ~ s(x, k = %d)", SMOOTH_K))
fm_sy  <- as.formula(sprintf("spue ~ s(x, k = %d) + yr", SMOOTH_K))

## Net direction of a fitted curve: fitted SPUE at the highest relative to the
## lowest value of the indicator in dd (the year term, where present, held fixed).
fold_ends <- function(fit, dd) {
  pr <- predict(fit, newdata = data.frame(x = range(dd$x), yr = 0), type = "link")
  unname(exp(pr[2] - pr[1]))
}


## ===========================================================================
## 2. Each indicator on its main-fit rows
## ===========================================================================

screen_rows <- list(); curve_rows <- list(); point_rows <- list()

for (ind in indicators) {
  cat("screen:", ind, if (fvcom[[ind]]) "(GoM3 years)" else "(all years)", "\n")
  main_tab <- if (fvcom[[ind]]) gom3 else pooled
  d    <- main_tab[!is.na(main_tab[[ind]]), ]
  mu   <- mean(d[[ind]]); sdv <- sd(d[[ind]])
  d$x  <- (d[[ind]] - mu) / sdv
  n    <- nrow(d)

  fit   <- fit_tw(fm_s, d)
  fit0  <- fit_tw(spue ~ 1, d)
  fit_l <- fit_tw(spue ~ x, d)
  fit_y <- fit_tw(fm_sy, d)
  st    <- summary(fit)$s.table[1, ]
  st_y  <- summary(fit_y)$s.table[1, ]
  pt_l  <- summary(fit_l)$p.table["x", ]

  ## Leave-one-year-out: skill of the smooth and of the line, and the smooth's
  ## p-value with each year left out.
  pred_s <- pred_l <- pred_0 <- p_drop <- fe_drop <- rep(NA_real_, n)
  for (k in seq_len(n)) {
    f_k <- suppressWarnings(fit_tw(fm_s, d[-k, ]))
    pred_s[k] <- as.numeric(predict(f_k, newdata = d[k, ], type = "response"))
    pred_l[k] <- as.numeric(predict(fit_tw(spue ~ x, d[-k, ]), newdata = d[k, ], type = "response"))
    pred_0[k] <- as.numeric(predict(fit_tw(spue ~ 1, d[-k, ]), newdata = d[k, ], type = "response"))
    p_drop[k] <- summary(f_k)$s.table[1, "p-value"]
    fe_drop[k] <- fold_ends(f_k, d[-k, ])
  }
  fe      <- fold_ends(fit, d)
  flipped <- which((fe_drop > 1) != (fe > 1))          # dropped years that reverse the net direction

  ## FVCOM-based indicators: the GoM3 fit projected onto 2017-2020 (GoM4 values).
  proj <- c(n = NA_real_, obs = NA_real_, pred = NA_real_, outside = NA_real_)
  if (fvcom[[ind]]) {
    g4 <- gom4[!is.na(gom4[[ind]]), ]
    g4$x <- (g4[[ind]] - mu) / sdv
    proj <- c(n = nrow(g4), obs = mean(g4$spue),
              pred = mean(as.numeric(predict(fit, newdata = g4, type = "response"))),
              outside = sum(g4$x < min(d$x) | g4$x > max(d$x)))
  }
  sq_null <- sum((log1p(d$spue) - log1p(pred_0))^2)

  ## Shape, from the slope of the smooth and its 95% pointwise interval.
  dv <- derivatives(fit, select = "s(x)", order = 1, n = 200, interval = "confidence", level = 0.95)
  up <- which(dv$.lower_ci > 0)
  share_up <- mean(dv$.lower_ci > 0); share_down <- mean(dv$.upper_ci < 0)
  x_thr <- if (length(up) == 0) NA_real_ else dv$x[min(up)]

  screen_rows[[ind]] <- data.frame(
    indicator = ind, main_fit = if (fvcom[[ind]]) "GoM3 years" else "all years",
    n_years = n, first_year = min(d$year), last_year = max(d$year),
    edf = st[["edf"]], p = st[["p-value"]],
    dAICc_vs_null = aicc(fit, n) - aicc(fit0, n),
    dAICc_vs_linear = aicc(fit, n) - aicc(fit_l, n),      # < 0: the curve beats the straight line
    loyo_skill = 1 - sum((log1p(d$spue) - log1p(pred_s))^2) / sq_null,
    loyo_skill_linear = 1 - sum((log1p(d$spue) - log1p(pred_l))^2) / sq_null,
    shape = if (share_up == 0 && share_down == 0) "flat (no demonstrable slope)" else
            if (share_down == 0 && st[["edf"]] < 1.05) "rising, straight" else
            if (share_down == 0) "rising, curved" else
            if (share_up == 0) "falling" else "rising then falling",
    share_rising = share_up, share_falling = share_down,
    threshold = x_thr * sdv + mu, at_range_min = !is.na(x_thr) && min(up) == 1,
    fold_ends = fe,                                          # net direction: > 1 = up
    edf_yr = st_y[["edf"]], p_yr = st_y[["p-value"]], fold_ends_yr = fold_ends(fit_y, d),
    fold_ends_drop_min = min(fe_drop), fold_ends_drop_max = max(fe_drop),
    n_drop_reverse = length(flipped), drop_reverse_years = paste(d$year[flipped], collapse = " "),
    p_drop_max = max(p_drop), p_drop_max_year = d$year[which.max(p_drop)],
    proj_n_years = proj[["n"]], proj_obs_mean = proj[["obs"]], proj_pred_mean = proj[["pred"]],
    proj_n_outside = proj[["outside"]],
    fold_linear = exp(pt_l[[1]]), p_linear = pt_l[[4]],
    tweedie_p = fit$family$getTheta(TRUE), row.names = NULL)

  nd <- data.frame(x = seq(min(d$x), max(d$x), length.out = 200))
  pr <- predict(fit, newdata = nd, type = "link", se.fit = TRUE)
  curve_rows[[ind]] <- data.frame(indicator = ind, x = nd$x * sdv + mu, fit = exp(pr$fit),
                                  lo = exp(pr$fit - 1.96 * pr$se.fit), hi = exp(pr$fit + 1.96 * pr$se.fit))
  point_rows[[ind]] <- data.frame(indicator = ind, x = d[[ind]], spue = d$spue, year = d$year)
}

screen <- bind_rows(screen_rows) %>%
  mutate(p_holm = p.adjust(p, method = "holm"),      # rule 1, across all 18
         r1 = p_holm < 0.05,
         r2 = loyo_skill > 0,
         r3 = (fold_ends_yr > 1) == (fold_ends > 1),       # same net direction with a year term
         r4 = n_drop_reverse == 0,                        # no dropped year reverses it
         r5 = indicator == "SST_GMB" | fold_ends > 1,     # sensible direction (SST: none expected)
         passes = r1 & r2 & r3 & r4 & r5)

cat("\n---- Screen, each indicator alone as a smooth (sorted by cross-validated skill); Holm over", nrow(screen), "----\n")
print(as.data.frame(screen %>% arrange(desc(loyo_skill)) %>%
  select(indicator, n_years, edf, p, p_holm, dAICc_vs_null, dAICc_vs_linear, loyo_skill, loyo_skill_linear, r1, r2, r3, r4, r5, passes)), digits = 2)
cat("\n---- Net direction (rules 3-5) and shape ----\n")
print(as.data.frame(screen %>% arrange(p) %>%
  select(indicator, shape, fold_ends, fold_ends_yr, fold_ends_drop_min, fold_ends_drop_max, drop_reverse_years, threshold, at_range_min, p_yr, p_drop_max, p_drop_max_year)), digits = 2)
cat("\n---- The straight-line fit of the same indicator, and the projection onto 2017-2020 (FVCOM-based) ----\n")
print(as.data.frame(screen %>% select(indicator, fold_linear, p_linear, proj_n_years, proj_obs_mean, proj_pred_mean, proj_n_outside)), digits = 3)
cat("\nIndicators curved (edf > 1.05):", paste(screen$indicator[screen$edf > 1.05], collapse = ", "), "\n")
cat("Indicators passing all five rules:",
    ifelse(any(screen$passes), paste(screen$indicator[screen$passes], collapse = ", "), "none"), "\n")
cat("Failing only rule 1 (Holm):",
    paste(screen$indicator[!screen$r1 & screen$r2 & screen$r3 & screen$r4 & screen$r5], collapse = ", "), "\n")


## ===========================================================================
## 3. Table and figure
## ===========================================================================

write.csv(screen, file.path(out_summ, "07_screen.csv"), row.names = FALSE)

panel_of <- setNames(sprintf("%s  (%d-%d)\nedf %.2f, Holm p %.2f, skill %.2f", screen$indicator, screen$first_year,
                             screen$last_year, screen$edf, screen$p_holm, screen$loyo_skill), screen$indicator)
panel_lv <- unname(panel_of[indicators])
curves <- bind_rows(curve_rows) %>% mutate(panel = factor(panel_of[indicator], levels = panel_lv))
pts    <- bind_rows(point_rows) %>% mutate(panel = factor(panel_of[indicator], levels = panel_lv),
                                           years = ifelse(year >= 2017, "2017-2020", "to 2016"))
vl     <- screen %>% filter(!is.na(threshold), !at_range_min) %>%
  mutate(panel = factor(panel_of[indicator], levels = panel_lv))

p_scr <- ggplot(curves, aes(x)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(aes(y = fit)) +
  geom_point(data = pts, aes(y = spue, colour = years), size = 1.2) +
  geom_vline(data = vl, aes(xintercept = threshold), linetype = 2, colour = "firebrick") +
  scale_colour_manual(values = c("to 2016" = "grey25", "2017-2020" = "#eb6834"), name = NULL) +
  facet_wrap(~ panel, scales = "free_x", ncol = 6) +
  coord_cartesian(ylim = c(0, max(pts$spue) * 1.3)) +
  labs(title = "Layer A: each indicator on its own, as a smooth (k = 4)",
       subtitle = paste0("Line and band: fitted SPUE and 95% interval on the indicator's main-fit years (GoM3 years for FVCOM-based terms, all years otherwise). ",
                         "Points: years.\nedf 1 = a straight line (log scale). Skill = leave-one-year-out. Dashed: threshold (lowest value where the curve is ",
                         "demonstrably rising), where one lies inside the data."),
       x = "indicator (original units)", y = "SPUE") +
  theme_r + theme(axis.text.x = element_text(size = 7), legend.position = "bottom")
ggsave(file.path(out_plots, "07_screen_smooths.png"), p_scr, width = 16, height = 9.5, dpi = 150)

cat("\nwrote 07_screen.csv to", out_summ, "and 07_screen_smooths.png to", out_plots, "\n")
