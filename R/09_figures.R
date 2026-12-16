## 09_figures.R  (step 9 of 12)
##
## Slide- and paper-ready figures from the annual analysis (16:9, white
## background), drawn from the model comparison (08).
##
##   09_surface_connectivity.png     annual SPUE and WSS / Browns connectivity
##                                   through time, plus SPUE against each
##                                   connectivity with its fitted smooth
##   09_wss_accumulation.png         the same layout for WSS accumulation, the
##                                   Tier 1 leader (1999-2016)
##   09_effect_sizes.png             SPUE multiplier across the observed range
##                                   for the terms of the selected models
##   09_model_comparison.png         Layer B: Tier 2 model comparison
##   09_model_comparison_tier1.png   Layer B: Tier 1 model comparison
##
## Every fitted curve is a smooth, s(x, k = 4). Each indicator on its own is
## shown by the panel of fitted curves written by 07 (07_screen_smooths.png).
##
## Colour: blue = what the figure highlights (fitted years / models containing
## WSS or Browns connectivity / terms with p < 0.05); orange = 2017-2020 (GoM4
## era); grey = everything else. Blue and orange are a colour-blind-safe pair.
## Colour is never the only cue: highlighted marks are also labelled or
## explained in the subtitle.
##
## Reads   data/narw/prepared/annual_{gom3, gom4}.csv
##         summaries/narw/08_tier1_aicc_table.csv, 08_tier1_adds_to_connWSS.csv,
##         08_tier2_aicc_table.csv, 08_effect_sizes.csv
## Writes  plots/narw/09_{surface_connectivity, wss_accumulation,
##         effect_sizes, model_comparison, model_comparison_tier1}.png

## Folders: the main run reads and writes data/narw/prepared/, summaries/narw/ and
## plots/narw/; a sensitivity run uses a <RUN_TAG>/ subfolder of each (00_settings.R).

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)
library(patchwork)

if (!file.exists("gmb-narw-foraging.Rproj")) {
  stop("Working directory is ", getwd(), " -- open gmb-narw-foraging.Rproj ",
       "(or setwd to the repo root) and re-run.")
}

source("R/00_settings.R")   # RUN_TAG and the run's folders (run_prep, out_summ, out_plots)

col_blue <- "#2a78d6"; col_orange <- "#eb6834"; col_grey <- "#898781"
col_ink  <- "#0b0b0b"; col_ink2   <- "#52514e"; col_grid <- "#e1e0d9"

theme_slide <- theme_minimal(base_size = 15) +
  theme(text = element_text(colour = col_ink),
        axis.text = element_text(colour = col_ink2),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = col_grid, linewidth = 0.3),
        strip.text = element_text(face = "bold", hjust = 0, colour = col_ink),
        plot.title = element_text(face = "bold", size = 18),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.subtitle = element_text(colour = col_ink2, size = 13),
        plot.caption  = element_text(colour = col_ink2, size = 11, hjust = 0),
        legend.position = "bottom",
        plot.background = element_rect(fill = "white", colour = NA))

gom3 <- read.csv(file.path(run_prep, "annual_gom3.csv"), stringsAsFactors = FALSE)
gom4 <- read.csv(file.path(run_prep, "annual_gom4.csv"), stringsAsFactors = FALSE) %>% filter(year >= 2017)

## A readable name for the retention measure in use.
ret_metric <- unique(gom3$ret_metric)
ret_label  <- c(occ150_28  = "Retention (share in basin after 28 days)",
                frac150_28 = "Retention (share never leaving basin, 28 days)")[[ret_metric]]


## ===========================================================================
## 1. Figure 1 -- surface connectivity (WSS and Browns) and annual whale use
## ===========================================================================
## Left: SPUE and the two surface connectivities through time, as stacked
## panels on their own y-axes (never two y-axes on one plot). Right: SPUE
## against each connectivity, with the curve fitted on the GoM3 years.
## 2017-2020 use GoM4 connectivity, which is not on the GoM3 scale (06: the
## 2016 overlap check), so those points are shown, not fitted.
##
## Why both sources: over 1987-2016 (Tier 2) Browns alone is
## the best model and WSS alone is within 2 AICc of it -- the two cannot be told
## apart. Over 1999-2016 (Tier 1) and in the 2-week fits, WSS is ahead. Both
## come from the same 15 m backward runs and rise and fall together.

src_lab <- c(WSS = "Western Scotian Shelf (WSS), Apr-May releases", Browns = "Browns Bank, May releases")

yr <- bind_rows(gom3 %>% transmute(year, spue, WSS = conn_yr_WSS, Browns = conn_yr_Browns, group = "1987-2016 (GoM3, fitted)"),
                gom4 %>% transmute(year, spue, WSS = conn_yr_WSS, Browns = conn_yr_Browns, group = "2017-2020 (GoM4 era, not fitted)")) %>%
  mutate(group = factor(group, levels = c("1987-2016 (GoM3, fitted)", "2017-2020 (GoM4 era, not fitted)")))
group_cols <- c("1987-2016 (GoM3, fitted)" = col_blue, "2017-2020 (GoM4 era, not fitted)" = col_orange)

## Long form for the scatter panels: one row per year x source.
yr_long <- yr %>%
  pivot_longer(c(WSS, Browns), names_to = "src", values_to = "conn") %>%
  mutate(source = factor(src_lab[src], levels = src_lab))

## The fitted curves: the single-predictor smooth that 07 and 08 fit, on raw
## connectivity so the x-axis reads in real units (the curve is identical).
## One fit per source. edf 1 = the smooth stayed a straight line (log scale).
grid_pieces <- list(); fold_rows <- list()
for (s in names(src_lab)) {
  fit_dat <- yr_long %>% filter(src == s, group == "1987-2016 (GoM3, fitted)")
  fit_s   <- gam(spue ~ s(conn, k = 4), family = tw(), data = fit_dat, method = "ML")
  g       <- data.frame(conn = seq(min(fit_dat$conn), max(fit_dat$conn), length.out = 200))
  pr      <- predict(fit_s, newdata = g, se.fit = TRUE)     # log (link) scale
  grid_pieces[[s]] <- g %>% mutate(source = src_lab[[s]], fit = exp(pr$fit),
                                   lo = exp(pr$fit - 1.96 * pr$se.fit), hi = exp(pr$fit + 1.96 * pr$se.fit))
  ## No single fold-change for a smooth: edf, p, and the fitted SPUE at the
  ## highest relative to the lowest connectivity year.
  fold_rows[[s]] <- data.frame(source = s, edf = summary(fit_s)$s.table[1, "edf"],
                               p = summary(fit_s)$s.table[1, "p-value"],
                               fold_range = exp(pr$fit[200] - pr$fit[1]), row.names = NULL)
}
grid_c   <- bind_rows(grid_pieces) %>% mutate(source = factor(source, levels = src_lab))
fold_tab <- bind_rows(fold_rows)
cat("surface connectivity smooths: edf, p, and fitted SPUE at the highest relative to the lowest year:\n"); print(fold_tab, digits = 3)

## How closely the two move together, and how far apart their single-source
## models are on 1987-2016 (Tier 2 table from 08).
rho_wb  <- cor(gom3$conn_yr_WSS, gom3$conn_yr_Browns, method = "spearman")
t2_tab  <- read.csv(file.path(out_summ, "08_tier2_aicc_table.csv"), stringsAsFactors = FALSE)
d_wb    <- abs(t2_tab$AICc[t2_tab$label == "conn_yr_WSS"] - t2_tab$AICc[t2_tab$label == "conn_yr_Browns"])
cat("WSS vs Browns connectivity: Spearman", round(rho_wb, 2), "| single-source models", round(d_wb, 2), "AICc apart\n")

ts <- bind_rows(yr %>% transmute(year, group, measure = "Right whale SPUE (annual)", value = spue),
                yr %>% transmute(year, group, measure = "WSS connectivity",          value = WSS),
                yr %>% transmute(year, group, measure = "Browns connectivity",       value = Browns)) %>%
  mutate(measure = factor(measure, levels = c("Right whale SPUE (annual)", "WSS connectivity", "Browns connectivity")))

p_ts <- ggplot(ts, aes(year, value)) +
  annotate("rect", xmin = 2008, xmax = 2012, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_line(colour = col_grey, linewidth = 0.4) +
  geom_point(aes(colour = group), size = 2.2) +
  facet_wrap(~ measure, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = group_cols, name = NULL) +
  guides(colour = "none") +                    # one shared legend, from the right panels
  labs(x = NULL, y = NULL, caption = "Grey band: 2008-2012, the Gulf of Maine regime shift window in the literature.") +
  theme_slide

## Selective labels. vjust places a label above (< 0) or below (> 1) its point,
## which keeps the offset the same on every panel; dx moves it sideways (data
## units) where neighbouring years would collide.
##   WSS:    2010 (high connectivity, few whales -- the largest miss), the two
##           lowest-connectivity years 2012-2013, and 2017-2020.
##   Browns: 2005 (near-zero connectivity, many whales), 2010, and 2017-2020.
lab_pos <- bind_rows(
  data.frame(src = "WSS", year = c(2010, 2012, 2013, 2017, 2018, 2019, 2020),
             hjust = c(0.5,  0.5,  0.5,  0,     1,      1,      0.5),
             vjust = c(-0.9, -0.9, -0.9, -0.6,  -0.6,   -0.6,   -0.9),
             dx    = c(0,    0,    0,    0.012, -0.012, -0.012, 0)),
  data.frame(src = "Browns", year = c(2005, 2010, 2017, 2018, 2019, 2020),
             hjust = c(0,     0.5,  0,     0.5,  1,      0.5),
             vjust = c(0.5,   -0.9, -0.6,  -0.9, -0.6,   -0.9),
             dx    = c(0.008, 0,    0.006, 0,    -0.006, 0)))
lab_dat <- yr_long %>% inner_join(lab_pos, by = c("src", "year"))

p_sc <- ggplot(yr_long, aes(conn, spue)) +
  geom_ribbon(data = grid_c, aes(conn, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = col_blue, alpha = 0.15) +
  geom_line(data = grid_c, aes(conn, fit), inherit.aes = FALSE, colour = col_blue, linewidth = 0.9) +
  geom_point(aes(colour = group), size = 2.4) +
  geom_text(data = lab_dat, aes(x = conn + dx, y = spue, label = year, hjust = hjust, vjust = vjust),
            colour = col_ink2, size = 3.4) +
  facet_wrap(~ source, ncol = 1, scales = "free_x") +
  scale_colour_manual(values = group_cols, name = NULL) +
  labs(x = "connectivity (fraction of particles from the source)", y = "Right whale SPUE") +
  theme_slide

fold_w <- fold_tab[fold_tab$source == "WSS", ]; fold_b <- fold_tab[fold_tab$source == "Browns", ]
p_fig1 <- (p_ts | p_sc) +
  plot_layout(widths = c(1.1, 1), guides = "collect") +
  plot_annotation(
    title    = "Right whale use and spring surface transport into Grand Manan Basin",
    subtitle = sprintf("Fitted 1987-2016 as smooths (k = 4): WSS edf %.2f, SPUE x%.1f from the lowest to the highest connectivity year; Browns edf %.2f, x%.1f (edf 1 = a straight line).\nThe two move together (Spearman %.2f), and their single-source models are %.1f AICc apart%s. 2017-2020 fall far below both curves.",
                       fold_w$edf, fold_w$fold_range, fold_b$edf, fold_b$fold_range, rho_wb, d_wb,
                       ifelse(d_wb < 2, ", so neither source is preferred", "")),
    theme = theme_slide) &
  theme(legend.position = "bottom")
ggsave(file.path(out_plots, "09_surface_connectivity.png"), p_fig1, width = 13.33, height = 7.5, dpi = 200, bg = "white")


## ===========================================================================
## 2. Figure 2 -- WSS accumulation and annual whale use (Tier 1 years)
## ===========================================================================
## The same layout as figure 1, for the variable that leads Tier 1 in the
## all-smooth comparison: WSS accumulation (accum_yr_WSS: each release day's
## DFO Calanus biomass x connectivity, averaged over the release days -- the
## biomass delivered). It exists for 1999-2016 only (biomass starts in 1999),
## so the curve is fitted on those 18 years. 2017-2020 use GoM4 connectivity
## and are shown, not fitted, as in figure 1.

acc <- bind_rows(gom3 %>% filter(!is.na(accum_yr_WSS)) %>%
                   transmute(year, spue, accum = accum_yr_WSS, group = "1999-2016 (GoM3, fitted)"),
                 gom4 %>% filter(!is.na(accum_yr_WSS)) %>%
                   transmute(year, spue, accum = accum_yr_WSS, group = "2017-2020 (GoM4 era, not fitted)")) %>%
  mutate(group = factor(group, levels = c("1999-2016 (GoM3, fitted)", "2017-2020 (GoM4 era, not fitted)")))
acc_cols <- c("1999-2016 (GoM3, fitted)" = col_blue, "2017-2020 (GoM4 era, not fitted)" = col_orange)

acc_fit_dat <- acc %>% filter(group == "1999-2016 (GoM3, fitted)")
fit_acc <- gam(spue ~ s(accum, k = 4), family = tw(), data = acc_fit_dat, method = "ML")
acc_grid <- data.frame(accum = seq(min(acc_fit_dat$accum), max(acc_fit_dat$accum), length.out = 200))
pr_acc   <- predict(fit_acc, newdata = acc_grid, se.fit = TRUE)
acc_grid <- acc_grid %>% mutate(fit = exp(pr_acc$fit), lo = exp(pr_acc$fit - 1.96 * pr_acc$se.fit),
                                hi = exp(pr_acc$fit + 1.96 * pr_acc$se.fit))
acc_edf  <- summary(fit_acc)$s.table[1, "edf"]; acc_p <- summary(fit_acc)$s.table[1, "p-value"]
acc_fold <- max(acc_grid$fit) / min(acc_grid$fit)
acc_low3 <- acc_fit_dat %>% arrange(accum) %>% head(3)          # the three lowest-accumulation years
## The same fit without those three years: does the curve rest on them?
fit_acc_drop <- gam(spue ~ s(accum, k = 4), family = tw(), method = "ML",
                    data = acc_fit_dat %>% filter(!year %in% acc_low3$year))
acc_drop_p <- summary(fit_acc_drop)$s.table[1, "p-value"]
cat(sprintf("WSS accumulation smooth: edf %.2f, p %.3f, SPUE x%.1f from the lowest to the highest point of the curve; without %s: p %.2f\n",
            acc_edf, acc_p, acc_fold, paste(sort(acc_low3$year), collapse = ", "), acc_drop_p))

acc_ts <- bind_rows(acc %>% transmute(year, group, measure = "Right whale SPUE (annual)", value = spue),
                    acc %>% transmute(year, group, measure = "WSS accumulation",          value = accum)) %>%
  mutate(measure = factor(measure, levels = c("Right whale SPUE (annual)", "WSS accumulation")))

p_acc_ts <- ggplot(acc_ts, aes(year, value)) +
  annotate("rect", xmin = 2008, xmax = 2012, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_line(colour = col_grey, linewidth = 0.4) +
  geom_point(aes(colour = group), size = 2.2) +
  facet_wrap(~ measure, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = acc_cols, name = NULL) +
  guides(colour = "none") +
  labs(x = NULL, y = NULL, caption = "Grey band: 2008-2012, the Gulf of Maine regime shift window in the literature.") +
  theme_slide

## Labels: the three lowest-accumulation years, 2010 (the largest miss in
## figure 1), the highest-accumulation year, and 2017-2020.
## Default: above the point. The years near zero SPUE crowd each other, so
## those are placed by hand (hjust / vjust as in figure 1).
acc_lab <- acc %>% filter(year %in% c(acc_low3$year, 2010, acc_fit_dat$year[which.max(acc_fit_dat$accum)]) | year >= 2017) %>%
  left_join(data.frame(year  = c(2013, 2017, 2019),
                       hjust = c(1.25, 0.5,  -0.25),
                       vjust = c(0.5,  1.9,  0.5)), by = "year") %>%
  mutate(hjust = ifelse(is.na(hjust), 0.5, hjust), vjust = ifelse(is.na(vjust), -0.9, vjust))

p_acc_sc <- ggplot(acc, aes(accum, spue)) +
  geom_ribbon(data = acc_grid, aes(accum, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = col_blue, alpha = 0.15) +
  geom_line(data = acc_grid, aes(accum, fit), inherit.aes = FALSE, colour = col_blue, linewidth = 0.9) +
  geom_point(aes(colour = group), size = 2.6) +
  geom_text(data = acc_lab, aes(label = year, hjust = hjust, vjust = vjust), colour = col_ink2, size = 3.4) +
  scale_colour_manual(values = acc_cols, name = NULL) +
  coord_cartesian(ylim = c(-35, max(acc$spue) * 1.15)) +
  labs(x = "WSS accumulation (biomass x connectivity, mean over release days)", y = "Right whale SPUE") +
  theme_slide

p_fig2 <- (p_acc_ts | p_acc_sc) +
  plot_layout(widths = c(1, 1.1), guides = "collect") +
  plot_annotation(
    title    = "Right whale use and Calanus biomass delivered from the Western Scotian Shelf",
    subtitle = sprintf("Fitted 1999-2016 as a smooth (k = 4): edf %.2f, p %.3f, SPUE x%.1f from the lowest to the highest point of the curve.\nThe rise is carried by the three lowest years (%s): without them the curve is flat (p %.2f).",
                       acc_edf, acc_p, acc_fold, paste(sort(acc_low3$year), collapse = ", "), acc_drop_p),
    theme = theme_slide) &
  theme(legend.position = "bottom")
ggsave(file.path(out_plots, "09_wss_accumulation.png"), p_fig2, width = 13.33, height = 7.5, dpi = 200, bg = "white")


## ===========================================================================
## 2b. Figure -- effect sizes of the selected models
## ===========================================================================
## One bar per term of every specification within 2 AICc of the best in its
## tier, plus WSS connectivity alone for reference. fold = the SPUE multiplier
## between the year where the term puts SPUE lowest and the year where it puts
## it highest (08, section 5b).
## Log x-axis: the folds span two orders of magnitude.

eff <- read.csv(file.path(out_summ, "08_effect_sizes.csv"), stringsAsFactors = FALSE) %>%
  filter(dAICc < 2 | model == "conn_yr_WSS") %>%
  mutate(support = factor(ifelse(p < 0.05, "p < 0.05", ifelse(p < 0.10, "p 0.05-0.10", "p > 0.10")),
                          levels = c("p < 0.05", "p 0.05-0.10", "p > 0.10")),
         tier_lab = ifelse(tier == "Tier 1", "Tier 1: 1999-2016, 18 years", "Tier 2: 1987-2016, 30 years"),
         model_lab = sprintf("%s: %s  (dAICc %.1f)", tier, model, dAICc),
         bar = paste0(model_lab, " | ", term),
         txt = sprintf("x%s  edf %.1f, p %s", ifelse(fold >= 10, sprintf("%.0f", fold), sprintf("%.1f", fold)),
                       edf, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))) %>%
  arrange(tier, dAICc, term) %>%
  mutate(bar = factor(bar, levels = rev(unique(bar))), model_lab = factor(model_lab, levels = unique(model_lab)))
eff_xmax <- max(eff$fold_hi)

p_eff <- ggplot(eff, aes(y = bar)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = col_ink2) +
  geom_segment(aes(x = 1, xend = fold, yend = bar, colour = support), linewidth = 5) +
  geom_errorbar(aes(xmin = fold_lo, xmax = fold_hi), orientation = "y", width = 0.25, colour = col_ink) +
  geom_text(aes(x = eff_xmax * 1.3, label = txt), hjust = 0, size = 3.6, colour = col_ink2) +
  scale_y_discrete(labels = function(b) sub("^.* \\| ", "", b)) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000), labels = function(b) paste0("x", b),
                expand = expansion(mult = c(0.02, 0.55))) +
  scale_colour_manual(values = c("p < 0.05" = col_blue, "p 0.05-0.10" = "#8fbbe9", "p > 0.10" = "#c9c8c2"),
                      name = "test that the curve is flat", drop = FALSE) +
  facet_grid(model_lab ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "How much does whale use change across the observed range?",
       subtitle = "SPUE multiplier between the year where the term puts SPUE lowest and the year where it puts it highest, with 95% interval (log axis).\nEvery model within 2 AICc of the best in its tier, and WSS connectivity alone for reference. Tier 1 = 1999-2016, Tier 2 = 1987-2016.",
       x = NULL, y = NULL) +
  theme_slide +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "plain", size = 11),
        panel.grid.major.y = element_blank(), panel.spacing.y = unit(4, "pt"),
        plot.subtitle = element_text(size = 11.5))
ggsave(file.path(out_plots, "09_effect_sizes.png"), p_eff, width = 13.33, height = 7.5, dpi = 200, bg = "white")
cat("effect sizes of the selected models:\n")
print(eff %>% select(tier, model, dAICc, term, edf, p, fold, fold_lo, fold_hi, year_low, year_high), digits = 3)


## ===========================================================================
## 3. Figure 3 -- model comparison (Layer B)
## ===========================================================================
## Tier 2. Shown: every model within 2 AICc of the best, the per-bin model set
## (m_local, m_JB, m_WSS, ...), and each variable on its own -- picked from the
## table, not by hand, so the best model is always on the figure. dAICc from
## the best: shaded 0-2 = as good as the best. The vertical line marks the
## model with no predictors -- anything to its right does worse than predicting
## the average year. Tier 1 goes in the caption.
##
## Colour = whether the model contains surface connectivity (WSS and/or Browns,
## the two surface sources, both from the 15 m backward runs). The Tier 2
## best is Browns, not WSS, and the two cannot be separated at 30 years, so
## colouring by WSS alone would mark the best model as "does not".

t2      <- read.csv(file.path(out_summ, "08_tier2_aicc_table.csv"),      stringsAsFactors = FALSE)
t1      <- read.csv(file.path(out_summ, "08_tier1_aicc_table.csv"),      stringsAsFactors = FALSE)
t1_adds <- read.csv(file.path(out_summ, "08_tier1_adds_to_connWSS.csv"), stringsAsFactors = FALSE)

cpr_v    <- c("cpr_cfin_WSS", "cpr_energy_WSS", "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")
t1_vars  <- c("SST_GMB", "ret_GMB", "bio_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns",
              "bio_yr_WSS", "bio_yr_JB", "bio_yr_Browns", "chl_yr_WSS", "chl_yr_Browns",
              "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns", cpr_v)
t2_vars  <- c("SST_GMB", "ret_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns", cpr_v)
t1_years <- gom3 %>% filter(if_all(all_of(t1_vars), ~ !is.na(.x))) %>% pull(year)
t2_years <- gom3 %>% filter(if_all(all_of(t2_vars), ~ !is.na(.x))) %>% pull(year)

## A plain-language name for each specification, built from its terms:
## connectivity sources first ("WSS + Browns connectivity"), then the CPR term,
## then local terms.
conn_short  <- c(conn_yr_WSS = "WSS", conn_yr_JB = "JB", conn_yr_Browns = "Browns")
cpr_short   <- c(cpr_cfin_WSS = "CPR C. fin", cpr_energy_WSS = "CPR energy",
                 cpr_accum_cfin_WSS = "CPR C. fin x WSS connectivity", cpr_accum_energy_WSS = "CPR energy x WSS connectivity")
local_short <- c(SST_GMB = "SST", ret_GMB = "retention")
t2$name <- sapply(strsplit(t2$label, " + ", fixed = TRUE), function(v) {
  if (identical(v, "(intercept only)")) return("No predictors")
  conn  <- conn_short[intersect(names(conn_short), v)]
  cpr   <- cpr_short[intersect(names(cpr_short), v)]
  local <- local_short[intersect(names(local_short), v)]
  paste(c(if (length(conn) > 0) paste(paste(conn, collapse = " + "), "connectivity"), cpr, local), collapse = " + ")
})
t2$name[t2$label == "SST_GMB + ret_GMB"] <- "SST + retention (local only)"

fig3 <- t2 %>%
  filter(dAICc < 2 | !is.na(hypothesis) | n_terms == 1) %>%
  ## CPR accumulation (CPR x WSS connectivity) contains WSS connectivity too.
  mutate(contains = ifelse(grepl("conn_yr_WSS|conn_yr_Browns|cpr_accum", label), "Contains WSS and/or Browns connectivity", "Does not"),
         name     = factor(name, levels = rev(name[order(dAICc)])))
cat("figure 3:", nrow(fig3), "of", nrow(t2), "Tier 2 models shown\n")
null_d <- t2$dAICc[t2$label == "(intercept only)"]

t1_caption <- sprintf(
  "Tier 1 (%d-%d, %d years, %d specifications including DFO biomass, chlorophyll and biomass x connectivity): best = %s; adding any variable to WSS connectivity\nscores %.1f to %.1f AICc against it (negative = better). No-predictor model %.1f AICc behind the best. Retention = %s.",
  min(t1_years), max(t1_years), length(t1_years), nrow(t1), t1$label[1],
  min(t1_adds$dAICc_vs_connWSS), max(t1_adds$dAICc_vs_connWSS),
  t1$dAICc[t1$label == "(intercept only)"], ret_metric)

## scale_y_discrete() is declared up front: the shaded band and label are drawn
## first (to sit behind the data) with numeric y positions, and without an
## explicit discrete scale ggplot would make the y-axis continuous from them.
p_fig3 <- ggplot(fig3, aes(dAICc, name, colour = contains)) +
  scale_y_discrete() +
  annotate("rect", xmin = 0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = null_d, colour = col_grey, linewidth = 0.5) +
  annotate("text", x = null_d, y = nrow(fig3) + 0.5, label = "no-predictor model",
           hjust = -0.05, vjust = 0, colour = col_ink2, size = 3.8) +
  coord_cartesian(clip = "off") +
  geom_segment(aes(x = 0, xend = dAICc, yend = name), linewidth = 0.6) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("Contains WSS and/or Browns connectivity" = col_blue, "Does not" = col_grey), name = NULL) +
  labs(title    = "Model comparison, Tier 2 -- all terms as smooths (k = 4)",
       subtitle = sprintf("Tier 2:%d-%d, %d years, %d combinations of SST, retention, the three connectivities and at most one CPR term.\ndAICc from the best model; shaded = within 2 (as good as the best).\nShown: models within 2, the per-bin set, each variable alone; full table in 08_tier2_aicc_table.csv.",
                          min(t2_years), max(t2_years), length(t2_years), nrow(t2)),
       x = "dAICc (lower = more support)", y = NULL, caption = t1_caption) +
  theme_slide
ggsave(file.path(out_plots, "09_model_comparison.png"), p_fig3, width = 13.33, height = 7.5, dpi = 200, bg = "white")


## ===========================================================================
## 3b. Figure 3b -- model comparison, Tier 1 (Layer B)
## ===========================================================================
## The Tier 1 companion to figure 3:
## 1999-2016, 18 years, all 18 variables, 339 specifications. Same layout,
## colours and reading as figure 3. Shown, picked from the table (not by hand):
##   - every model within 2 AICc of the best;
##   - each variable on its own, and the no-predictor model;
##   - the three best models with more than one variable -- these show what
##     adding a second variable to the best model does.
## Tier 1 has no per-bin model set, so that selection from figure 3 does not
## apply here.
## Colour = contains WSS and/or Browns connectivity, counting biomass x
## connectivity for those sources (DFO or CPR), as in figure 3.

## A plain name for every Tier 1 variable. Specification names join these with
## " + " in the order the 08 table lists the terms.
t1_short <- c(conn_yr_WSS = "WSS connectivity", conn_yr_JB = "JB connectivity",
              conn_yr_Browns = "Browns connectivity",
              bio_yr_WSS = "WSS biomass (DFO)", bio_yr_JB = "JB biomass (DFO)",
              bio_yr_Browns = "Browns biomass (DFO)",
              chl_yr_WSS = "WSS chlorophyll", chl_yr_Browns = "Browns chlorophyll",
              accum_yr_WSS = "WSS biomass x connectivity", accum_yr_JB = "JB biomass x connectivity",
              accum_yr_Browns = "Browns biomass x connectivity",
              cpr_short,
              SST_GMB = "SST", ret_GMB = "retention", bio_GMB = "GMB biomass (DFO)")

## Stop if the 08 table has a term with no plain name (it would print as NA).
t1_terms <- setdiff(unique(unlist(strsplit(t1$label, " + ", fixed = TRUE))), "(intercept only)")
if (length(setdiff(t1_terms, names(t1_short))) > 0) {
  stop("no plain name for Tier 1 term(s): ", paste(setdiff(t1_terms, names(t1_short)), collapse = ", "))
}

t1$name <- sapply(strsplit(t1$label, " + ", fixed = TRUE), function(v) {
  if (identical(v, "(intercept only)")) return("No predictors")
  paste(t1_short[v], collapse = " + ")
})

## The three best specifications with two or three variables.
t1_multi_best <- t1 %>% filter(n_terms > 1) %>% arrange(dAICc) %>% slice_head(n = 3) %>% pull(label)

fig3b <- t1 %>%
  filter(dAICc < 2 | n_terms <= 1 | label %in% t1_multi_best) %>%      # n_terms 0 = no predictors
  mutate(contains = ifelse(grepl("conn_yr_WSS|conn_yr_Browns|accum_yr_WSS|accum_yr_Browns|cpr_accum", label),
                           "Contains WSS and/or Browns connectivity", "Does not"),
         name     = factor(name, levels = rev(name[order(dAICc)])))
cat("figure 3b:", nrow(fig3b), "of", nrow(t1), "Tier 1 models shown\n")
null_d1 <- t1$dAICc[t1$label == "(intercept only)"]

p_fig3b <- ggplot(fig3b, aes(dAICc, name, colour = contains)) +
  scale_y_discrete() +
  annotate("rect", xmin = 0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = null_d1, colour = col_grey, linewidth = 0.5) +
  annotate("text", x = null_d1, y = nrow(fig3b) + 0.5, label = "no-predictor model",
           hjust = -0.05, vjust = 0, colour = col_ink2, size = 3.8) +
  coord_cartesian(clip = "off") +
  geom_segment(aes(x = 0, xend = dAICc, yend = name), linewidth = 0.6) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("Contains WSS and/or Browns connectivity" = col_blue, "Does not" = col_grey), name = NULL) +
  labs(title    = "Model comparison, Tier 1 -- all terms as smooths (k = 4)",
       subtitle = sprintf("Tier 1: %d-%d, %d years, %d combinations of all 18 indicators (at most 3 per model).\ndAICc from the best model; shaded = within 2 (as good as the best). Adding a variable to WSS connectivity scores %.1f to %.1f AICc against it (negative = better).\nShown: models within 2, each variable alone, the three best models with more than one variable; full table in 08_tier1_aicc_table.csv.",
                          min(t1_years), max(t1_years), length(t1_years), nrow(t1),
                          min(t1_adds$dAICc_vs_connWSS), max(t1_adds$dAICc_vs_connWSS)),
       x = "dAICc (lower = more support)", y = NULL) +
  theme_slide
ggsave(file.path(out_plots, "09_model_comparison_tier1.png"), p_fig3b, width = 13.33, height = 8, dpi = 200, bg = "white")

cat("\nwrote 09_surface_connectivity.png, 09_model_comparison.png,",
    "09_model_comparison_tier1.png to", out_plots, "\n")
