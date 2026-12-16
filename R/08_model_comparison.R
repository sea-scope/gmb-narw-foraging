## 08_model_comparison.R  (step 8 of 12 -- Layer B: the hypothesis test)
##
## Candidate model specifications compared directly by AICc on a common set of
## years. Every specification allowed by the rules is fitted, whatever Layer A
## (07) found for its variables.
##
## Every predictor enters as a low-basis smooth, s(z_x, k = 4): a prey
## response is expected to have a threshold or a plateau, which a straight line
## on the log scale cannot show. For comparison, every specification is also
## fitted in its straight-line form (a Tweedie GLM), and the tables carry both
## (AICc_linear, rank_linear, smooth_minus_linear).
##
## Two tiers, because the predictors cover different years (all GoM3: most
## specifications contain an FVCOM-based term, and AICc needs every
## specification in a tier on the same years):
##   TIER 1  1999-2016 (18 years). All 18 variables, including DFO biomass,
##           chlorophyll and accumulation, which start in 1999.
##   TIER 2  1987-2016 (30 years). SST, retention, the three connectivities and
##           the four CPR terms (the CPR covers 1987-2016).
##
## Specifications examined. The rules, all fixed before fitting:
##   R1  GMB biomass never appears with upstream supply terms (CPR included) --
##       it is the mediator on supply -> GMB stock -> whales.
##   R2  DFO accumulation (= DFO biomass x connectivity) never appears with
##       connectivity, DFO upstream biomass or chlorophyll: they are
##       alternative forms of the supply hypothesis, not additive pieces.
##   R2c CPR accumulation never appears with connectivity or chlorophyll (it
##       contains WSS connectivity), nor with DFO WSS or Browns accumulation.
##       It may appear with DFO JB accumulation and with DFO biomass.
##   R3  at most one DFO upstream biomass series per model (WSS, JB and Browns
##       biomass correlate 0.79-0.92). The CPR is exempt.
##   R5  at most one CPR term per model.
##   R4  Tier 1 only: at most 3 predictors.
##   Tier 1: all subsets of up to 3 of the 18 variables, minus the rules = 339
##           specifications. Tier 2: all subsets of its 9 variables allowed by
##           R2c and R5 = 104 specifications.
##   "Examined N models" means N distinct specifications, not the number of fits.
##
## How the tables are read (fixed before fitting):
##   - the set within 2 AICc of the best, and where the intercept-only model
##     ranks -- not only the single best model;
##   - summed AICc weight per variable (the sets are unbalanced by the rules, so
##     the number of specifications containing each variable is shown);
##   - a variable "adds to WSS connectivity" only if conn_WSS + it beats
##     conn_WSS alone by more than 2 AICc AND predicts left-out years better.
##
## What a smooth with k = 4 is. A curve with at most 3 effective degrees of
## freedom (edf). Its wiggliness is penalised, and a straight line is not
## penalised, so:
##   edf = 1    the data support no curvature; the fit is a straight line (on
##              the log scale), identical to the straight-line form
##   edf 1-3    curved; the larger, the more curved
## It is not a threshold model: it can also bend downwards (a hump).
##
## k in AICc. AICc = AIC + 2k(k+1)/(n-k-1), with
##   k = attr(logLik(fit), "df") = sum(edf2) + 1 (Tweedie scale) + 1 (Tweedie power),
## edf2 being the edf corrected for smoothing-parameter uncertainty (Wood, Pya
## & Saefken 2016), capped at the number of coefficients. For a straight-line
## model this is the coefficient count + 2. Checked on every fit. A smooth that
## stays a line (edf 1) therefore costs the same AICc as the linear term. The
## smoothness is chosen by marginal likelihood, not by AICc, so a curved fit can
## still score worse on AICc than its straight-line form
## (smooth_minus_linear > 0).
##
## Term summary. A smooth has no single fold-change per SD. Per term: edf and
## the approximate p-value from s.table (test: "the curve is flat"), with the
## straight-line fold per 1 SD and p of the same specification for reference.
##
## Shape and threshold (section 5). For each variable alone,
## gratia::derivatives() gives the slope of the smooth (log SPUE per SD) with a
## 95% pointwise interval across the observed range.
##   share_rising / share_falling  share of the range where the interval is
##                     above / below zero
##   threshold         lowest x where the slope is demonstrably positive
##   at_range_min      TRUE = rising from the lowest observed value: no flat
##                     section, so no threshold inside the data
##
## Effect sizes (section 5b): the SPUE multiplier across the fitted years, for
## each variable alone and every term of the specifications within 2 AICc.
##
## Era (section 6): fits are GoM3-only. The best specifications are projected
## onto 2017-2020 (the years where all their predictors exist) and refitted
## pooled with and without an era term. proj_n_outside counts projection years
## with a predictor outside its GoM3 range -- extrapolation. A smooth predicts
## outside its fitted range by continuing in a straight line (log scale).
##
## Reads   data/narw/prepared/annual_{gom3, gom4, pooled}.csv
## Writes  summaries/narw/08_{tier1,tier2}_{aicc_table, terms, importance,
##           adds_to_connWSS, loyo, shape_threshold}.csv,
##           08_tier1_jb_wss_supply.csv, 08_effect_sizes.csv,
##           08_best_projection_era.csv
##         plots/narw/08_specs_importance.png,
##           08_{tier1,tier2}_{smooths, derivatives}.png
##
## Labels are the plain variable names ("conn_yr_WSS + ret_GMB"): every term
## is a smooth, so s() is not repeated in the tables. With several hundred
## specifications the formulas cannot be written out by hand, so the loops
## build each one from its list of terms (reformulate).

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

SMOOTH_K <- 4               # basis dimension of every smooth (at most 3 edf each)

theme_r <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title = element_text(face = "bold"))


## ===========================================================================
## 1. Read and rescale
## ===========================================================================

gom3   <- read.csv(file.path(run_prep, "annual_gom3.csv"),   stringsAsFactors = FALSE)
gom4   <- read.csv(file.path(run_prep, "annual_gom4.csv"),   stringsAsFactors = FALSE) %>% filter(year >= 2017)
pooled <- read.csv(file.path(run_prep, "annual_pooled.csv"), stringsAsFactors = FALSE) %>%
  mutate(era = factor(era, levels = c("GoM3", "GoM4")))
cat("retention measure (ret_GMB):", unique(gom3$ret_metric), "\n")

all_vars <- c("SST_GMB", "ret_GMB", "bio_GMB",
              "conn_yr_WSS",  "conn_yr_JB",  "conn_yr_Browns",
              "bio_yr_WSS",   "bio_yr_JB",   "bio_yr_Browns",
              "cpr_cfin_WSS", "cpr_energy_WSS",
              "chl_yr_WSS",   "chl_yr_Browns",
              "accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns",
              "cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")

z_mean <- sapply(all_vars, function(v) mean(gom3[[v]], na.rm = TRUE))
z_sd   <- sapply(all_vars, function(v) sd(gom3[[v]],   na.rm = TRUE))
for (v in all_vars) {
  gom3[[paste0("z_", v)]]   <- (gom3[[v]]   - z_mean[v]) / z_sd[v]
  gom4[[paste0("z_", v)]]   <- (gom4[[v]]   - z_mean[v]) / z_sd[v]
  pooled[[paste0("z_", v)]] <- (pooled[[v]] - z_mean[v]) / z_sd[v]
}


## ===========================================================================
## 2. Functions used by both tiers
## ===========================================================================

## Formula for a specification (v = its variable names). smooth = TRUE: every
## term s(z_x, k = SMOOTH_K); FALSE: every term linear (the straight-line form). extra =
## further linear terms (used for era in section 7).
spec_formula <- function(v, smooth = TRUE, extra = NULL) {
  terms <- c(if (length(v) > 0) (if (smooth) sprintf("s(z_%s, k = %d)", v, SMOOTH_K) else paste0("z_", v)), extra)
  if (length(terms) == 0) spue ~ 1 else reformulate(terms, response = "spue")
}
spec_label <- function(v) if (length(v) == 0) "(intercept only)" else paste(v, collapse = " + ")

fit_tw <- function(fm, dat) gam(fm, family = tw(), data = dat, method = "ML")

aicc <- function(fit, n) {
  k <- attr(logLik(fit), "df")
  c(k = k, AIC = AIC(fit), AICc = AIC(fit) + 2 * k * (k + 1) / (n - k - 1))
}

## k from logLik must equal sum(edf2) + Tweedie scale + Tweedie power (edf
## capped at the coefficient count). Returns the discrepancy.
k_check <- function(fit) {
  edf_tot <- if (!is.null(fit$edf2)) sum(fit$edf2) else sum(fit$edf)
  abs(attr(logLik(fit), "df") - (min(edf_tot, length(coef(fit))) + 2))
}

## Fit every specification in both forms. Returns the AICc table (ranked on
## the smooth form) and the term table.
fit_specs <- function(specs, dat) {
  n <- nrow(dat); rows <- list(); terms <- list(); n_warn <- 0
  for (i in seq_along(specs)) {
    v     <- specs[[i]]
    fit_l <- fit_tw(spec_formula(v, FALSE), dat)
    fit_s <- if (length(v) == 0) fit_l else
      tryCatch(withCallingHandlers(fit_tw(spec_formula(v, TRUE), dat),
                                   warning = function(w) { n_warn <<- n_warn + 1; invokeRestart("muffleWarning") }),
               error = function(e) NULL)
    a_l <- aicc(fit_l, n)
    if (is.null(fit_s)) {                      # a failed fit is recorded, not fatal
      rows[[i]] <- data.frame(spec_id = i, label = spec_label(v), n_terms = length(v), k = NA, edf_smooth = NA,
                              AIC = NA, AICc = NA, tweedie_p = NA, k_linear = a_l[["k"]], AICc_linear = a_l[["AICc"]])
      next
    }
    stopifnot(k_check(fit_s) < 1e-6, k_check(fit_l) < 1e-6)
    a_s <- aicc(fit_s, n)
    rows[[i]] <- data.frame(spec_id = i, label = spec_label(v), n_terms = length(v), k = a_s[["k"]],
                            edf_smooth = if (length(v) > 0) sum(summary(fit_s)$s.table[, "edf"]) else 0,
                            AIC = a_s[["AIC"]], AICc = a_s[["AICc"]], tweedie_p = fit_s$family$getTheta(TRUE),
                            k_linear = a_l[["k"]], AICc_linear = a_l[["AICc"]])
    if (length(v) > 0) {
      st <- summary(fit_s)$s.table[paste0("s(z_", v, ")"), , drop = FALSE]
      pt <- summary(fit_l)$p.table[paste0("z_", v), , drop = FALSE]
      terms[[i]] <- data.frame(spec_id = i, label = spec_label(v), term = v,
                               edf = st[, "edf"], p = st[, "p-value"],
                               fold_linear = exp(pt[, 1]), p_linear = pt[, 4], row.names = NULL)
    }
  }
  all_rows <- bind_rows(rows)
  cat("  fits failed:", sum(is.na(all_rows$AICc)), "| fits with a warning:", n_warn,
      "| k check passed on every fit (logLik df = edf + 2)\n")
  tab <- all_rows %>% filter(!is.na(AICc)) %>% arrange(AICc) %>%
    mutate(rank = row_number(), dAICc = AICc - min(AICc),
           weight = exp(-0.5 * dAICc) / sum(exp(-0.5 * dAICc)), cum_weight = cumsum(weight),
           rank_linear = rank(AICc_linear, ties.method = "first"),
           dAICc_linear = AICc_linear - min(AICc_linear),
           smooth_minus_linear = AICc - AICc_linear)   # < 0: the smooth form is better for this specification
  list(tab = tab, terms = bind_rows(terms))
}

## Summed AICc weight per variable, smooth set and straight-line set.
importance <- function(vars, specs, tab) {
  member <- sapply(vars, function(x) sapply(specs, function(v) x %in% v))[tab$spec_id, ]
  w_lin  <- exp(-0.5 * tab$dAICc_linear) / sum(exp(-0.5 * tab$dAICc_linear))
  data.frame(variable = vars, n_specs = colSums(member),
             summed_weight = colSums(member * tab$weight),
             summed_weight_linear = colSums(member * w_lin), row.names = NULL) %>%
    arrange(desc(summed_weight))
}

## Does anything add to WSS connectivity? (< -2 = it earns its place by AICc)
adds_to_conn <- function(specs, tab) {
  base <- tab$AICc[tab$label == "conn_yr_WSS"]
  tab %>%
    filter(n_terms == 2, sapply(spec_id, function(id) "conn_yr_WSS" %in% specs[[id]])) %>%
    mutate(added = sapply(spec_id, function(id) setdiff(specs[[id]], "conn_yr_WSS")),
           dAICc_vs_connWSS = AICc - base) %>%
    arrange(dAICc_vs_connWSS)
}

## Leave-one-year-out skill for the specifications in ids, both forms. For the
## intercept-only model the rank correlation is -1 by construction, so NA.
loyo <- function(ids, specs, dat) {
  n <- nrow(dat)
  pred_out <- function(fm) sapply(seq_len(n), function(k) {
    f_k <- tryCatch(suppressWarnings(fit_tw(fm, dat[-k, ])), error = function(e) NULL)
    if (is.null(f_k)) NA_real_ else as.numeric(predict(f_k, newdata = dat[k, ], type = "response"))
  })
  sq_null <- sum((log1p(dat$spue) - log1p(pred_out(spue ~ 1)))^2)
  skill   <- function(pred) 1 - sum((log1p(dat$spue) - log1p(pred))^2) / sq_null
  bind_rows(lapply(ids, function(id) {
    v <- specs[[id]]
    pred_s <- pred_out(spec_formula(v, TRUE)); pred_l <- pred_out(spec_formula(v, FALSE))
    data.frame(spec_id = id, loyo_skill = skill(pred_s),
               loyo_rho = if (length(v) == 0) NA else cor(dat$spue, pred_s, method = "spearman"),
               loyo_skill_linear = skill(pred_l))
  }))
}

print_top <- function(tab, terms, n_top, tier) {
  cat("\n---- ", tier, ": top ", n_top, " of ", nrow(tab), " by AICc (all terms smooth) ----\n", sep = "")
  print(as.data.frame(tab %>% select(rank, label, n_terms, k, edf_smooth, AICc, dAICc, weight, rank_linear) %>% head(n_top)), digits = 3)
  null <- tab %>% filter(label == "(intercept only)")
  cat("\n", tier, ": within 2 AICc of the best: ", sum(tab$dAICc < 2), " | intercept-only rank ", null$rank,
      " of ", nrow(tab), " (straight-line set: ", null$rank_linear, ") | dAICc ", round(null$dAICc, 2), "\n", sep = "")
  chg <- tab %>% filter(n_terms > 0)
  cat(tier, ": smooth against straight-line form of the same specification: better by > 2 AICc ",
      sum(chg$smooth_minus_linear < -2), " | within 2 ", sum(abs(chg$smooth_minus_linear) <= 2),
      " | worse by > 2 ", sum(chg$smooth_minus_linear > 2),
      " | every smooth stayed a line ", sum(abs(chg$edf_smooth - chg$n_terms) < 0.05), "\n", sep = "")
  cat("\n---- ", tier, ": terms in the specifications within 2 AICc ----\n", sep = "")
  print(as.data.frame(terms %>% filter(spec_id %in% tab$spec_id[tab$dAICc < 2]) %>%
    left_join(tab %>% select(spec_id, rank), by = "spec_id") %>% arrange(rank) %>%
    select(rank, label, term, edf, p, fold_linear, p_linear)), digits = 2)
}


## ===========================================================================
## 3. Tier 1 -- specifications, fits, tables
## ===========================================================================

conn_v      <- c("conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns")
bioup_v     <- c("bio_yr_WSS",  "bio_yr_JB",  "bio_yr_Browns")          # DFO upstream biomass
chl_v       <- c("chl_yr_WSS",  "chl_yr_Browns")
accum_v     <- c("accum_yr_WSS", "accum_yr_JB", "accum_yr_Browns")     # DFO accumulation
cpr_bio_v   <- c("cpr_cfin_WSS", "cpr_energy_WSS")
cpr_accum_v <- c("cpr_accum_cfin_WSS", "cpr_accum_energy_WSS")
cpr_v       <- c(cpr_bio_v, cpr_accum_v)
supply_v    <- c(conn_v, bioup_v, chl_v, accum_v, cpr_v)

t1_vars <- all_vars
t1_all  <- c(list(character(0)),
             combn(t1_vars, 1, simplify = FALSE),
             combn(t1_vars, 2, simplify = FALSE),
             combn(t1_vars, 3, simplify = FALSE))

breaks_R1  <- sapply(t1_all, function(v) "bio_GMB" %in% v && any(v %in% supply_v))
breaks_R2  <- sapply(t1_all, function(v) any(v %in% accum_v) && any(v %in% c(conn_v, bioup_v, chl_v)))
breaks_R2c <- sapply(t1_all, function(v) any(v %in% cpr_accum_v) && any(v %in% c(conn_v, chl_v, "accum_yr_WSS", "accum_yr_Browns")))
breaks_R3  <- sapply(t1_all, function(v) sum(v %in% bioup_v) > 1)
breaks_R5  <- sapply(t1_all, function(v) sum(v %in% cpr_v) > 1)
t1_specs   <- t1_all[!(breaks_R1 | breaks_R2 | breaks_R2c | breaks_R3 | breaks_R5)]
stopifnot(length(t1_specs) == 339)   # the rules give 339 specifications

t1_dat <- gom3 %>% filter(if_all(all_of(t1_vars), ~ !is.na(.x)))
n1     <- nrow(t1_dat)
cat("\nTIER 1:", length(t1_specs), "specifications, every term s(z_x, k =", SMOOTH_K, ") |", n1,
    "years (", min(t1_dat$year), "-", max(t1_dat$year), ")\n")

t1           <- fit_specs(t1_specs, t1_dat)
t1_tab       <- t1$tab
t1_terms_tab <- t1$terms
print_top(t1_tab, t1_terms_tab, 15, "Tier 1")

t1_imp <- importance(t1_vars, t1_specs, t1_tab)
cat("\n---- Tier 1: summed AICc weight per variable (smooth set; straight-line set) ----\n"); print(t1_imp, digits = 2)

t1_adds <- adds_to_conn(t1_specs, t1_tab)
cat("\n---- Tier 1: does anything add to WSS connectivity? ----\n")
print(as.data.frame(t1_adds %>% select(added, rank, dAICc, dAICc_vs_connWSS)), digits = 2)

## JB and WSS supply together, in either form.
jb_v  <- c("conn_yr_JB",  "bio_yr_JB",  "accum_yr_JB")
wss_v <- c("conn_yr_WSS", "bio_yr_WSS", "chl_yr_WSS", "accum_yr_WSS", cpr_v)
t1_jbwss <- t1_tab %>%
  filter(sapply(spec_id, function(id) any(t1_specs[[id]] %in% jb_v) && any(t1_specs[[id]] %in% wss_v)))
cat("\n---- Tier 1: JB + WSS supply together (", nrow(t1_jbwss), "specifications) -- top 10 ----\n")
print(as.data.frame(t1_jbwss %>% select(rank, label, dAICc, weight) %>% head(10)), digits = 2)

## Leave-one-year-out: the set within 2 AICc, each variable alone, anything
## that adds to WSS connectivity, the best JB + WSS specification.
t1_alone_ids <- which(sapply(t1_specs, length) == 1)
t1_loyo_ids  <- unique(c(t1_tab$spec_id[t1_tab$dAICc < 2], t1_alone_ids,
                         t1_adds$spec_id[t1_adds$dAICc_vs_connWSS < -2], head(t1_jbwss$spec_id, 1)))
t1_loyo <- loyo(t1_loyo_ids, t1_specs, t1_dat) %>%
  left_join(t1_tab %>% select(spec_id, rank, label, dAICc), by = "spec_id") %>% arrange(rank)
cat("\n---- Tier 1: cross-validated skill (leave-one-year-out), smooth and straight-line form ----\n")
print(as.data.frame(t1_loyo %>% select(rank, label, dAICc, loyo_skill, loyo_rho, loyo_skill_linear)), digits = 2)


## ===========================================================================
## 4. Tier 2 -- the long-record variables, 1987-2016
## ===========================================================================

t2_vars <- c("SST_GMB", "ret_GMB", "conn_yr_WSS", "conn_yr_JB", "conn_yr_Browns", cpr_v)
t2_all  <- list(character(0))
for (n_t in seq_along(t2_vars)) t2_all <- c(t2_all, combn(t2_vars, n_t, simplify = FALSE))
t2_breaks_R2c <- sapply(t2_all, function(v) any(v %in% cpr_accum_v) && any(v %in% conn_v))
t2_breaks_R5  <- sapply(t2_all, function(v) sum(v %in% cpr_v) > 1)
t2_specs <- t2_all[!(t2_breaks_R2c | t2_breaks_R5)]
stopifnot(length(t2_specs) == 104)   # the rules give 104 specifications

t2_named <- c("(intercept only)"                                         = "m0 (null)",
              "SST_GMB + ret_GMB"                                        = "m_local",
              "SST_GMB + conn_yr_JB"                                     = "m_JB",
              "SST_GMB + conn_yr_WSS"                                    = "m_WSS",
              "SST_GMB + conn_yr_Browns"                                 = "m_Browns",
              "SST_GMB + conn_yr_WSS + conn_yr_JB"                       = "m_JB_WSS",
              "SST_GMB + conn_yr_JB + conn_yr_Browns"                    = "m_JB_Browns",
              "SST_GMB + conn_yr_WSS + conn_yr_Browns"                   = "m_WSS_Browns",
              "SST_GMB + ret_GMB + conn_yr_WSS + conn_yr_JB + conn_yr_Browns" = "m_full")

t2_dat <- gom3 %>% filter(if_all(all_of(t2_vars), ~ !is.na(.x)))
n2     <- nrow(t2_dat)
cat("\nTIER 2:", length(t2_specs), "specifications, every term s(z_x, k =", SMOOTH_K, ") |", n2,
    "years (", min(t2_dat$year), "-", max(t2_dat$year), ")\n")

t2           <- fit_specs(t2_specs, t2_dat)
t2_tab       <- t2$tab %>% mutate(hypothesis = unname(t2_named[label]))
t2_terms_tab <- t2$terms
print_top(t2_tab, t2_terms_tab, 25, "Tier 2")

t2_imp <- importance(t2_vars, t2_specs, t2_tab)
cat("\n---- Tier 2: summed AICc weight per variable (smooth set; straight-line set) ----\n"); print(t2_imp, digits = 2)

t2_adds <- adds_to_conn(t2_specs, t2_tab)
cat("\n---- Tier 2: does anything add to WSS connectivity? ----\n")
print(as.data.frame(t2_adds %>% select(added, rank, dAICc, dAICc_vs_connWSS)), digits = 2)

t2_loyo_ids <- unique(c(t2_tab$spec_id[t2_tab$dAICc < 2], which(sapply(t2_specs, length) == 1),
                        t2_adds$spec_id[t2_adds$dAICc_vs_connWSS < -2],
                        t2_tab$spec_id[!is.na(t2_tab$hypothesis)]))
t2_loyo <- loyo(t2_loyo_ids, t2_specs, t2_dat) %>%
  left_join(t2_tab %>% select(spec_id, rank, label, hypothesis, dAICc), by = "spec_id") %>% arrange(rank)
cat("\n---- Tier 2: cross-validated skill (leave-one-year-out), smooth and straight-line form ----\n")
print(as.data.frame(t2_loyo %>% select(rank, label, hypothesis, dAICc, loyo_skill, loyo_rho, loyo_skill_linear)), digits = 2)


## ===========================================================================
## 5. Each variable alone: the fitted curves, their shape, and thresholds
## ===========================================================================
## Tier 1: all 18 variables on the 18 Tier 1 years. Tier 2: the 9 long-record
## variables on the 30 Tier 2 years. Within a tier the panels are comparable.

alone_smooths <- function(vars, dat, tab) {
  shape_rows <- list(); curve_rows <- list(); deriv_rows <- list()
  for (x in vars) {
    zx  <- paste0("z_", x)
    fit <- fit_tw(spec_formula(x, TRUE), dat)
    st  <- summary(fit)$s.table[1, ]

    d <- derivatives(fit, select = paste0("s(", zx, ")"), order = 1, n = 200, interval = "confidence", level = 0.95)
    d <- data.frame(z = d[[zx]], deriv = d$.derivative, lo = d$.lower_ci, hi = d$.upper_ci)
    up    <- which(d$lo > 0)
    z_thr <- if (length(up) == 0) NA_real_ else d$z[min(up)]
    share_up <- mean(d$lo > 0); share_down <- mean(d$hi < 0)

    shape_rows[[x]] <- data.frame(
      term = x, edf = st[["edf"]], p = st[["p-value"]],
      shape = if (share_up == 0 && share_down == 0) "flat (no demonstrable slope)" else
              if (share_down == 0 && st[["edf"]] < 1.05) "rising, straight" else
              if (share_down == 0) "rising, curved" else
              if (share_up == 0) "falling" else "rising then falling",
      share_rising = share_up, share_falling = share_down,
      threshold = z_thr * z_sd[[x]] + z_mean[[x]], at_range_min = !is.na(z_thr) && min(up) == 1,
      x_min = min(dat[[x]]), x_max = max(dat[[x]]), row.names = NULL)

    nd <- setNames(data.frame(seq(min(dat[[zx]]), max(dat[[zx]]), length.out = 200)), zx)
    pr <- predict(fit, newdata = nd, type = "link", se.fit = TRUE)
    curve_rows[[x]] <- data.frame(term = x, x = nd[[zx]] * z_sd[[x]] + z_mean[[x]], fit = exp(pr$fit),
                                  lo = exp(pr$fit - 1.96 * pr$se.fit), hi = exp(pr$fit + 1.96 * pr$se.fit))
    deriv_rows[[x]] <- cbind(term = x, d, x = d$z * z_sd[[x]] + z_mean[[x]])
  }
  shape <- bind_rows(shape_rows) %>%
    left_join(tab %>% filter(n_terms == 1) %>% select(term = label, rank, dAICc, smooth_minus_linear), by = "term") %>%
    arrange(rank)
  list(shape = shape, curves = bind_rows(curve_rows), derivs = bind_rows(deriv_rows))
}

t1_alone <- alone_smooths(t1_vars, t1_dat, t1_tab); t1_shape <- t1_alone$shape
t2_alone <- alone_smooths(t2_vars, t2_dat, t2_tab); t2_shape <- t2_alone$shape
for (tier in c("Tier 1", "Tier 2")) {
  cat("\n----", tier, "years: each variable alone as a smooth -- shape and threshold ----\n")
  print(as.data.frame((if (tier == "Tier 1") t1_shape else t2_shape) %>%
                        select(rank, term, edf, p, dAICc, shape, share_rising, share_falling, threshold, at_range_min)), digits = 3)
}


## ===========================================================================
## 5b. Effect sizes: how much SPUE changes across the observed range
## ===========================================================================
## A term's contribution to log SPUE at every fitted year,
## and fold = exp(highest - lowest contribution) = the SPUE multiplier between
## the year where the term puts SPUE lowest and the year where it puts it
## highest, other terms held fixed. 1 = no effect.
##   fold, fold_lo, fold_hi  that multiplier with a 95% interval (from the
##                     coefficient covariance, for that pair of years; the
##                     pair is picked from the fit, so the interval is a
##                     little too narrow)
##   year_low/high, x_low/high   the two years and the variable's value there
##   fold_ends         fitted SPUE at the highest relative to the lowest value
##                     of the variable; equals fold when the curve only rises,
##                     smaller when it turns over
## Reported for: each variable alone, every specification within 2 AICc of
## the best, and WSS connectivity alone (the best model of the straight-line
## comparison).

effect_sizes <- function(v, dat, tier, tab) {
  fit <- fit_tw(spec_formula(v, TRUE), dat)
  X   <- predict(fit, type = "lpmatrix"); b <- coef(fit); V <- vcov(fit)
  st  <- summary(fit)$s.table
  bind_rows(lapply(seq_along(v), function(i) {
    x    <- v[i]
    cols <- grep(paste0("s(z_", x, ")"), colnames(X), fixed = TRUE)
    eta  <- as.numeric(X[, cols, drop = FALSE] %*% b[cols])
    hi_i <- which.max(eta); lo_i <- which.min(eta)
    cv   <- X[hi_i, cols] - X[lo_i, cols]
    est  <- sum(cv * b[cols]); se <- sqrt(as.numeric(cv %*% V[cols, cols] %*% cv))
    data.frame(tier = tier, model = spec_label(v), dAICc = tab$dAICc[tab$label == spec_label(v)],
               term = x, edf = st[i, "edf"], p = st[i, "p-value"],
               fold = exp(est), fold_lo = exp(est - 1.96 * se), fold_hi = exp(est + 1.96 * se),
               year_low = dat$year[lo_i], x_low = dat[[x]][lo_i],
               year_high = dat$year[hi_i], x_high = dat[[x]][hi_i],
               fold_ends = exp(eta[which.max(dat[[x]])] - eta[which.min(dat[[x]])]), row.names = NULL)
  }))
}

effect_set <- function(vars, specs, dat, tier, tab) {
  ids <- unique(c(tab$spec_id[tab$dAICc < 2 & tab$n_terms > 0],
                  tab$spec_id[tab$label == "conn_yr_WSS"],
                  tab$spec_id[tab$n_terms == 1]))
  bind_rows(lapply(ids, function(i) effect_sizes(specs[[i]], dat, tier, tab))) %>% arrange(dAICc)
}
eff_tab <- bind_rows(effect_set(t1_vars, t1_specs, t1_dat, "Tier 1", t1_tab),
                     effect_set(t2_vars, t2_specs, t2_dat, "Tier 2", t2_tab))
cat("\n---- Effect sizes: specifications within 2 AICc of the best, and WSS connectivity alone ----\n")
print(as.data.frame(eff_tab %>% filter(dAICc < 2 | model == "conn_yr_WSS") %>%
                      select(tier, model, dAICc, term, edf, p, fold, fold_lo, fold_hi, year_low, year_high, fold_ends)), digits = 3)



## ===========================================================================
## 6. Best specifications: projection to 2017-2020 and era sensitivity
## ===========================================================================
## terms_noera_to_era gives each term's edf pooled without -> with era (a
## smooth has no single fold). A smooth predicts
## outside its fitted range by continuing in a straight line (log scale).

check_specs <- list("Tier 1 best"              = t1_specs[[t1_tab$spec_id[1]]],
                    "Tier 2 best"              = t2_specs[[t2_tab$spec_id[1]]],
                    "Tier 2 conn_yr_WSS alone" = "conn_yr_WSS")
check_data  <- list("Tier 1 best" = t1_dat, "Tier 2 best" = t2_dat, "Tier 2 conn_yr_WSS alone" = t2_dat)

check_rows <- list()
for (nm in names(check_specs)) {
  v <- check_specs[[nm]]; d <- check_data[[nm]]

  fit   <- fit_tw(spec_formula(v, TRUE), d)
  g4    <- if (length(v) == 0) gom4 else gom4[complete.cases(gom4[, v, drop = FALSE]), ]
  pred4 <- as.numeric(predict(fit, newdata = g4, type = "response"))

  out4 <- rep(FALSE, nrow(g4))                 # 2017-2020 years with a predictor outside its GoM3 range
  for (x in v) {
    zx   <- paste0("z_", x)
    out4 <- out4 | g4[[zx]] < min(d[[zx]]) | g4[[zx]] > max(d[[zx]])
  }

  dp     <- if (length(v) == 0) pooled else pooled[complete.cases(pooled[, v, drop = FALSE]), ]
  fit_ne <- fit_tw(spec_formula(v, TRUE), dp)
  fit_e  <- fit_tw(spec_formula(v, TRUE, extra = "era"), dp)
  terms_txt <- if (length(v) == 0) "" else
    paste0(v, " edf ", sprintf("%.2f", summary(fit_ne)$s.table[, "edf"]),
           " -> ", sprintf("%.2f", summary(fit_e)$s.table[, "edf"]), collapse = "; ")

  check_rows[[nm]] <- data.frame(
    check = nm, specification = spec_label(v),
    proj_n_years = nrow(g4), proj_obs_mean = mean(g4$spue), proj_pred_mean = mean(pred4),
    proj_n_outside = sum(out4, na.rm = TRUE),
    n_pooled = nrow(dp), dAICc_era = aicc(fit_e, nrow(dp))[["AICc"]] - aicc(fit_ne, nrow(dp))[["AICc"]],
    era_fold = exp(coef(fit_e)[["eraGoM4"]]), terms_noera_to_era = terms_txt,
    row.names = NULL)
}
check_tab <- bind_rows(check_rows)
cat("\n---- Best specifications: projection and era sensitivity ----\n")
print(check_tab, digits = 3)


## ===========================================================================
## 7. Write tables and figures
## ===========================================================================

write.csv(t1_tab,       file.path(out_summ, "08_tier1_aicc_table.csv"),      row.names = FALSE)
write.csv(t1_terms_tab, file.path(out_summ, "08_tier1_terms.csv"),           row.names = FALSE)
write.csv(t1_imp,       file.path(out_summ, "08_tier1_importance.csv"),      row.names = FALSE)
write.csv(t1_adds %>% mutate(added = as.character(added)),
                        file.path(out_summ, "08_tier1_adds_to_connWSS.csv"), row.names = FALSE)
write.csv(t1_jbwss,     file.path(out_summ, "08_tier1_jb_wss_supply.csv"),   row.names = FALSE)
write.csv(t1_loyo,      file.path(out_summ, "08_tier1_loyo.csv"),            row.names = FALSE)
write.csv(t1_shape,     file.path(out_summ, "08_tier1_shape_threshold.csv"), row.names = FALSE)
write.csv(t2_shape,     file.path(out_summ, "08_tier2_shape_threshold.csv"), row.names = FALSE)
write.csv(eff_tab,      file.path(out_summ, "08_effect_sizes.csv"),          row.names = FALSE)
write.csv(t2_tab,       file.path(out_summ, "08_tier2_aicc_table.csv"),      row.names = FALSE)
write.csv(t2_terms_tab, file.path(out_summ, "08_tier2_terms.csv"),           row.names = FALSE)
write.csv(t2_imp,       file.path(out_summ, "08_tier2_importance.csv"),      row.names = FALSE)
write.csv(t2_adds %>% mutate(added = as.character(added)),
                        file.path(out_summ, "08_tier2_adds_to_connWSS.csv"), row.names = FALSE)
write.csv(t2_loyo,      file.path(out_summ, "08_tier2_loyo.csv"),            row.names = FALSE)
write.csv(check_tab,    file.path(out_summ, "08_best_projection_era.csv"),   row.names = FALSE)

## 7a. Summed weight per variable: smooth set (bars) against the straight-line
## set (open circles).
imp_plot <- bind_rows(
  t1_imp %>% mutate(tier = paste0("Tier 1: ", min(t1_dat$year), "-", max(t1_dat$year), ", ", length(t1_specs), " specifications")),
  t2_imp %>% mutate(tier = paste0("Tier 2: ", min(t2_dat$year), "-", max(t2_dat$year), ", ", length(t2_specs), " specifications"))
) %>% mutate(variable = factor(variable, levels = rev(all_vars)))

p_imp <- ggplot(imp_plot, aes(summed_weight, variable)) +
  geom_col(fill = "grey45") +
  geom_point(aes(x = summed_weight_linear), shape = 21, size = 2.6, fill = "white", colour = "black") +
  geom_text(aes(x = pmax(summed_weight, summed_weight_linear), label = paste0("in ", n_specs)),
            hjust = -0.3, size = 3, colour = "grey30") +
  scale_x_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) +
  facet_wrap(~ tier, scales = "free_y") +
  labs(title = "Layer B, all terms as smooths (k = 4): support for each variable",
       subtitle = "Bars: summed AICc weight of the specifications containing the variable. Open circles: the same from the straight-line fits.\nLabel = number of specifications containing it.",
       x = "summed AICc weight", y = NULL) +
  theme_r
ggsave(file.path(out_plots, "08_specs_importance.png"), p_imp, width = 11, height = 7.5, dpi = 150)

## 7b. Each variable alone, per tier: fitted SPUE with 95% band, the years,
## and the threshold where one lies inside the data; then the slopes.
plot_alone <- function(res, vars, dat, ncol) {
  shape    <- res$shape
  panel_of <- setNames(sprintf("%s\nedf %.2f, p %.3f", shape$term, shape$edf, shape$p), shape$term)
  panel_lv <- unname(panel_of[vars])
  curves <- res$curves %>% mutate(panel = factor(panel_of[term], levels = panel_lv))
  pts    <- bind_rows(lapply(vars, function(x) data.frame(term = x, x = dat[[x]], spue = dat$spue))) %>%
    mutate(panel = factor(panel_of[term], levels = panel_lv))
  vl     <- shape %>% filter(!is.na(threshold), !at_range_min) %>%
    mutate(panel = factor(panel_of[term], levels = panel_lv))

  p_sm <- ggplot(curves, aes(x)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line(aes(y = fit)) +
    geom_point(data = pts, aes(y = spue), size = 1.2, colour = "grey25") +
    geom_vline(data = vl, aes(xintercept = threshold), linetype = 2, colour = "firebrick") +
    facet_wrap(~ panel, scales = "free_x", ncol = ncol) +
    coord_cartesian(ylim = c(0, max(dat$spue) * 1.3)) +
    labs(title = "Each variable alone as a smooth (k = 4)",
         subtitle = sprintf("Tweedie GAM, %d-%d, %d years. Line and band: fitted SPUE and 95%% interval. Points: years. edf 1 = a straight line (log scale).\nDashed: threshold (lowest value where the curve is demonstrably rising), where one lies inside the data.",
                            min(dat$year), max(dat$year), nrow(dat)),
         x = "indicator (original units)", y = "SPUE") +
    theme_r + theme(axis.text.x = element_text(size = 7))

  p_dv <- ggplot(res$derivs %>% mutate(panel = factor(panel_of[term], levels = panel_lv)), aes(x)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line(aes(y = deriv)) +
    facet_wrap(~ panel, scales = "free", ncol = ncol) +
    labs(title = "Slope of each smooth",
         subtitle = sprintf("%d-%d. Change in log SPUE per 1 SD of the indicator, with 95%% pointwise interval. Rising where the band is above zero, falling where below.",
                            min(dat$year), max(dat$year)),
         x = "indicator (original units)", y = "slope of the smooth") +
    theme_r + theme(axis.text.x = element_text(size = 7))
  list(smooths = p_sm, derivatives = p_dv)
}
p_t1 <- plot_alone(t1_alone, t1_vars, t1_dat, ncol = 6)
ggsave(file.path(out_plots, "08_tier1_smooths.png"),     p_t1$smooths,     width = 15, height = 9, dpi = 150)
ggsave(file.path(out_plots, "08_tier1_derivatives.png"), p_t1$derivatives, width = 15, height = 9, dpi = 150)
p_t2 <- plot_alone(t2_alone, t2_vars, t2_dat, ncol = 3)
ggsave(file.path(out_plots, "08_tier2_smooths.png"),     p_t2$smooths,     width = 11, height = 9, dpi = 150)
ggsave(file.path(out_plots, "08_tier2_derivatives.png"), p_t2$derivatives, width = 11, height = 9, dpi = 150)

cat("\nwrote 08_ tables to", out_summ, "and 08_ figures to", out_plots, "\n")
