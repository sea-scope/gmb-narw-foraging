# Results

The statistical results, step by step. The design and the model are described in [`methods.md`](methods.md); a plain-language reading is in [`findings.md`](findings.md). Figures named here are in [`plots/narw/`](../plots/narw/), shared with NARWC's permission. Tables are written to `summaries/narw/` and are not in the repo (they carry SPUE, which is shared under NARWC data terms).

**Short answer.** Spring surface transport from the Scotian Shelf (connectivity from the Western Scotian Shelf and Browns Bank) is the only predictor class with consistent support. On the years where it can be computed (1999–2016), biomass delivered from the Western Scotian Shelf (biomass × connectivity) fits slightly better than connectivity alone, as a curve that rises and then levels off. No indicator passes all five screening rules, the support rests largely on the contrast between 2012–2013 and the other years, and nothing explains the near-absence of whales after 2016.

---

## 1. Layer A: each indicator alone (step 07)

**Model.** One smooth per indicator, fitted on that indicator's main-fit years: GoM3 years (1987–2016) for the particle-tracking indicators, every year with data (to 2020) for the others.

**Rules.** An indicator counts as useful only if all five hold (net direction = `fold_ends`, [`methods.md`](methods.md)):

| Rule | Test |
|---|---|
| 1 | p < 0.05 after Holm adjustment across the 18 indicators |
| 2 | leave-one-year-out skill > 0 (predicts left-out years better than the mean does) |
| 3 | the same net direction with a linear year term added |
| 4 | no single dropped year reverses the net direction |
| 5 | a sensible net direction (everything but SST is expected to raise SPUE) |

**Output.** `07_screen.csv`, one row per indicator: `edf`, `p`, `p_holm`, `loyo_skill`, `shape`, `threshold`, `fold_ends`, `r1`–`r5`, `passes`, the straight-line result (`fold_linear`, `p_linear`, `loyo_skill_linear`, `dAICc_vs_linear`), and for particle-tracking indicators the projection onto 2017–2020. Figure: `07_screen_smooths.png` (18 fitted curves).

**Result.** No indicator passes all five. Three fail only the Holm correction:

| Indicator | Years | edf | p | Holm p | Skill | Shape | Net direction |
|---|---|---|---|---|---|---|---|
| Browns connectivity | 30 | 1.0 | 0.004 | 0.08 | 0.16 | rising, straight | ×3.3 |
| WSS accumulation | 18 | 2.6 | 0.005 | 0.08 | 0.22 | rising, curved | ×10.5 |
| WSS connectivity | 30 | 1.0 | 0.010 | 0.16 | 0.17 | rising, straight | ×4.0 |

Two more have a curve with p < 0.05 before correction but fail rules 4 and 5, because they rise and then fall with a net direction that is down: CPR energy accumulation (edf 2.3, ×0.42) and retention (edf 2.5, ×0.27). The other 13 indicators stay straight lines with no demonstrable slope.

---

## 2. Layer B: model comparison (step 08)

**What is compared.** Every combination of indicators allowed by six rules fixed before fitting, each fitted to the tier's common years (rules and reasons in [`methods.md`](methods.md)).

- **R1:** GMB biomass never with upstream terms (it is the mediator).
- **R2:** accumulation never with connectivity, upstream biomass or chlorophyll (alternative forms of one hypothesis).
- **R2c:** CPR accumulation never with connectivity, chlorophyll, or WSS or Browns accumulation.
- **R3:** at most one upstream modelled-biomass series.
- **R5:** at most one CPR term.
- **R4:** at most 3 predictors (Tier 1).

This gives **339 specifications in Tier 1** and **104 in Tier 2**, each fitted as smooths and as straight lines.

**How the tables are read** (fixed before fitting):

- the set within 2 AICc of the best, and where the model with no predictors ranks, not the single best model;
- the summed AICc weight per variable;
- a variable "adds to WSS connectivity" only if it improves on WSS connectivity alone by more than 2 AICc and predicts left-out years better.

**Outputs.** Per tier: `08_{tier}_aicc_table.csv` (every specification, both forms), `_terms.csv`, `_importance.csv`, `_adds_to_connWSS.csv`, `_loyo.csv`, `_shape_threshold.csv`. Across tiers: `08_effect_sizes.csv`, `08_best_projection_era.csv`. Figures: `08_specs_importance.png`, `08_{tier}_smooths.png`, `08_{tier}_derivatives.png`.

### Tier 1 (1999–2016, 18 years)

| Model | AICc behind best | Skill | Curve |
|---|---|---|---|
| WSS accumulation | 0.0 | 0.22 | rises, then levels off (edf 2.6) |
| retention + WSS accumulation | 0.2 | −0.30 | not reliable; see section 5 |
| CPR *C. fin* accumulation | 2.1 | 0.27 | rises, then falls (edf 2.2) |
| WSS connectivity | 2.2 | 0.23 | straight line |
| no predictors | 4.8 (rank 12 of 339) | — | — |

- **Summed weight:** WSS accumulation 0.50, retention 0.33, WSS connectivity 0.20.
- **Straight-line form of the same specifications:** WSS connectivity is best, the no-predictor model ranks 3 (2.7 behind), and WSS accumulation is 2.7 behind. WSS connectivity's fit and AICc are identical in both forms; WSS accumulation gains 4.8 AICc by being allowed to curve.
- **Nothing adds to WSS connectivity** by the pre-set rule.

### Tier 2 (1987–2016, 30 years)

| Model | AICc behind best | Skill | Curve |
|---|---|---|---|
| Browns connectivity | 0.0 | 0.16 | straight line |
| retention + Browns connectivity | 0.0 | 0.07 | retention curved; see section 5 |
| retention + CPR energy accumulation | 0.1 | 0.01 | both rise then fall |
| CPR energy accumulation | 0.1 | 0.02 | rises, then falls |
| SST + Browns connectivity | 1.2 | 0.19 | straight lines |
| Browns connectivity + CPR *C. fin* | 1.4 | 0.11 | CPR curved, p 0.16 |
| WSS + Browns connectivity | 1.6 | 0.17 | straight lines |
| WSS connectivity | 1.7 | 0.17 | straight line |
| no predictors | 5.2 (rank 37 of 104) | — | — |

- **Summed weight:** Browns connectivity 0.58, retention 0.36, WSS connectivity 0.32.
- **Straight-line form:** the best model is the same (Browns connectivity, a straight line in both). No specification is more than 2 AICc worse as a smooth.
- Browns and WSS connectivity cannot be separated: 1.7 AICc apart, Spearman 0.72.

### Effect sizes of the selected models

SPUE multiplier across the fitted years, with 95% interval (`08_effect_sizes.csv`, figure `09_effect_sizes.png`):

| Tier | Model | Term | Fold | p |
|---|---|---|---|---|
| 1 | WSS accumulation | accumulation | ×17 (4.7–62) | 0.005 |
| 1 | WSS connectivity | connectivity | ×6.4 (1.8–23) | 0.012 |
| 2 | Browns connectivity | connectivity | ×3.3 (1.5–7.0) | 0.004 |
| 2 | WSS connectivity | connectivity | ×4.0 | 0.010 |
| 2 | CPR energy accumulation | CPR energy accumulation | ×7.0 (1.4–34) | 0.009 |

The intervals span roughly an order of magnitude. The low year is 2012 in almost every case. The WSS accumulation curve also turns down slightly at the top: from the lowest to the highest accumulation year the fold is ×10, not ×17.

### Projection onto 2017–2020 and the era check

The selected models, fitted on GoM3 years, predict mean 2017–2020 SPUE of 209 (WSS accumulation), 374 (Browns connectivity) and 242 (WSS connectivity). Observed: 0.4. All projection years lie inside the fitted range of the predictor. Refitted on all years with an era term, the term is strongly preferred (4.7 to 13.3 AICc) and puts 2016–2020 at 9–16% of the earlier level at equal indicator values.

---

## 3. Figures (step 09)

| File | Shows |
|---|---|
| `09_surface_connectivity.png` | SPUE and WSS / Browns connectivity through time; SPUE against each with its fitted smooth (both stay straight lines) |
| `09_wss_accumulation.png` | the same for WSS accumulation, 1999–2016, with the fitted curve |
| `09_effect_sizes.png` | effect size of every term in the selected models |
| `09_model_comparison.png`, `09_model_comparison_tier1.png` | the AICc comparison for each tier |

---

## 4. The 2-week analysis (steps 10 and 11)

**Step 10.** SPUE in five 2-week bins per year (late July to early October), 1999–2016, 84 bins. Models are Tweedie GAMs with smooths (`k = 5`, REML, `select = TRUE`, which lets a term shrink to nothing) and a year random effect, so upstream terms, which have one value per year, are not treated as five independent observations. The 22 models were fixed before fitting. Read each term by its edf, p and fold; AIC is not informative with the random effect in.

**Step 11** (sensitivity; the 22 models of step 10 remain the 2-week result).

- **WSS accumulation on its own.** In step 10 it appears only in a five-term model. Step 11 adds models with SST plus connectivity, accumulation, both, and accumulation with retention.
- **Drop-year refits.** Each model with every year left out, then with 2012 + 2013 and 2012 + 2013 + 2015 left out together.
- **Residual autocorrelation** within a season and between years.

| Model | Term | edf | p | Fold |
|---|---|---|---|---|
| SST + WSS connectivity | connectivity | 0.96 | 0.002 | ×8.8 |
| SST + WSS accumulation | accumulation | 2.78 | 0.032 | ×16 |
| SST + both | connectivity | 0.00 | 0.86 | ×1.0 |
| | accumulation | 2.78 | 0.032 | ×16 |
| local model | retention | 1.46 | 0.11 | ×1.9 |

| Term | Refits with p < 0.05, one year out | p without 2012 + 2013 | p without 2012 + 2013 + 2015 |
|---|---|---|---|
| WSS connectivity | 18 of 18 | 0.13 | 0.73 |
| WSS accumulation | 9 of 18 | 0.30 | 0.91 |
| retention | 2 of 18 | 0.03 | 0.06 |

- The accumulation curve has the same shape as at the annual scale: a steep rise, then a plateau.
- Connectivity survives the loss of any single year, but not the loss of 2012 and 2013 together.
- Retention is weakly positive with all years and stronger without 2012 and 2013.
- Residuals show no autocorrelation from one fortnight to the next (−0.06 to 0.02), so the five bins of a year are not inflating the tests of fortnight-level terms.

---

## 5. Checks on the selected annual models (step 12)

Run on every specification within 2 AICc of the best in its tier, plus WSS connectivity alone. Diagnostic only: nothing here selects or re-ranks a model.

**Dropping years** (`12_drop_year.csv`, `12_drop_year.png`). Each model refitted with every year left out in turn.

| Term (model alone) | p, all years | Worst p, one year out | Refits with p < 0.05 |
|---|---|---|---|
| WSS accumulation, Tier 1 | 0.005 | 0.023 (2013) | 18 of 18 |
| WSS connectivity, Tier 1 | 0.012 | 0.050 (2012) | 18 of 18 |
| Browns connectivity, Tier 2 | 0.004 | 0.017 (1997) | 30 of 30 |
| WSS connectivity, Tier 2 | 0.010 | 0.038 (2012) | 30 of 30 |
| CPR energy accumulation, Tier 2 | 0.009 | 0.022 (2012) | 30 of 30 |

- WSS accumulation has the lowest AICc of {accumulation, WSS connectivity, no predictors} in 16 of 18 refits, usually by about 1.
- Without 2012, 2013 and 2015 together, the accumulation curve is flat (p 0.95). No single year carries it; those three jointly do.
- Retention as a second term keeps p < 0.05 in 5 of 18 refits (Tier 1) and 4 of 30 (Tier 2).

**Residual autocorrelation** (`12_residual_acf.csv`, `12_residuals.png`). SPUE itself is autocorrelated (lag-1 about 0.25, stronger at lag 2).

- Tier 1: the selected models leave none (lag-1 about 0).
- Tier 2: Browns connectivity alone leaves it untouched (lag-1 0.30, Ljung–Box p 0.016); WSS connectivity alone leaves less (0.11).

**Autocorrelation-corrected fit** (`12_ar1_sensitivity.csv`). Each model refitted with AR(1) errors (`mgcv::gamm`, `corAR1`), with the Tweedie power fixed at the main fit's estimate. This method has no likelihood, so there is no AICc; the comparison is the same method with and without the correction.

- Connectivity and accumulation terms keep their shape and significance; effect sizes shrink by 10–15%. Browns connectivity alone: p 0.002 without, 0.003 with.
- Retention beside Browns connectivity disappears (p 0.04 → 0.83, ×5.3 → ×1.1).
- Cautions: the AR(1) coefficient is poorly estimated (intervals span zero for most models); the Tier 1 WSS connectivity fit is unstable under this method; two of the 11 corrected fits are flagged as not converged.

**Overlap between predictors** (`12_concurvity.csv`). Concurvity is the curved version of collinearity: how well one term's curve can be reproduced by a curve of the other predictor (0 = none, 1 = complete).

- Retention + WSS accumulation (Tier 1): 0.85 worst case, 0.4–0.8 for the fitted curves, although the straight-line correlation is 0.04. The two highest-retention years (2012, 2013) are the two lowest-accumulation years, so the model cannot say which is responsible for the low SPUE. With its negative cross-validated skill, this model should be described as not separable from accumulation alone.
- WSS + Browns connectivity: 0.69.
- The other two-term models: 0.24–0.32.

**Basis size** (`12_basis_size.csv`). `mgcv::k.check` flags no term, and refitting with `k = 6` changes the curves little and never improves AICc. `k = 4` is not limiting.

---

## 6. What was examined

- 18 single-indicator models (step 07).
- 339 + 104 specifications, each fitted as smooths and as straight lines (step 08).
- 22 two-week models (step 10), plus 4 in step 11.
- Diagnostics on 11 selected annual models (step 12).

**Fixed before fitting:** the response, the indicators, the years, the tiers, the specification rules, how the AICc tables are read, screening rules 1 and 2, and the 22 two-week models. The shape, threshold and effect-size summaries, step 11 and step 12 describe and check the fits; they do not select models.

**Not yet reported:** the two sensitivity runs set up in `R/00_settings.R` (retention as "never left the basin"; SPUE for the critical-habitat polygon).

---

## Glossary

| Term | Meaning |
|---|---|
| SPUE | sightings per unit effort; the response |
| GMB | Grand Manan Basin |
| WSS, JB | Western Scotian Shelf, Jordan Basin |
| Connectivity | share of particles arriving at GMB that came from a source region, from backward particle tracking; a measure of transport |
| Accumulation | biomass at the source × connectivity, averaged over the spring release days; "biomass delivered" |
| Retention | share of particles released in the basin that are inside it 28 days later |
| GoM3, GoM4 | the two versions of the circulation model (to 2016, from 2016) |
| Tier 1, Tier 2 | 1999–2016 with all 18 indicators; 1987–2016 with the 9 long-record indicators |
| Smooth, `s(x, k = 4)` | a penalised curve with at most 3 effective degrees of freedom |
| edf | effective degrees of freedom; 1 = a straight line |
| AICc | Akaike information criterion with small-sample correction; lower is better, differences under 2 are not distinguishable |
| Skill | 1 − (squared error predicting each left-out year) / (the same for the mean of the other years), on log(1 + SPUE); above 0 = better than the mean |
| Holm | a correction of p-values for testing 18 indicators |
| Concurvity | how well one term's curve can be reproduced from the other predictors |
| AR(1) | errors in which each year is correlated with the previous one |
