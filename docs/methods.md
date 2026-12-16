# Methods

How the data are built and the models fitted, with the reason for each choice. The results are in [`results.md`](results.md), a plain-language reading in [`findings.md`](findings.md), and the run order and settings in [`../R/README.md`](../R/README.md).

## Question

Does year-to-year variation in North Atlantic right whale use of Grand Manan Basin (GMB), Bay of Fundy, in August–September track:

- **upstream supply** of *Calanus finmarchicus* carried into the basin in spring (transport, upstream biomass, Continuous Plankton Recorder, chlorophyll), or
- **local conditions** in the basin (temperature, local biomass, retention)?

## Response

Right whale sightings per unit effort (SPUE), Aug 1 – Sep 30, inside the GMB 150 m isobath polygon, 1987–2020: one value per year, effort-weighted over the window (total sightings / total effort). Computed by D. Pendleton (NOAA Northeast Fisheries Science Center) from North Atlantic Right Whale Consortium survey data.

- **Why Aug–Sep:** it is the foraging window. Survey effort outside it is sparse and collinear with year (July and October were surveyed in about a third of the years).
- **Why the 150 m polygon:** every other GMB term (connectivity, SST, biomass, retention) uses the same polygon.
- **Why annual:** one observation per year avoids pseudoreplication. Supply terms have one value per year; in a 2-week design the five bins of a year share that value and would count as five tests of it. The 2-week analysis is run as well (below), with a year random effect.

## Indicators

Eighteen indicators, each one value per year.

| Group | Indicators | Source |
|---|---|---|
| At the basin | SST (`SST_GMB`), modelled *Calanus* biomass below 80 m (`bio_GMB`), retention (`ret_GMB`) | satellite; DFO biomass model; particle tracking |
| Connectivity | `conn_yr_WSS`, `conn_yr_JB`, `conn_yr_Browns` | backward particle tracking |
| Upstream biomass | `bio_yr_WSS`, `bio_yr_JB`, `bio_yr_Browns` | DFO biomass model |
| Chlorophyll | `chl_yr_WSS`, `chl_yr_Browns` | satellite |
| Accumulation | `accum_yr_WSS`, `accum_yr_JB`, `accum_yr_Browns` = biomass × connectivity | DFO model × particle tracking |
| CPR, WSS | `cpr_cfin_WSS` (*C. finmarchicus* CV–CVI), `cpr_energy_WSS` (energy) | Continuous Plankton Recorder |
| CPR accumulation | `cpr_accum_cfin_WSS`, `cpr_accum_energy_WSS` = CPR × WSS connectivity | CPR × particle tracking |

WSS = Western Scotian Shelf, JB = Jordan Basin, Browns = Browns Bank.

### Connectivity and supply

Particles are seeded inside GMB on each release day and tracked backward (FISCM on FVCOM). Connectivity is the fraction of those particles that were in a source region a set number of days earlier (the drift duration). Each source uses its prime drift duration: the one with the greatest connectivity to GMB.

| Source | Layer | Release days at GMB | Drift duration | Source dates |
|---|---|---|---|---|
| WSS | surface (15 m) | Apr–May | 20 d | ~Mar 12 – May 11 |
| Browns | surface (15 m) | May only | 50 d (GoM3) / 40 d (GoM4) | ~Mar 12 – Apr 21 |
| JB | deep | Jun–Jul | 30 d | ~May 2 – Jul 1 |

- **Supply is lagged to the spring.** Calanus delivered in spring is the stock whales feed on in late summer. Each year's value is the mean over the source's release days.
- **Browns uses May releases only,** so its source dates line up with WSS instead of reaching back to mid-February, when there is little upstream Calanus.
- **Upstream biomass and chlorophyll** are looked up at the source on the source date (release day minus drift duration). Biomass is monthly, placed at the 15th and interpolated daily; chlorophyll is the 8-day window holding the source date.
- **Accumulation** = mean over release days of (biomass on the source date × that day's connectivity): the biomass actually delivered. Linear scale.
- **CPR accumulation** follows the same recipe with the CPR in place of DFO biomass: the CPR value on the source date (that biological year's level × the seasonal cycle, at night) times connectivity. WSS only.
- **Why upstream SST is not used:** the DFO biomass model is itself driven by temperature, so source SST would duplicate source biomass.

### CPR index

Western Scotian Shelf CPR tows, built in [`gom-plankton-data-products`](https://github.com/sea-scope/gom-plankton-data-products) (`cpr/`). Two series, *C. finmarchicus* CV–CVI and energy, each a biological-year level (tows from August of the year before to July of the SPUE year), read at night, log scale. There are no tows from August 2017 to July 2020, so CPR values exist for 2017 but not 2018–2020.

### Local terms

SST, GMB biomass and retention are averaged over the same days as SPUE (each year's Aug 1 – Sep 30 window), so predictor and response describe the same period.

### Retention

Particles are released daily inside the basin (GMB 200 m polygon), held 1 m above the bottom (diapause depth), and tracked forward.

`occ150_28`: for each SPUE day, the release made 28 days earlier; the fraction of its particles inside the 150 m polygon (the SPUE polygon) on the SPUE day. Particles that left and came back count. The annual value is the mean over the window's SPUE days. Raw scale.

- **Why occupancy of the 150 m polygon on the SPUE day:** presence in the whale polygon when whales are counted is what matters; brief crossings of the 150 m line do not.
- **Why 28 days:** a longer window gives prey more opportunity to accumulate in, or leave, the basin. It is also the longest look-back the July–September releases allow for the first 2-week bin. No other look-back is fitted: a second one would be a search for the better-performing variable, not a sensitivity.
- The measure was chosen on its properties alone (well-behaved untransformed, real variation within and between years, the same scale in both FVCOM eras), before it was fitted against SPUE.

### Two circulation-model eras

Particle tracking comes from two FVCOM versions: GoM3 (1987–2016) and GoM4 (2016–2022). Both simulate 2016, and for that year their connectivity disagrees in level and in day-to-day pattern (checked in step 06). They are therefore kept apart:

- **Indicators built from particle tracking** (connectivity, retention, accumulation, CPR accumulation) are fitted on GoM3 years. The fits are then projected onto 2017–2020 (GoM4 values), and checked pooled with an era term.
- **All other indicators** (SST, GMB biomass, DFO biomass, chlorophyll, CPR index) are fitted on every year with data in the single-indicator screen.
- **The model comparison and the 2-week analysis** stay on GoM3 years, because their specifications mix both kinds of indicator and must share rows.

## Statistical model

Every annual model has the same form:

```r
gam(spue ~ s(z_x1, k = 4) + s(z_x2, k = 4), family = tw(), method = "ML")
```

- **Tweedie family, log link.** SPUE is non-negative, right-skewed and has years at or near zero. The Tweedie power is estimated with the model. Effects are multiplicative.
- **`z_x`:** the indicator rescaled to mean 0, SD 1.
- **`s(z_x, k = 4)`:** a penalised thin-plate smooth with at most 3 effective degrees of freedom (edf). A prey response is expected to have a threshold or a plateau, which a straight line on the log scale cannot show. Curvature is penalised and a straight line is not, so when the data show no curvature the smooth is a straight line (edf 1), with the same fit and AICc as a linear term. It is not a threshold model; it can also bend down (a hump).
- **`k = 4`** because the records are short (18–30 years). Step 12 checks it is not limiting.
- **`method = "ML"`** chooses the curvature and gives a likelihood comparable across models with different terms.
- **AICc** = AIC + 2k(k+1)/(n − k − 1), with k = `attr(logLik(fit), "df")`: the sum of the smooths' edf (corrected for smoothing-parameter uncertainty) plus the Tweedie scale and power. The code checks this on every fit.
- **Straight-line comparison.** Every model is also fitted with linear terms, and both forms are reported.

**Effect size.** A curve has no single fold-change per SD. Two measures:

- `fold`: the SPUE multiplier between the year where the term puts SPUE lowest and the year where it puts it highest, other terms fixed, with a 95% interval.
- `fold_ends`: fitted SPUE at the indicator's highest value divided by fitted SPUE at its lowest: the net direction.

**Shape and threshold.** From the slope of each curve and its 95% interval (`gratia::derivatives`): where the curve is demonstrably rising or falling, and the threshold, the lowest value where it is demonstrably rising. `at_range_min = TRUE` means it rises from the lowest observed value: no threshold inside the data.

## Layer A: each indicator alone (step 07)

One smooth per indicator, on that indicator's main-fit years. An indicator counts as useful only if all five rules hold:

| Rule | Test |
|---|---|
| 1 | p < 0.05 after Holm adjustment across the 18 indicators |
| 2 | leave-one-year-out cross-validated skill > 0 |
| 3 | the same net direction with a linear year term added |
| 4 | no single dropped year reverses the net direction |
| 5 | a sensible net direction (supply, biomass, CPR, chlorophyll and retention expected to raise SPUE; SST has no expected direction) |

Layer A is a supporting check. The hypothesis test is Layer B.

## Layer B: model comparison (step 08)

Every combination of indicators allowed by these rules, fixed before fitting, is fitted and compared by AICc on common years:

- **R1:** GMB biomass never appears with upstream terms. It is the mediator (supply → GMB stock → whales).
- **R2:** DFO accumulation never appears with connectivity, upstream biomass or chlorophyll. They are alternative forms of the supply hypothesis, not additive pieces.
- **R2c:** CPR accumulation never appears with connectivity, chlorophyll, or DFO WSS or Browns accumulation (it contains WSS connectivity).
- **R3:** at most one upstream DFO biomass series (WSS, JB and Browns biomass correlate 0.79–0.92). The CPR is exempt.
- **R5:** at most one CPR term.
- **R4:** at most 3 predictors (Tier 1).

Two tiers, because AICc compares only models fitted to the same rows:

- **Tier 1:** 1999–2016, 18 years, all 18 indicators (DFO biomass and chlorophyll start in 1999). 339 specifications.
- **Tier 2:** 1987–2016, 30 years, the 9 indicators that go back to 1987 (SST, retention, three connectivities, four CPR terms). 104 specifications.

"Examined N models" means N distinct specifications, not the number of fits.

**How the tables are read** (fixed before fitting):

- the set within 2 AICc of the best, and where the intercept-only model ranks, not the single best model;
- the summed AICc weight per variable (the rules make the sets unbalanced, so the number of specifications containing each variable is shown);
- a variable "adds to WSS connectivity" only if WSS connectivity + it beats WSS connectivity alone by more than 2 AICc and predicts left-out years better.

## The 2-week analysis (steps 10 and 11)

The same question at a finer time scale: SPUE in five 2-week bins per year (bins 3–7, about Jul 29 – Oct 6), GoM3 years with every variable present (1999–2016, 84 bins).

- **Why:** retention is the one hypothesis that works within a season ("does the basin hold Calanus around this fortnight?"). The annual analysis averages away that half of its variation.
- **Bin-level terms:** SST, GMB biomass and retention per fortnight. Supply terms are the annual values, shared by the year's bins (CPR tows are too sparse for a fortnightly value).
- **Models:** Tweedie GAMs, REML, `select = TRUE` (a term can shrink to nothing), `k = 5`, and a year random effect in every supply-bearing model, so a year-level term is not treated as five independent observations. 12 base models plus 10 CPR versions (each model with a DFO WSS term, with the CPR in its place) = 22, fixed before fitting.
- **Reading:** each term by edf (about 0 = shrunk out), p and fold. AIC and deviance explained mostly reflect the random effect and are not headline numbers.
- **Sensitivities:** year random effect removed; a seasonal term (bin as a factor), so SST and retention are measured against the usual seasonal pattern; projection onto 2017–2020; one pooled fit with an era term.
- **Step 11** adds WSS accumulation on its own (in step 10 it appears only in a five-term model), drop-year refits, and residual autocorrelation within and between seasons. Sensitivity only: the 22 models of step 10 remain the 2-week result.

## Diagnostics (step 12)

On every annual specification within 2 AICc of the best in its tier, plus WSS connectivity alone. Nothing here selects or re-ranks a model.

- **Dropping years:** each model refitted with every year left out in turn.
- **Residual autocorrelation,** and an AR(1)-corrected refit (`mgcv::gamm`, `corAR1`, Tweedie power fixed at the main fit's estimate). Autocorrelation is inherent in the system and the response; the correction is reported as a sensitivity, not used to discard results.
- **Concurvity** (the curved form of collinearity) between the terms of each model.
- **Basis size:** `mgcv::k.check`, and a refit with `k = 6`.

## Sensitivity runs

Set in `R/00_settings.R`; outputs go to subfolders named by the run, so the main outputs are never overwritten.

- `sens_ret_frac150`: retention as the fraction of particles that never left the 150 m polygon in the 28 days.
- `sens_spue_crithab`: SPUE for the Bay of Fundy critical-habitat polygon.

## Terminology

- **Era / FVCOM era:** GoM3 vs GoM4.
- **Regime shift:** only the 2008–2012 Gulf of Maine oceanographic change.
