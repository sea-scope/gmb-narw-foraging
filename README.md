# Right whale foraging habitat at Grand Manan Basin

North Atlantic right whales used Grand Manan Basin, in the Bay of Fundy, as a late-summer feeding ground for decades. Their use of it fell sharply from 2010, and they have been nearly absent since 2017. This repository asks whether the year-to-year variation in right whale use of the basin in August–September follows **upstream supply** of their prey, the copepod *Calanus finmarchicus*, carried in from the Scotian Shelf in spring, or **local conditions** in the basin (temperature, local prey biomass, and how well the basin retains what arrives).

**Project page:** [sea-scope.github.io/gmb-narw-foraging](https://sea-scope.github.io/gmb-narw-foraging/): the study with its figures, as presented at the North Atlantic Right Whale Consortium Annual Meeting 2026.

## What it found

- **Spring surface transport from the Scotian Shelf** (Western Scotian Shelf and Browns Bank) is the one predictor class that consistently goes with whale use (1987–2016).
- **Prey delivered from the Western Scotian Shelf** (modelled *Calanus* biomass × transport, 1999–2016) fits slightly better than transport alone, as a curve that rises from the lowest years and then levels off.
- The support rests largely on a few very poor years (2012, 2013, 2015), and **nothing measured here explains the near-absence of whales after 2016**.

The plain-language reading is in [`docs/findings.md`](docs/findings.md).

## Documents

| Document | Contents |
|---|---|
| [Project page](https://sea-scope.github.io/gmb-narw-foraging/) | the study with its figures, in the order of the 2026 NARWC talk |
| [`docs/findings.md`](docs/findings.md) | what the analysis says, for readers who do not need the statistics |
| [`docs/methods.md`](docs/methods.md) | data, indicators, design and model, with the reason for each choice |
| [`docs/results.md`](docs/results.md) | every result, step by step, with the checks |
| [`R/README.md`](R/README.md) | the pipeline: steps, settings, inputs |

## Layout

| Path | Contents |
|---|---|
| `run_narw.R` | runs the pipeline, steps 01–12 |
| `settings.R` | the path to the SPUE files, which are outside the repo |
| `R/` | the pipeline: `00_settings.R` (run settings) and steps `01`–`12` |
| `inputs/` | public inputs copied from the data-products and particle-tracking repos; [`inputs/MANIFEST.md`](inputs/MANIFEST.md) gives the source and commit of each |
| `docs/` | findings, methods, results |
| `plots/narw/` | figures written by the pipeline |
| `index.html`, `site/img/` | the project page and its figures (served by GitHub Pages) |

## Data terms

The response, right whale sightings per unit effort (SPUE), is computed from North Atlantic Right Whale Consortium (NARWC) survey data. The SPUE files, and the tables the pipeline derives from them, are **not in this repo** and are never committed (`.gitignore`). The figures in `plots/narw/` are included with NARWC's permission. To rerun the analysis you need the SPUE files under the NARWC data-sharing terms.

## Running it

1. **R packages:** dplyr, tidyr, ggplot2, patchwork, mgcv, gratia, nlme.
2. **Data folder.** Set `SEASCOPE_DATA` in `~/.Renviron` to the folder that holds `narw_spue/` (the SPUE files). See `settings.R`.
3. **Run.** Open `gmb-narw-foraging.Rproj` (scripts run from the repo root), then `source("run_narw.R")`. Each step reads the files the earlier steps wrote, so any step can also be run on its own.
4. **Sensitivity runs.** Edit `R/00_settings.R` as its header describes, then rerun 01 and 06–12. Their outputs go to subfolders named by the run tag.

## Related repositories

- [`gom-plankton-data-products`](https://github.com/sea-scope/gom-plankton-data-products): DFO *Calanus* biomass, satellite SST and chlorophyll, and the Continuous Plankton Recorder index used here.
- [`gom-particle-tracking`](https://github.com/sea-scope/gom-particle-tracking): the connectivity and retention tables used here, from FVCOM particle tracking. Two of its retention scripts read this repo's `data/narw/prepared/`, so keep the two repos side by side.

## Funding

NOAA CINAR (NA24OARX432C008).

**Maintainer:** Cameron Thompson, NERACOOS
