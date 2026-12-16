# Findings: what the analysis can say about right whales at Grand Manan Basin

*An ecological interpretation of the results. The design is in [`methods.md`](methods.md) and the statistical detail in [`results.md`](results.md).*

## The question

North Atlantic right whales (NARW) used Grand Manan Basin (GMB), in the Bay of Fundy, as a late-summer feeding ground for decades. Their use of it fell sharply from 2010 and they have been nearly absent since 2017. We asked whether the year-to-year ups and downs in whale use, measured as sightings per unit of survey effort (SPUE) in August–September, could be predicted by:

- **upstream supply** of their prey, the copepod *Calanus finmarchicus*, carried into the basin in spring; or
- **local conditions** in the basin: temperature, local prey biomass, and how well the basin holds on to what arrives.

## Available datasets for the analysis

- **Whale use:** one value per year, 1987–2020. SPUE could be binned at smaller increments, e.g. 2 weeks, but for statistical challenges with the datasets we choose to integrate to year. 
- **Transport:** a circulation model with particle tracking tells us, for each spring, what share of the water arriving at the basin came from three source regions: the Western Scotian Shelf, Browns Bank and Jordan Basin. We call this *connectivity*. The same model tells us what share of particles released in the basin are still there four weeks later (*retention*).
- **Prey:** modelled *Calanus* biomass at each source and in the basin (from 1999), and Continuous Plankton Recorder tows on the Western Scotian Shelf (from 1987).
- **Delivered prey:** biomass at the source multiplied by connectivity. We call this *accumulation*.
- **Temperature and chlorophyll** from satellite.

There are 18 to 30 years to work with, depending on the measure. That is a short record for a system with this much going on, and it limits what can be detected.

## What we found

**1. Spring surface transport from the Scotian Shelf is the one thing that consistently goes with whale use.**
In years when more of the water reaching the basin came from the Western Scotian Shelf or Browns Bank, whales used the basin more that summer. Over 1987–2016, whale use was roughly three to four times higher in the highest-transport years than in the lowest. The two source regions rise and fall together, so we cannot say which one matters. Transport from Jordan Basin, which is deeper and later in the season, shows nothing.

**2. Where we can measure delivered prey, it fits a little better than transport alone, and its shape makes biological sense.**
From 1999 we can multiply transport by prey biomass on the Western Scotian Shelf. Whale use rises steeply as delivered prey increases from low levels, and then levels off: beyond a moderate amount, more delivery did not bring more whales. That is the shape expected if whales need prey above some level to make feeding worthwhile and are limited by something else once there is enough. Whale use was more than ten times higher in the good years than in the poorest.

This is a modest improvement over transport alone. The two are close enough that either could be the better description, and delivered prey can only be computed for 18 years.

**3. The relationship does not have a clean threshold.**
We looked for a level of supply below which whale use stays flat and above which it rises. The data do not show one. Whale use rises from the lowest supply we observed, and what the data show is a ceiling, not a floor. A threshold may exist below the range of years we have.

**4. Much of the signal comes from three poor years.**
2012 and 2013 had the lowest transport and delivered prey on record, and almost no whales. 2015 also had very low delivered prey and almost no whales. No single one of these years creates the result: it survives removing any one. But without all three together, the relationship with delivered prey disappears, and without 2012 and 2013 the within-season relationship with transport weakens to the point where we could not claim it. These years fall in or just after the 2008–2012 shift in the Gulf of Maine, when temperature, circulation, prey and whale distribution all changed. So the evidence is largely a contrast between a few collapse years and the rest, and we cannot fully separate "low supply" from "everything else that was different in those years".

**5. Prey biomass on its own, upstream or in the basin, shows no relationship.**
Neither the modelled biomass nor the plankton recorder index tracks whale use from year to year. Biomass only matters once multiplied by transport. Chlorophyll shows no relationship with SPUE.

**6. The plankton recorder combined with transport shows a hump, which we do not interpret.**
Whale use rises with recorder-based delivered energy and then falls at the highest values. The downturn comes from two years. It fails our checks for a consistent direction, and we treat it as unresolved.

**7. Retention is an open question.**
At the annual scale, the years when the basin held on to particles best (2012 and 2013) were the years with almost no whales. Taken at face value that says high retention is bad, which makes little sense on its own. Those are also the two years with the lowest supply, so the two cannot be separated: a basin that retains well is no use if little arrives. This may reflect a single circulation state that both cuts off inflow and traps what is there.

Within a year, where SPUE and retention can be examined in 14 day bins, it points the expected way: whale use is somewhat higher when retention is higher. The effect is weak with all years, and clearer once 2012 and 2013 are set aside. We regard a positive role for retention as plausible but not shown.

**8. Temperature is not a driver.**
Warmer years had fewer whales, but only because temperature rose over the same decades that whale use fell. Once the long-term trend is allowed for, temperature explains nothing.

**9. Nothing explains the absence after 2016.**
From 2017 to 2020, transport and delivered prey were within their normal range. The relationships above predict whale use of a few hundred on our scale; the observed value was close to zero. At the same level of supply, whale use after 2016 was about a tenth of what it had been. Whatever keeps whales away now is not captured by any of these measures.

## How we read this

- **Transport matters, but it may stand for more than prey delivery.** Surface inflow from the Scotian Shelf carries *Calanus*, and it also carries a water mass with its own temperature, stratification and community. The indication that delivered prey is slightly more predictive than transport alone, with a saturating shape, is the a result here that points to prey specifically. It is suggestive, not conclusive.
- **This is an association.** The decline in whale use began in 2010, two years before transport fell to its lowest. Year-to-year changes in transport do not closely track year-to-year changes in whale use. Supply is part of the picture; it does not time the decline.
- **The regime shift is a confound we cannot remove.** Many things changed together around 2010. With one basin and a few decades, a variable that shifted then cannot be told apart from the others.
- **The whales' behaviour changed.** After 2016, SPUE is low but prey supply levels have rebounded to a point that used to support hundreds of sightings. That indicates there are factors outside the basin influencing SPUE: better feeding elsewhere, a change in where the population goes, or a change in the prey field that these measures miss.
- **The nulls are limits of detection, not proof of absence.** With 18 to 30 years, an effect has to be large to be seen. A joint effect of supply, local stock and retention acting over several years could not be estimated from a record this short.

## What would help

- **Prey measured in the basin.** Everything here is upstream supply or a model. Direct measurements of *Calanus* at depth in GMB across good and poor years would test the delivered-prey reading.
- **A second basin or a longer record.** One site and one collapse cannot separate supply from the other changes of 2010–2013.
- **Where the whales went.** The post-2016 absence is the largest feature of the record and none of these measures explains it.
