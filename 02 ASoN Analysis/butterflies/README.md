# Butterfly trends and indicator

`butterflies_analysis.R` works out the trend and favourable status of Alderney's butterfly species from the transect (Pollard walk) counts, 2013-2025, and draws the multi-species indicator in Figure 1. It uses the UKBMS phenology-based abundance index from the `rbms` package.

| Output | Report |
|---|---|
| `Alderney_Butterflies_2013_2025_MSI.png` - multi-species indicator with 95% CI | Figure 1 |
| `Alderney_Butterflies_2013_2025_favourable_status.csv` - trend, % change and favourable status for each species | |
| `Alderney_Butterflies_2013_2025_MSI_status.csv` - trend and favourable status for the indicator | |
| `Alderney_Butterflies_2013_2025_trend_by_status_crosstab.csv` - trend class against favourable status | |
| `Alderney_Butterflies_2013_2025_highlight_species.png` - species with strong or moderate trends | |
| `species_plots/` - index plot for each species | |
| `Alderney_Butterflies_2013_2025_index_values.rds` - full results object | |

The main script sources these helper files:

| File | What it does |
|---|---|
| `flight_curve_mod.R`, `get_nm_mod.R`, `fit_gam_mod.R` | Modified versions of the rbms flight curve functions that fit all years in one GAM |
| `workshop_functions.R` | Trend, indicator and bootstrap helpers, based on the BMS workshop material and BRCindicators |

You'll need this file (not included):

| File | Columns |
|---|---|
| `data/butterflies_data_all.csv` | dataset, location, taxon, date (dd/mm/yyyy), count |

Run from this folder, since the main script sources the helpers from here. Before running, set `root` to the folder with `data/` and `font_dir` to your fonts. Outputs are saved to `300_outputs/`. The 1,000 bootstraps per species take a while.

Packages: magrittr, dplyr, lubridate, mgcv, rbms (from GitHub, `remotes::install_github("RetoSchmucki/rbms")`), ggplot2, data.table, tidyr, reshape2, patchwork, sysfonts, showtext

## Method

1. Records are filtered to the 24 butterfly species listed in the script, from 2013 (the first year with consistent full-site coverage) to 2025. The season is April to September with a weekly time step.
2. Species/site/year combinations are kept if they're modellable, adapted from Clarke & Dennis (2020): the species was seen on at least 6 visits in the year across all sites, with at least 3 individuals at the site that year. Clarke & Dennis use 10 individuals, but that drops migrants like Painted Lady that are spread thinly across seasons. A species needs at least 5 modellable years.
3. A flight curve is fitted for each species with a negative binomial GAM, `COUNT ~ s(week, by = year) + site`. Two dummy sites a year help the fit in sparse years, one with a distance-weighted mean count across years and one with the distance-weighted max. They're only used for the curve and are dropped before any index is worked out.
4. Missing weekly counts are filled in from the flight curve. The site index is the total count divided by the proportion of the flight period sampled.
5. Site indices are combined into one index per year with a weighted GLM (`rbms::collated_index`), with sites bootstrapped 1,000 times. Years with fewer than 3 real sites are dropped, separately in each bootstrap replicate. The index is on a log10 scale centred on 2 (the rbms convention).
6. The trend is a linear regression of the log index on year, fitted to the index and to each bootstrap replicate. The 95% CI of the annual rate comes from the 2.5% and 97.5% quantiles across replicates. % change is given over the full period and over the last 10 years.
7. Favourable status uses the six framework categories, based on the annual rate and its bootstrap CI (±5%/yr band, see the [top-level README](../README.md#favourable-status)). A species needs at least 5 modelled years to get a status. The limit of acceptable change is a decline of 30% or more over 10 years (IUCN VU A4).
8. The multi-species indicator is the geometric mean of the species' indices, rescaled to 100 in the first year (BRCindicators method), with bootstrap CIs carried through from the species. It gets its own trend and status. Species with no year meeting the 3-site minimum are left out.

The index method comes from [`rbms`](https://github.com/RetoSchmucki/rbms) (Schmucki et al.) and the UKBMS.

## Credits

`butterflies_analysis.R` is based on code by Matt Lewis, adapted by Leah Smith. The flight curve helpers (`flight_curve_mod.R`, `get_nm_mod.R`, `fit_gam_mod.R`) are Matt Lewis's modified versions of the `rbms` functions.
