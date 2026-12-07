# Curlew wintering index

`curlew_webs_index.R` turns the monthly Wetland Bird Survey (WeBS) counts of wintering Curlew on Alderney into an annual index, fits its trend from 2021 and gives the favourable status shown as the Curlew row of Figure 5.

| Output | Report |
|---|---|
| `curlew_status.csv` - trend, 95% CI and favourable status, read by `seabird_pva.R` for the chart | Figure 5 |
| `curlew_webs_index.csv` - collated index and 95% CI for each winter | |
| `plots/curlew_webs_index.png` - index and trend line | |

You'll need this file (not included):

| File | Columns |
|---|---|
| `data/WeBs_raw_data.csv` | SITE_ID, SITE_NAME, CALENDAR_YEAR, MONTH, SPECIES, COUNT |

Run from `seabirds/`, before `seabird_pva.R`. Before running, set `root` to the folder with `data/`. Outputs are saved to `out/`, next to the seabird outputs.

Packages: dplyr, tidyr, ggplot2, mgcv

## Method

This adapts the rbms/UKBMS phenology index to monthly counts.

1. The winter runs July to March, with January to March counted in the previous year's winter. Any WeBS record at a site in a month counts as a visit, and Curlew counts are zero-filled across all visits.
2. A GAM on the monthly totals gives the expected share of the winter total in each month.
3. For each site and winter, the total count is divided by the share of the season that was surveyed, which corrects for missed months. A site needs at least 3 months and 20% of the season.
4. A Poisson GLM of the site indices on year and site gives the collated index, the mean prediction per year. Sites are resampled 999 times for the 95% CI of each year.
5. The trend is a linear model of the log index on year from 2021, when the current network of 7-10 sites began. Before that the sites surveyed changed from year to year. The annual % change and its 95% CI set the favourable status (see the [top-level README](../../README.md#favourable-status)).

The LOAC isn't assessed. The index isn't projected forward, and the 3-generation window goes back before the WeBS series starts.

## Caveats

- The trend rests on 5 winters (2021-2025), so its CI is wide.
- The trend CI comes from the linear model only and doesn't include the bootstrap uncertainty in each year's index.
- Winter 2025 had no February or March 2026 counts when this was run, so its site indices lean on the phenology correction.
