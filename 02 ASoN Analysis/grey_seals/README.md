# Grey seal haul-out trend

`grey_seal_trend_analysis.R` estimates the trend in Grey Seals hauled out on Alderney in late April and May, classifies it using the favourable status framework and draws Figure 8. It uses the same negative binomial GLM as the seabird count trends.

| Output | Report |
|---|---|
| `grey_seal_may_trend.png` - annual max count with fitted trend and 95% CI | Figure 8 |

The trend, CI, p-value, status and the 2018 sensitivity check are printed to the console.

You'll need this file (not included):

| File | Columns |
|---|---|
| `grey_seal_may_counts.csv` | `year`, `count` (annual max), `survey_date`, `primary` (TRUE if used in the main model) |

The counts are annual maxima taken from the individual animal records in AWT's grey seal survey data (2014-2025).

Before running, set `root` to the folder with the csv and `font_dir` to your fonts. The chart is saved to `results/plots/`.

Packages: dplyr, ggplot2, MASS, sysfonts, showtext

## Method

1. Only dedicated, coordinated boat counts of hauled-out seals in late April and May (the spring post-moult period) are used. Where a year has more than one survey, the highest count is taken as the best-conditions estimate. That gives counts for 2019 and 2021-2025. 2018 is left out because it only has one incidental record, and there was no survey in 2020 (COVID).
2. The trend is a negative binomial GLM, `count ~ year` with year centred. If it doesn't converge or theta is degenerate it falls back to Poisson. Annual % change is (exp(b) - 1) x 100, with a 95% profile CI.
3. Favourable status is one of the six framework categories, based on the annual % change and its CI (±5%/yr band). See the [top-level README](../README.md#favourable-status).
4. As a sensitivity check the model is refitted with 2018 included.
