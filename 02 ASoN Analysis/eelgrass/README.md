# Eelgrass charts

`eelgrass_charts.R` makes the two eelgrass (*Zostera marina*) figures in the report.

| Output | Report |
|---|---|
| `zmarina_extent_by_site.png` - bed extent by site | Figure 12 |
| `zmarina_nutrient_ratios.png` - C:N and C:P ratios at Longis Bay and Maggie's Bay | Figure 14 |

You'll need these files (not included):

| File | Columns |
|---|---|
| `zmarina_extent.csv` | `site`, `group`, `extent_m2`, `assessed` (TRUE/FALSE) |
| `zmarina_nutrient_ratios.csv` | `location`, `cn_ratio`, `cp_ratio` (plotted in file order) |

Before running, set `root` to the folder with the csvs and `font_dir` to your fonts. Charts are saved to `out/`.

Packages: tidyverse, scales, showtext, sysfonts
