# ABC records summary

`abc_records_summary.R` summarises the biological records held by the Alderney Biodiversity Centre (ABC), Alderney's Local Environmental Records Centre.

| Output | Report |
|---|---|
| `1_species_by_taxa_donut.png` - species by taxonomic group | |
| `2_records_by_year.png` - records submitted per year, 2015-2025 | Figure 19 |

You'll need this file (not included):

| File | Columns |
|---|---|
| `all_records.csv` | Full ABC records export. Uses `Species group`, `Species` and `Date` (dd/mm/yyyy, or a range like "dd/mm/yyyy to dd/mm/yyyy") |

Before running, set `root` to the folder with the csv and `font_dir` to your fonts. Charts are saved to `out/`.

Packages: tidyverse, scales, showtext, sysfonts, ggtext
