# Slow worm refuge surveys

`slowworm_refuges.R` summarises the slow worm (*Anguis fragilis*) refuge surveys from 2015, 2019, 2021 and 2025. The report gives slow worms a status of Data Deficient, so this is a descriptive summary rather than a trend model.

| Output | Report |
|---|---|
| `occupancy_summary.csv` - refuges surveyed and occupied by site and year | Occupancy figures in the text |
| `chart_vds_trend.png` - Vau du Saou naive occupancy | Figure 4 |
| `all_refuges_combined.gpkg` and `occupied_refuges_all_years.gpkg` - refuge layers for QGIS | Figure 3 |

The Figure 3 map was made in QGIS from the two refuge layers, plus a separate layer of casual sightings that isn't part of this code.

You'll need this file (not included):

| File | Columns |
|---|---|
| `slowworm_refuges.csv` | One row per refuge per survey year: `year`, `site`, `site_full`, `refuge_id`, `lon`, `lat` (WGS84), `occupied` (0/1), `juvenile` (0/1, 2019 only), `habitat` (2015 only) |

Before running, set `root` to the folder with the csv and `font_dir` to your fonts. Outputs are saved to `out/`.

Packages: sf, tidyverse, scales, showtext, sysfonts

## Notes

- The csv combines four years of survey data that were recorded in different formats. The 2021 records had no site field, so refuges were assigned to Alderney Community Woodland or Longis Reserve by longitude.
- Naive occupancy is occupied refuges divided by refuges surveyed. Survey season, refuge material and effort differ between years, so changes in the Vau du Saou figures are possible fluctuation rather than a confirmed trend.
- Vau du Saou wasn't surveyed in 2021. That year covered Alderney Community Woodland and Longis Reserve, with no detections.
- Juveniles found under refuges in 2019 are evidence of breeding.
