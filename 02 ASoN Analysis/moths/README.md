# Moth trends and community indicator

`moths_analysis.R` works out the trend and favourable status of each moth species caught in the light traps, 2022-2025, and builds the community abundance indicator in Figure 2. It uses TRIM (`rtrim`).

| Output | Report |
|---|---|
| `moth_community_indicator.png` - community indicator with 95% CI | Figure 2 |
| `moth_community_indicator.csv` - indicator values by year | |
| `moth_community_status.csv` - trend and favourable status for the indicator | |
| `moth_species_trends.csv` - trend, favourable status and traits for each species | |
| `moth_key_species_status.csv` - status of the 8 key species, or "Cannot assess" if there aren't enough records yet | |
| `key_species/` - index plot for each key species that could be modelled | |

You'll need these files (not included):

| File | Columns |
|---|---|
| `raw/consistent_traps_corrected.csv` | Species, Species.group, Date (dd/mm/yyyy), Coords. (e.g. 49.714N 2.200W), Count, Method |
| `raw/species_inclusion_decisions.csv` | SPECIES, decision (KEEP, OMIT or USER_CHECK) |
| `favourable status/species_ecological_traits_updated.csv` | Species, Residency, plus any other trait columns to carry into the species table |

The trap file holds the records from the two consistently run traps, at Essex Farm and Au Soleil, compiled from the Alderney moth records and the Garden Moth Scheme forms. The inclusion list leaves out most micro-moths, grass moths that need microscopy to identify, and a few pyralids that have only been recorded consistently in recent years. That way the trends follow the moths and not changes in recording effort. Residency (Resident, Immigrant or Uncertain) comes from Wedd (2008).

Run from this folder, since the script sources `workshop_functions.R` from here. Before running, set `root` to the folder with the input files and `font_dir` to your fonts. Outputs are saved to `out/`.

Packages: dplyr, lubridate, data.table, ggplot2, rtrim, reshape2, sysfonts, showtext

## Method

1. Records are limited to MV light and Robinson traps, March to November, from 2022. 2021 had only one trap site and a fraction of the effort, so it's left out.
A few names are merged where taxonomy changed or species can't be split.
2. Species marked KEEP or USER_CHECK in the inclusion list are summed by site and year. A species needs records in at least 2 years and at least 2 individuals in total. Empty years at the start or end of a species' run are dropped.
3. The species trend comes from a TRIM linear trend model (`count ~ site + time`, one slope over the whole period). Overdispersion and serial correlation are fixed rather than estimated, as 2 sites and 4 years leave too few degrees of freedom.
4. A second TRIM model with a separate effect for each year gives the annual index and its standard error.
5. Favourable status uses the six framework categories, based on the annual rate and its 95% CI (±5%/yr band, see the [top-level README](../README.md#favourable-status)). A species is flagged if the lower CI is past a 30% decline over 10 years (IUCN VU A4).
6. For the community indicator, 200 lognormal draws are taken per species and year from the TRIM index and standard error. These are combined as a geometric mean (BRCindicators method) and rescaled to 100 in 2022. The indicator gets its own trend and status.
7. The 8 key species are reported separately. Most don't have enough records yet, but they get a trend and plot automatically once they clear the minimum in step 2.

TRIM was used rather than the phenology-based index used for butterflies. That method is built for many sites walked through the season, whereas the moth data are two traps over a short run of years.

Full references are in the [top-level README](../README.md#references).
