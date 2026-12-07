# Gannet bird flu impact and recovery

`gannet_hpai_analysis.R` measures how much the 2022 bird flu (HPAI) outbreak cut Alderney's two gannet colonies, Les Etacs and Ortac, and how long each could take to get back to its 2021 size. It also draws the breeding pairs chart in Figure 6.

| Output | Report |
|---|---|
| `gannet_population_counts.png` - breeding pairs at both colonies, 1999-2025, with the outbreak marked | Figure 6 |
| `gannet_hpai_impact.csv` - change from 2021 to 2023 for each colony and combined | |
| `gannet_hpai_recovery.csv` - recovery year and chance of recovery under each growth rate | |
| `gannet_hpai_recovery_curves.csv` - chance of being back at the 2021 count, by year | |

It uses the same input files as `seabird_pva.R` (see the [seabirds README](../README.md)), `data/pva_input_counts_corrected.csv` and `data/pva_input_productivity_corrected.csv`.

Run from `seabirds/`. Before running, set `root` to the folder with `data/` and `font_dir` to your fonts. Outputs are saved to `out/`.

Packages: ggplot2, MASS, sysfonts, showtext

## Method

There's no mark-recapture data for Alderney's gannets, so everything is based on the counts, which run from 1999.

The impact is the observed change from the last count before the outbreak (2021) to the first one after (2023). As a check, the 2023 count is also compared with the 2021 count grown for two years at the pre-outbreak rate.

Recovery means a colony is back at its 2021 count. It's projected from the 2025 count under three growth rates:

| Route | Growth rate |
|---|---|
| A, demographic | Stochastic growth rate from the life cycle, using breeding success from before the outbreak, as in `seabird_pva.R` |
| B, pre-outbreak trend | NegBin GLM slope on the 1999-2021 counts |
| C, post-outbreak rate | The growth from 2023 to 2025. This is the one in the report |

Projections are density independent with no carrying capacity, over 3 generations (45 years, to 2070). The chance of being back at the 2021 count in each year is worked out exactly from the population prediction interval, as in `seabird_pva.R`. Process variance comes from the pre-outbreak counts (slope method), with the vital-rate variance as a floor. The recovery year is the first year that chance reaches 0.5.

## Caveats

- Route C rests on a single two-year gap. Ortac's growth since the outbreak is well above the fastest a closed colony could manage, even if every pair fledged a chick. The likeliest cause is new breeders taking up nest sites left empty by the outbreak, which is a one-off. So Ortac's recovery year is optimistic.
- The chance of recovery is the chance of being at or above the 2021 count in that year, not of having reached it at any point before.
