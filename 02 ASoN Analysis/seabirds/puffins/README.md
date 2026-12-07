# Puffin wreck frequency

`puffin_wreck_analysis.R` asks how often a wreck like the 2013-14 winter storms could hit the Burhou puffin colony before a 30% decline over 3 generations becomes likely. It also draws the burrow and raft counts chart in Figure 7.

| Output | Report |
|---|---|
| `puffin_population_counts.png` - burrow (AOB) and raft counts, 2006-2025, with the 2014 wreck marked | Figure 7 |
| `puffin_headline_summary.csv` - wreck severity, chance of a 30% decline with and without wrecks, and the wreck gaps where a decline becomes possible or likely | Text |
| `puffin_wreck_frequency_threshold.csv` - chance of a 30% decline for each wreck rate and timing | |

It uses `data/pva_input_counts_corrected.csv` and `data/pva_input_productivity_corrected.csv` (see the [seabirds README](../README.md)), `out/pva_summary.csv` from `seabird_pva.R`, and this file (not included):

| File | Columns |
|---|---|
| `data/puffin_burhou_aob_raft.csv` | year, method (AOB or Raft), count |

Run from `seabirds/` after `seabird_pva.R`. Before running, set `root` to the folder with `data/` and `font_dir` to your fonts. Outputs are saved to `out/`. The random seed is fixed, so results repeat exactly.

Packages: dplyr, readr, ggplot2, scales, sysfonts, showtext

## Method

### Why a stage-structured model

Puffins first breed at 5, so a wreck that kills young birds shows up as fewer recruits about 4 years later, not as a drop in the wreck year. A single growth rate can't capture that delay, and the delay matters when wrecks might recur. The model is a forward projection from published rates, so there's nothing to fit.

### Model

- Five stages, pre-breeders aged 1-4 and breeders, in a stage matrix.
- Survival is the same as in `seabird_pva.R`. Rates with an SD (adult, and ages 3-4 and 4-5) are drawn from a Beta distribution every year, since the lookup SDs are year-to-year variation.
- Breeding success is resampled each year from the observed values.
- The model starts from the stable stage distribution, scaled so breeders match the current count.
- There's no density dependence or carrying capacity.
- The model's own variation matches the vital-rate σ². An extra term brings the total up to the headline σ² from `seabird_pva.R`. That σ² already includes the 2013-15 wreck, so with simulated wrecks on top it's partly counted twice, which is precautionary.
- Each run draws one growth-rate offset to carry the uncertainty in r, the simulation version of the prediction interval in `seabird_pva.R`.
- Immigration would only be added if the counts didn't support the demographic model. For puffins they do, so the colony is treated as closed.

### Wrecks

The wreck severity comes from the counts. The 2013 to 2015 change is compared with two-year changes from years without a wreck (20,000 bootstrap draws), and a Beta distribution is fitted to the resulting mortality. Every stage loses the same share in a wreck, as there's no data on which ages are hit hardest.

Annual wreck chances from 0 to 25% are tested with 5,000 runs each, under two kinds of timing at the same average rate. Random timing draws a wreck independently each year, so wrecks sometimes come close together. Regular timing spaces them evenly. Laurenson et al. (2025) found the gap between storms, not just how often they come, affected puffin survival on Skomer.

The result is the chance that breeders end up 30% or more below the current count after 3 generations (and after 10 years). The wreck rate at which this reaches 10% (a decline is possible) and 50% (more likely than not) is reported as an average gap in years. With no wrecks the model should come close to the decline probability from `seabird_pva.R`, and both are in the summary as a check.
