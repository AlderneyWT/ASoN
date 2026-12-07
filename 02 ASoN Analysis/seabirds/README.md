# Seabird status and PVA

`seabird_pva.R` assesses each monitored seabird population on Alderney. It works out favourable status from the count trend, runs a population viability analysis (PVA) for the chance of a 30% or greater decline, sets the Limit of Acceptable Change (LOAC), and draws the status chart in Figure 5.

| Output | Report |
|---|---|
| `plots/seabird_status_chart.png` - annual % change and 95% CI for each population, coloured by favourable status | Figure 5 |
| `pva_summary.csv` - one row per population and scenario, with the trend, status, PVA and LOAC results. `Headline` marks the row used in the report | |
| `pva_all_curves.csv` - chance of a 30% decline by years ahead | |
| `pva_params_used.csv` - every parameter used | |
| `plots/` - decline probability plot for each population | |

The subfolders hold the other seabird analyses:

| Folder | Analysis | Report |
|---|---|---|
| [`curlew/`](curlew/) | Curlew wintering index, the waterbird row of Figure 5 | Figure 5 |
| [`gannets/`](gannets/) | Gannet bird flu (HPAI) impact and recovery | Figure 6 |
| [`puffins/`](puffins/) | How often a puffin wreck could happen before a 30% decline becomes likely | Figure 7 |

You'll need these files (not included):

| File | Columns |
|---|---|
| `data/pva_input_counts_corrected.csv` | Species, Series, Year, Count |
| `data/pva_input_productivity_corrected.csv` | Species, Prod_key, Year, BS, Used (TRUE/FALSE) |

Both files were checked against the AWT annual reports, with every change from the raw records logged.

Run everything from this folder. Run `curlew/curlew_webs_index.R` first so the curlew row is on the chart, then `seabird_pva.R`, then the puffin and gannet scripts, which read `pva_summary.csv`. Before running, set `root` to the folder with `data/` and `font_dir` to your fonts. Outputs are saved to `out/`.

Packages: dplyr, readr, ggplot2, MASS, mgcv, sysfonts, showtext

## Populations

PVA and status: Gannet (Les Etacs and Ortac), Puffin, Fulmar, Ringed Plover, Shag, Lesser Black-backed Gull (Burhou and Alderney), Herring Gull and Common Tern.

Trend only: Great Black-backed Gull, as there's no age-specific survival for it in the Natural England lookup.

Not assessed: Guillemot and Razorbill (under 5 years of consistent counts), Storm Petrel (ringing index only, not a count of pairs) and Herring Gull on Burhou (one count year).

## Count series

- Any survey year with a partial colony count is dropped.
- Puffin burrow (AOB) and raft counts are averaged within each year. They're treated as matching indices of pairs, with one bird on the water while its mate is in the burrow.
- Shag is the Round Island Survey maximum, 2014-2025. 2024 is left out because too few visits after the storm could pick up re-laying.
- Fulmar leaves out 2016, which looks like an unflagged partial count.
- Ringed Plover runs from 2010. 2014 is left out (partial count) and 2016 has no count.
- The gull series on Alderney and its islets start in 2019. Burhou is kept separate.
- Common Tern takes the largest count each year across the names its one colony has been recorded under. Zero years are kept.

## Method

### Count trend and favourable status

A negative binomial GLM, `count ~ year`, is fitted to each full series. It falls back to Poisson if the NegBin doesn't converge or theta is degenerate. The slope gives the annual % change and its 95% profile likelihood CI, which set the favourable status (±5%/yr band, see the [top-level README](../README.md#favourable-status)). This is the status reported.

Three checks run alongside and don't change the status. The first is a random-walk trend (Dennis et al. 1991). The GLM treats each year's deviation as independent and the PVA treats it as lasting, so if both give the same category the status doesn't depend on that assumption. The second is the same GLM over the last 10 years or one generation, whichever is shorter. The third is a GAM smoother for the direction of the last 5 years.

### Demographic growth rate

Survival is from the Natural England Seabird PVA Tool lookup ("National" rows), with the annual rate repeated for multi-year age classes. Age at first breeding (AFB) is from the same tool. Breeding success is local where there's usable data and national otherwise. Ringed Plover isn't in the lookup, so its rates come from Bird et al. (2020) and Pienkowski (1984).

λ is the dominant eigenvalue of the age-structured life cycle, with recruitment delayed to AFB (Leslie 1945, Caswell 2001). The PVA uses the stochastic growth rate, r = log(λ) - σ²_vr/2 (Lewontin & Cohen 1969, Tuljapurkar 1982), where σ²_vr is the vital-rate variance below.

### Process variance

The headline σ² comes from the slope method (Holmes 2004). The squared log change between every pair of counts is regressed on the gap between them, for gaps up to half the series length. A lasting change grows with the gap and a one-year dip that recovers doesn't, so the slope picks out the lasting (process) variance.

It's never allowed below the vital-rate σ², which is the year-to-year variance in survival and breeding success weighted by how sensitive λ is to each. The vital-rate σ² is also run as the optimistic sensitivity. The Dennis et al. (1991) σ², which treats every change as lasting, is the precautionary sensitivity.

### Checking the demographic model

The demographic growth rate is tested against the 95% CI of the count trend.

| Outcome | Condition | Headline projection |
|---|---|---|
| Validated | Inside the CI, and the CI is no wider than 10 percentage points | Demographic |
| Not validated | Outside the CI | Count trend |
| Not testable | Inside the CI, but the CI is wider than 10 points | Count trend (demographic also reported) |

### Projection and decline probability

The projection is density independent with no carrying capacity (Morris & Doak 2002), since the series are too short to detect density dependence (Dennis & Taper 1994). The uncertainty in r is carried through as a population prediction interval (Dennis et al. 1991, Sæther et al. 2000):

    log(N_t / N_0) ~ Normal(r·t, σ²·t + se_r²·t²)
    P(30% decline by t) = Φ((log 0.7 - r·t) / sqrt(σ²·t + se_r²·t²))

This is worked out exactly at 10 years and over the assessment window, which is 10 years or 3 generations, whichever is longer. Generation lengths are from Bird et al. (2020). The PVA status classifies the projected annual change and its 95% prediction interval into the same six categories. It's supplementary to the count trend status.

### Limit of Acceptable Change

The LOAC follows IUCN VU A4 and uses the monitoring data only. It's breached if the counts have already fallen 30% or more over the window, or if the trend projects a 30% decline even at the upper end of its CI. It's a possible breach if only the central trend projects it. Otherwise it's not breached.

## Caveats

- The vital-rate SDs include sampling error, which inflates σ²_vr. That makes the floor on σ² precautionary.
- The decline probability is proportional and doesn't depend on current N. Chance births and deaths in very small colonies aren't modelled, so the risk is understated for very small colonies like Ringed Plover.
- The GLM CIs assume independent yearly deviations. If deviations persist the CIs are too narrow, which is what the random-walk columns (`RW_*`) check.
- Projections over 3 generations (up to 76 years) go well beyond the length of the count series.
