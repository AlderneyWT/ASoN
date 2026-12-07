# Alderney State of Nature 2026

R code behind the *Alderney State of Nature 2026* report by Alderney Wildlife Trust (AWT). It covers the favourable status and Limit of Acceptable Change (LOAC) assessments for seabirds, butterflies, moths and Grey Seals, and the charts for the rest of the report.

This is code only. No survey data or outputs are included (see [Data](#data)).

## Contents

| Folder | Analysis | Method | Report |
|---|---|---|---|
| [`seabirds/`](seabirds/) | Status and population viability analysis (PVA) for all assessed seabird and waterbird populations | Negative binomial GLM count trend for favourable status, and a stochastic count-based PVA for the chance of a 30% or greater decline over 3 generations (LOAC) | Figure 5 |
| [`seabirds/gannets/`](seabirds/gannets/) | Northern Gannet HPAI (avian influenza) impact and recovery time | Observed 2021-2023 change, and projected recovery to the 2021 count under three growth rates | Figure 6 |
| [`seabirds/puffins/`](seabirds/puffins/) | Atlantic Puffin, how often a wreck could happen before a 30% decline becomes likely | Stage-structured stochastic projection with simulated wrecks | Figure 7 |
| [`seabirds/curlew/`](seabirds/curlew/) | Eurasian Curlew wintering index (the waterbird row of Figure 5) | Phenology-corrected WeBS index and log-linear trend | Figure 5 |
| [`butterflies/`](butterflies/) | Butterfly species trends and multi-species indicator, 2013-2025 | UKBMS/rbms phenology-based abundance indices with bootstrapped trends | Figure 1 |
| [`moths/`](moths/) | Moth species trends and community indicator, 2022-2025 | TRIM (rtrim) indices and trends, geometric mean community indicator | Figure 2 |
| [`grey_seals/`](grey_seals/) | Grey Seal spring haul-out trend, 2019-2025 | Negative binomial GLM on the annual maximum count for favourable status | Figure 8 |

These folders make the report's other figures and summary stats. They compile or chart the data and don't fit a status model.

| Folder | Contents | Report |
|---|---|---|
| [`slow_worms/`](slow_worms/) | Refuge survey data compiled for 2015-2025, layers for the QGIS presence map, and Vau du Saou naive occupancy | Figures 3 and 4 |
| [`eelgrass/`](eelgrass/) | Eelgrass extent and nutrient ratio charts | Figures 12 and 14 |
| [`abc_records_summary/`](abc_records_summary/) | Records held by the Alderney Biodiversity Centre, by year and taxonomic group | Figure 19 |

## Assessment framework

Each population is assessed against AWT's ASoN framework, *Assessing Favourable Status and Limits of Acceptable Change* (2025), which is summarised in the report's Methods appendix.

### Favourable status

Favourable status comes from the estimated annual rate of change and its 95% confidence interval. A ±5%/yr band sets how confident the classification is:

| Trend estimate | 95% CI | Status |
|---|---|---|
| Increase (≥ 0) | excludes 0 | Favourable (very confident) |
| Increase | spans 0, lower bound ≥ -5%/yr | Favourable (somewhat confident) |
| Increase | spans 0, lower bound < -5%/yr | Favourable (uncertain) |
| Decline (< 0) | spans 0, upper bound > +5%/yr | Unfavourable (uncertain) |
| Decline | spans 0, upper bound ≤ +5%/yr | Unfavourable (somewhat confident) |
| Decline | excludes 0 | Unfavourable (very confident) |

### Limit of Acceptable Change

The LOAC follows IUCN Red List criterion VU A4: a projected or suspected reduction of 30% or more over 10 years or 3 generations, whichever is longer.

The trend model differs between taxa (a count GLM and PVA for seabirds and seals, phenology-corrected abundance indices for butterflies, and TRIM for moths). Each folder's README explains its own method.

## Data

No data is included. The survey records and input files are held by AWT. Each folder's README lists the files its scripts need and where they should go.

## Running the code

Each README says which folder to run its scripts from (for example, the seabird scripts run from `seabirds/`). Scripts that need a data or font folder have a short "edit before running" block near the top. Data paths default to the working directory, and the font path is a placeholder.

The figures use the Adelle font, loaded with `sysfonts::font_add()`. Adelle is a commercial font so it isn't included. Point `font_add()` at your own copy or swap in a different font.

Each README lists the packages it needs. All are on CRAN except `rbms`, which the butterfly scripts use:

```r
remotes::install_github("RetoSchmucki/rbms")
```

## Credits

- The butterfly analysis is based on code by Matt Lewis, adapted by Leah Smith. It uses Matt Lewis's modified versions of functions from the [`rbms`](https://github.com/RetoSchmucki/rbms) package (Schmucki et al. 2016) and the UKBMS methods.
- The trend and indicator helpers used for butterflies and moths are based on the [BMS workshop material](https://butterfly-monitoring.github.io/bms_workshop/) and [BRCindicators](https://biologicalrecordscentre.github.io/BRCindicators/articles/vignette.html).
- Seabird survival, age at first breeding and national breeding success values come from the Natural England Seabird PVA Tool lookup tables (Searle et al. 2019). Generation lengths are from Bird et al. (2020).

## References

Works cited in the scripts and READMEs.

- Abadi, F., Gimenez, O., Arlettaz, R. & Schaub, M. (2010) An assessment of integrated population models: bias, accuracy, and violation of the assumption of independence. *Ecology* 91: 7-14.
- Bird, J.P., Martin, R., Akçakaya, H.R., Gilroy, J., Burfield, I.J., Garnett, S.T., Symes, A., Taylor, J., Şekercioğlu, Ç.H. & Butchart, S.H.M. (2020) Generation lengths of the world's birds and their implications for extinction risk. *Conservation Biology* 34: 1252-1261.
- Caswell, H. (2001) *Matrix Population Models: Construction, Analysis, and Interpretation*. 2nd edn. Sinauer Associates, Sunderland, MA.
- Clarke, H.E. & Dennis, E.B. (2020) A new method for calculating butterfly abundance trends for small regional areas. *Journal of Insect Conservation* 24: 779-790.
- Dennis, B., Munholland, P.L. & Scott, J.M. (1991) Estimation of growth and extinction parameters for endangered species. *Ecological Monographs* 61: 115-143.
- Dennis, B. & Taper, M.L. (1994) Density dependence in time series observations of natural populations: estimation and testing. *Ecological Monographs* 64: 205-224.
- Holmes, E.E. (2001) Estimating risks in declining populations with poor data. *Proceedings of the National Academy of Sciences* 98: 5072-5077.
- Holmes, E.E. (2004) Beyond theory to application and evaluation: diffusion approximations for population viability analysis. *Ecological Applications* 14: 1272-1293.
- Jenouvrier, S., Barbraud, C. & Weimerskirch, H. (2003) Effects of climate variability on the temporal population dynamics of southern fulmars. *Journal of Animal Ecology* 72: 576-587.
- Lande, R., Engen, S. & Sæther, B.-E. (2003) *Stochastic Population Dynamics in Ecology and Conservation*. Oxford University Press, Oxford.
- Laurenson, K., Wood, M.J., Birkhead, T.R., Priestley, M.D., Sherley, R.B., Fayet, A.L., Guilford, T., Hatchwell, B.J. & Votier, S.C. (2025) Long-term multi-species demographic studies reveal divergent negative impacts of winter storms on seabird survival. *Journal of Animal Ecology* 94: 139-153.
- Leslie, P.H. (1945) On the use of matrices in certain population mathematics. *Biometrika* 33: 183-212.
- Lewontin, R.C. & Cohen, D. (1969) On population growth in a randomly varying environment. *Proceedings of the National Academy of Sciences* 62: 1056-1060.
- Morris, W.F. & Doak, D.F. (2002) *Quantitative Conservation Biology: Theory and Practice of Population Viability Analysis*. Sinauer Associates, Sunderland, MA.
- Pannekoek, J. (2001) *TRIM 3 Manual (TRends & Indices for Monitoring data)*. Available at: http://www.ebcc.info/trim.html
- Pienkowski, M.W. (1984) Breeding biology and population dynamics of Ringed Plovers *Charadrius hiaticula* in Britain and Greenland: nest-predation as a possible factor limiting distribution and timing of breeding. *Journal of Zoology* 202: 83-114.
- Sæther, B.-E., Engen, S., Lande, R., Arcese, P. & Smith, J.N.M. (2000) Estimating the time to extinction in an island population of song sparrows. *Proceedings of the Royal Society B* 267: 621-626.
- Schaub, M. & Abadi, F. (2011) Integrated population models: a novel analysis framework for deeper insights into population dynamics. *Journal of Ornithology* 152 (Suppl. 1): 227-237.
- Schmucki, R., Pe'er, G., Roy, D.B., Stefanescu, C., Van Swaay, C.A.M., Oliver, T.H., Kuussaari, M., Van Strien, A.J., Ries, L., Settele, J., Musche, M., Carnicer, J., Schweiger, O., Brereton, T.M., Harpke, A., Heliölä, J., Kühn, E. & Julliard, R. (2016) A regionally informed abundance index for supporting integrative analyses across butterfly monitoring schemes. *Journal of Applied Ecology* 53: 501-510.
- Searle, K., Mobbs, D., Daunt, F. & Butler, A. (2019) *A Population Viability Analysis Modelling Tool for Seabird Species*. Natural England Commissioned Report NECR274. Natural England, Peterborough.
- Tuljapurkar, S.D. (1982) Population dynamics in variable environments. III. Evolutionary dynamics of r-selection. *Theoretical Population Biology* 21: 141-165.
- Wedd, D. (2008) *Macro-Moth List*. Available at: http://www.flora.org.gg/Macro-Moth%20List.htm

## Licence

MIT, see [LICENSE](../LICENSE).
