# Replication package: How Likely Is an Inflation Disaster? A Comment

Jean-Paul Renne, Sophie Guilloux-Nefussi, Magali Marx and Sarah Mouabbi.

This package reproduces the comment's integrated monthly inflation–consumption
model, the option and survey comparisons, and the supplementary theoretical
calculations. Start with `main.R`; the implementation and supplied inputs are
in `replication/`.

## Run the replication

R 4.x, a C++ toolchain for Rcpp, and Python 3 are required. Install:

```r
install.packages(c("Rcpp", "RcppEigen", "haven", "readxl", "ragg"))
```

From the project directory, run `source("main.R")` in R, or:

```sh
Rscript main.R
```

This refilters the reference estimate, verifies its moments and uncertainty
calculations, and regenerates all **23 figure PDFs** used in the comment, replies and supplementary technical note. It also regenerates the monthly-model table fragments, the elementary
iid/persistent illustration, the threshold audit and the historical-scalar
comparison. No data are downloaded. The first run compiles the Rcpp kernels;
later runs reuse a local compilation cache.

The reference specification has 14 common parameters and three filtered factors
over all 166 U.S. months, January 2011–October 2024. It targets nominal
payment-forward spot distributions at five and ten years, physical PDS/SMP
inflation probabilities and delayed CPI. All market annual forward distributions
are excluded from estimation. Unit IES is maintained; risk aversion is estimated
at 7.78253887991 conditional on U.S. JST consumption moments for 1870–2017.
High-inflation amplitude and consumption loss are independent conditional on an
event, sharing its ARG-driven count. Inflation outcomes are continuous; time is
monthly.

Main risk-adjustment figures report **P / real payment-forward Q**, although the
estimation targets nominal probabilities. Nominal-denominator ratios are separate
comparisons in the supplementary technical note. The 5y5y event concerns average inflation in months 61–120
and payment at month 120; it is not the average of annual forward probabilities.
The code evaluates nominal, real and HRR-adjusted annual objects with their
separate pricing weights.

## Reproduction levels

```sh
Rscript main.R --validate   # fresh filtering, transforms and numeric checks
Rscript main.R --figures    # regenerate plots and tables from supplied results
Rscript main.R --inference  # rederive scores, robust/filter intervals and inputs
Rscript main.R --prepare    # rebuild nominal spot/annual observations from DTA
Rscript main.R --estimate   # targeted nlminb / Nelder–Mead / nlminb estimation
Rscript main.R --bounds     # recompute supplementary monthly linear programs
Rscript main.R --historical # rederive historical scalar inference and bootstraps
Rscript main.R --supplementary # optional saved-MAT fit illustration check (R.matlab)
```

After `--estimate`, inspect the local solution and run `--inference` followed by
`--figures`. Re-estimation changes the stored reference and is not the default
reproduction mode. Inference uses centered monthly scores, a 12-lag Bartlett
Newey–West sandwich (with White, 6- and 18-lag sensitivities), and a first-order
Hamilton parameter-and-filtering calculation. Parameter perturbations refilter
the whole sample. Historical JST moments are held fixed; their sampling
uncertainty is a proposed extension, not included in the reported bands.

## Outputs and manuscript mapping

Generated figures and table fragments: `replication/paper/results/Figures/`.
Checks and session information: `replication/validation/`, `replication/model/validation/` and
`replication/paper/validation/`.

`replication/reference/manuscript/` contains the reference figures and table fragments.
`replication/reference/document_versions.json` identifies the paper and replies checked
for this release by their SHA256 hashes. `replication/reference/artifacts.json` inventories
the 23 figures; `replication/reference/provenance.json` records the numerical source files.
The paper's main figures are:

1. HRR physical tails versus inflation surveys.
2. Model and HRR real spot-distribution errors.
3. Real P/Q at 5y spot, 10y spot and 5y5y, with 95% model bands; PDS/SMP-to-option
   ratios are shown at 5y where available at 3% and 3.5%.
4. Physical probabilities at a common strict 4% cutoff.
5. Model consumption risks, recession surveys and NYFed GDP Q50−Q10.

`replication/reference/technical_note/Technical_note.pdf` supplies complete
probability allocations and monthly bounds, implementation details, alternative
estimation-target plots and earlier consumption calibrations. The comment keeps
a concise identification construction and the complete monthly-model proofs.
The unreconciled Online Appendix fit illustration is briefly recorded in the
comment; Section S6 of the technical note gives the full replication check.
It is distinct from spot and excluded annual fit diagnostics.
Section S7 records the source audit of threshold bins, aggregation and common
risk multipliers; the comment presents their statistical and economic implications.
The threshold audit distinguishes 61 U.S. discrepancies under the published
labels from 16 violations after correcting the spot aggregation at 4%.
The supplementary LP bounds and elementary illustrations use their stated
HRR-based loss restrictions; they are not confidence intervals for the monthly
model. They do not put the historical 35.6% frequency into its likelihood.
Table fragments and their document/number mapping are in
`replication/reference/tables/` (`index.json`). Alternative calibration objects
are in `replication/reference/alternative_calibrations/`. The figure inventory
records which of the three accompanying documents uses each asset.

## Data and scope

- HRR option distributions and historical bootstrap inputs: `replication/data/HRR/`.
  Source: <https://r2rsquaredlse.github.io/web-inflationdisasters/>. The package
  takes HRR's option extraction as given; it does not refit their option surface.
- The archived physical-survey/CPI panel and missing-data pattern are supplied in
  `replication/model/inputs/`. No survey probabilities are filled in before their first
  observation. CPI enters with a two-month release delay. PDS/SMP sources:
  <https://www.newyorkfed.org/markets/market-intelligence>.
- U.S. JST real consumption-per-capita levels for 1870–2017 accompany the moment
  targets. Validation recalculates annual and overlapping five-year moments.
  Source: <https://www.macrohistory.net/database>.
- Activity comparison: NYFed Outlook-at-Risk quantiles (snapshot downloaded
  23 November 2026), from which Q50−Q10 is calculated, plus median PDS/SMP
  recession probabilities. These are not the original empirical series from
  Adrian et al. or Adams et al. directly. NBER recessions are shaded.
  Source: <https://www.newyorkfed.org/research/policy/outlook-at-risk>.

Country-resampling ranges for HRR's scalar use a fixed seed and are
sampling-design sensitivity ranges. Survey-disagreement bands use independent
option-derived denominators, holding option error fixed, not the fitted model Q.
Their interpretation differs from the model's conditional confidence intervals.

## License

Original code uses the repository's MIT license. Upstream HRR, JST and survey data
retain the terms of their original sources. See `LICENSE`.
