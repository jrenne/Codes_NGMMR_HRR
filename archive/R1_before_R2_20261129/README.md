# RGNMM replication package

Replication code for the comment **"How Likely Is an Inflation Disaster? A Comment"** by Sophie Guilloux-Nefussi, Magali Marx, Sarah Mouabbi, and Jean-Paul Renne.

The comment revisits the mapping from option-implied risk-neutral inflation distributions to physical inflation tail probabilities in Hilscher, Raviv, and Reis (2025, hereafter HRR). The code implements two exercises:

1. Applying a model-consistent Epstein-Zin change of measure to the real risk-neutral transition matrices stored by HRR.
2. Refitting real risk-neutral transition matrices to HRR's option-implied real risk-neutral probability targets, and then applying the same model-consistent change of measure.

The package also produces the three-date numerical example and the fit diagnostics used in the comment.

## How To Run

Open `Codes_RGNMM_HRR.Rproj` in RStudio and run:

```r
source("main.R")
```

By default, `main.R` uses the stored US and euro-area real-Q estimates and regenerates the figures and tables used in the comment. This is the fastest mode. The first probability-mapping run can take several minutes; subsequent runs use cached probability series and take only a few seconds.

The disaster-probability convention used in the real-Q to physical mapping is selected by:

```r
DISASTER_CALIBRATION <- "five_year_episode"
```

This setting chooses the per-period disaster probabilities so that, conditional on starting in the corresponding extreme inflation state, the probability of at least one disaster over five years equals HRR's episode-level estimates: 35.6% for high inflation and 8.5% for low inflation. Persistence is taken from each fitted transition matrix. The hazards are calibrated under the baseline IES of 1.5 and then held fixed when alternative IES values are displayed. The alternative `"per_period"` setting applies 35.6% and 8.5% in every year spent in an extreme state. This switch affects only the real-Q to physical mapping; it does not re-estimate the real-Q matrices.

To rerun the date-by-date estimation before producing the outputs, set:

```r
REESTIMATE <- TRUE
```

at the top of `main.R`. The estimation is parallelized with the `parallel` package; the number of cores is controlled by:

```r
N_CORES <- 8
```

The baseline date-by-date estimation uses:

```r
NB_LOOP <- 3
NLMINB_ITER <- 20
NM_ITER <- 1000
```

With `REESTIMATE <- TRUE`, `main.R` reports progress by batches of dates and writes temporary `diagnostics_in_progress.csv` files in the relevant output folders. Runtime depends on the machine and number of cores; it is substantially longer than the default reproduction mode.

## Software Requirements

The code is written in R and uses:

```r
library(R.matlab)
library(haven)
library(optimx)
library(parallel)
```

The remaining functions use base R.

## Data Sources

The package is self-contained. The folder `input/` contains upstream data objects from the HRR replication materials and public data files accompanying Hilscher, Raviv, and Reis (2025). The published HRR paper is available at <https://doi.org/10.1093/rfs/hhaf058>. These files are used as inputs and are not re-estimated here.

The HRR public data page is:

<https://r2rsquaredlse.github.io/web-inflationdisasters/>

The input files are:

- `input/results_est_101_US_monthquart.mat`
- `input/results_est_101_EZ_monthquart.mat`
- `input/dists_US.mat`
- `input/dists_EZ.mat`
- `input/USwestimates.dta`
- `input/EZwestimates.dta`

In the scripts:

- `results_est_101_*_monthquart.mat` contains HRR's estimated transition-matrix objects and probability targets. In HRR's convention, the stored `pinew` matrices are associated with the real-risk-neutral `Q` objects. The baseline refit targets the real-risk-neutral 5-year and 10-year binned probabilities stored in `gs.data`; the augmented refit also targets `fs.data`, HRR's eight-bin average of the real-risk-neutral year-on-year forward distributions.
- `dists_*.mat` contains HRR option-implied nominal and real risk-neutral distribution objects.
- `*westimates.dta` contains HRR reported physical probability series.

No external data are downloaded by the scripts. The package reads the files in `input/`, regenerates derived estimates and figures, and writes outputs under `outputs/`.

## Main Outputs

Running `source("main.R")` regenerates:

- `outputs/comment_figures/figure_ratios_HRR.pdf`
- `outputs/comment_figures/real_Q_tail_fit_HRR_RGNMM_gt4.pdf`
- `outputs/comment_figures/figure_ratios_RGNMM.pdf`
- `outputs/comment_figures/P_tail_HRR_quartic_spot_quartic_5y5y.pdf`
- `outputs/comment_figures/RMSE_HRR_HRRrefit_quartic_RGNMM.tex`
- `outputs/three_date_ez_example/three_date_ez_table_rows.tex`

When `REESTIMATE <- FALSE`, the code uses the stored estimates in:

- `outputs/US_real_Q_refit_smooth_row_poly4_finegrid_targets_hightailbin1_tailmoment2_fullsupport_spot_only_lrMean2p5W10_lrExtremeCap20W5_lrExtremeFloor2W5_thetaShrinkW0p01/`
- `outputs/EZ_real_Q_refit_smooth_row_poly4_finegrid_targets_hightailbin1_tailmoment2_fullsupport_spot_only_lrMean2p5W10_lrExtremeCap20W5_lrExtremeFloor2W5_thetaShrinkW0p01/`
- `outputs/US_real_Q_refit_smooth_row_poly4_finegrid_targets_hightailbin1_tailmoment2_fullsupport_fwdproxy_fwdBin1_fwdTail1_lrMean2p5W10_lrExtremeCap20W5_lrExtremeFloor2W5_thetaShrinkW0p01/`
- `outputs/EZ_real_Q_refit_smooth_row_poly4_finegrid_targets_hightailbin1_tailmoment2_fullsupport_fwdproxy_fwdBin1_fwdTail1_lrMean2p5W10_lrExtremeCap20W5_lrExtremeFloor2W5_thetaShrinkW0p01/`

Each folder contains:

- `all_results.rds`
- `ngmmr_Qr_matrices.rds`
- `diagnostics.csv`

## Code Organization

All active scripts are stored in `scripts/`.

- `three_date_ez_example.R`: numerical three-date Epstein-Zin example and LaTeX table rows.
- `baseline_config.R`: shared names for the baseline real-Q estimate folders.
- `hrr_model_bins.R`: HRR transition-matrix construction and model-implied bin probabilities.
- `transition_parameterization.R`: transition-matrix parameterizations used for risk-neutral dynamics.
- `estimation_helpers.R`: optimization and date-loop helpers.
- `estimate_rn_matrix.R`: date-by-date estimation of risk-neutral matrices for `AREA = "US"` or `AREA = "EZ"`; the active baseline uses real-Q targets.
- `pq_mapping_helpers.R`: nominal-to-real and real-to-physical probability mappings.
- `make_ratio_and_probability_figures.R`: ratio and physical-probability figures.
- `make_fit_diagnostics.R`: real-Q fit diagnostics and the HRR-form refit used in the RMSE comparison.
- `make_quartic_baseline_comparison.R`: comparison between HRR matrices, the spot-only RGNMM refit, and the RGNMM refit augmented with HRR's average real-risk-neutral year-on-year forward distribution.

The active real-Q specification is the twelve-parameter `smooth_row_poly4` parameterization. It uses full support on the eight inflation states and quartic destination-state logits whose coefficients vary smoothly with the current inflation state. The package estimates two RGNMM target sets: a spot-only version using the 5-year and 10-year real risk-neutral binned distributions in `gs.data`, and an augmented version that also targets the eight-bin `fs.data` distribution. The latter is HRR's average of the real-risk-neutral year-on-year forward distributions for years 6 through 10; it is not the distribution of five-year average inflation over that interval. The ratio and real-Q fit figures use the spot-only RGNMM refit; the probability comparison and RMSE table report both target sets. The objective gives additional weight to the aggregate probability above 4% at the 5-year and 10-year horizons and includes the weak long-run plausibility penalties set in `main.R`. With re-estimation enabled, the final estimates are shrunk toward area-specific centers computed from the first-stage date-level fits.

## Reproducibility Notes

Run the code from the project root, i.e., the folder containing `main.R`.

The default `REESTIMATE <- FALSE` mode is intended for fast reproduction of the figures and tables. The `REESTIMATE <- TRUE` mode documents and reruns the three-step estimation procedure that produced the stored real-Q matrices: first an unshrunk date-by-date fit, then construction of area-specific shrinkage centers, then the final date-by-date fit.

Model-consistent P/Q series are cached under `cache/`, avoiding repeated solutions of the same Epstein-Zin fixed-point problems.

## License

The original code and documentation in this repository are released under the MIT License; see `LICENSE`.

The files in `input/` are upstream HRR data objects included for replication. They are not covered by the MIT License for our code and remain subject to the terms of their original sources.
