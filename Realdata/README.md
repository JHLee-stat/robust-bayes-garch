# BTC-USD real-data analysis

This workflow implements the BTC-USD application in Section 4 of *Robust Bayesian estimation in conditionally heteroscedastic time series models*. It fits GARCH(1,1) models, evaluates one-day-ahead forecasts on expanding samples, and generates the data and displays for the real-data results.

## Run the analysis

Install the [dependencies](#dependencies), then start a fresh R session and set the working directory to the repository root. Open [run_realdata.R](../run_realdata.R) and review the `options(...)` block near the top. Edit the [settings](#set-options) you want to change and save the file. Click **Source** in RStudio or run the following command in the R console.

```r
source("run_realdata.R")
```

On a fresh checkout, the default run starts the training and forecast fits for all methods and writes the results to `Realdata/Output/main/`. Set a new `RUN_TAG` to write to a separate run directory. To inspect the saved results, open [realdata_summary.csv](Output/main/csv/realdata_summary.csv) or the [PDF figures](Output/main/figures/).

For a short check of the workflow, set `FAST_TEST = TRUE` and `RUN_TAG = "smoke"` in the `options(...)` block of [run_realdata.R](../run_realdata.R). With the other defaults, this fits the three EOPEs, the EDPE at gamma 0.20, and MY-BM for the training sample and the first two test dates. The Bayesian fits use 100 warmup and 100 sampling iterations per chain in this mode. A fresh full run entails a separate fit for each method and forecast date.

### Reproduce the results without refitting

Install only `data.table` and `ggplot2`. Set the following options in [run_realdata.R](../run_realdata.R), then source the script.

```r
realdata_mode = "postprocess",
realdata_input_dir = "Realdata/Output/main",
RUN_TAG = "reproduced_reports",
```

The script reads the bundled [real-data summary](Output/main/csv/realdata_summary.csv), [forecast paths](Output/main/csv/forecast_paths.csv), and [BTC-USD CSV](Data/BTC-USD.csv). It recreates Table 10 and Figures 3–5 in `Realdata/Output/reproduced_reports/` without model fitting, CmdStan, or a data download. Saved results are not modified.

To report a custom completed run, set its input directory and use the matching sample and VaR settings (including short-run settings, if applicable). The original downloaded input snapshot is used if it is available in that run; otherwise the bundled manuscript CSV is used. The saved forecast dates, realized returns, and VaR level are checked against the current settings.

## Dependencies

Install the core R packages for data, parallel fitting, and reporting.

```r
install.packages(c(
  "data.table", "future", "furrr", "parallelly", "callr",
  "ggplot2", "quantmod", "zoo"
))
```

For EOPE and EDPE, install `posterior` and CmdStanR. Install CmdStan if needed after verifying that the C++ toolchain is available.

```r
install.packages("posterior")
install.packages("cmdstanr", repos = c(
  "https://stan-dev.r-universe.dev",
  "https://cloud.r-project.org"
))
cmdstanr::check_cmdstan_toolchain()
if (is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  cmdstanr::install_cmdstan()
}
```

For MY-BM, install the packages below. The default method selection, `"all"`, uses both fitting engines in fitting modes.

```r
install.packages(c("robustGarch", "Rsolnp", "xts"))
```

The saved run records R 4.4.3, `quantmod` 0.4.29, `robustGarch` 0.4.2, and `Rsolnp` 2.0.1. The MY-BM setup checks the `rgFit_local` interface in `robustGarch` before fitting. [CmdStanR setup guide](https://mc-stan.org/cmdstanr/articles/cmdstanr.html) · [robustGarch on CRAN](https://cran.r-project.org/package=robustGarch)

## Data and forecast design

[03_data.R](Code/03_data.R) reads the bundled [BTC-USD CSV](Data/BTC-USD.csv) by default, preserving its stored percentage log returns. Set `data_source = "yahoo"` in the entry script to download fresh closing prices using `quantmod` and compute returns as `100 * diff(log(Close))`. Both modes write the dates, closes and returns to `csv/downloaded_btc_usd.csv` in the run directory and read that file back to construct the samples. The input must cover each analysis day and the close preceding the first training return. Both endpoints are included, and the test period starts on the day after the training period ends.

Table 10 was computed using the bundled CSV originally obtained from Yahoo Finance. The bundled [real-data summary](Output/main/csv/realdata_summary.csv) reproduces all entries in Table 10 to the reported precision. The training-sample Ljung–Box tests for returns and squared returns at lags 1–30 are written to `csv/ljung_box_results.csv`. A Yahoo run instead uses the prices returned at run time; use a new `RUN_TAG`.

| Period | Start | End | Returns |
| --- | --- | --- | ---: |
| Training | 2021-09-01 | 2024-08-31 | 1,096 |
| Test | 2024-09-01 | 2024-12-31 | 122 |

The training estimates use the full training period. For each test date, the fit uses that training history together with the test returns available through the previous day. Squared test returns serve as the variance proxy for RMSE, MAE, and QLIKE. The 95% VaR uses the 0.05 lower-tail quantile of the return distribution. A violation occurs when the realized return falls below that forecast.

The Bayesian methods are the Gaussian EOPE, the EOPEs with unit-variance Student-t innovations at 5 and 7 degrees of freedom, and the EDPEs on the positive gamma grid. The frequentist benchmark is the Muler–Yohai bounded-M estimator (MY-BM). Full Bayesian fits use four chains with 500 warmup and 1,000 sampling iterations per chain.

## Code layout

[run_realdata.R](../run_realdata.R) sources the modules in order. The selected estimators and run mode determine which fitting and reporting stages run.

| File | Role |
| --- | --- |
| [00_packages.R](Code/00_packages.R) | Checks the R packages and fitting dependencies for the selected methods. |
| [01_helpers.R](Code/01_helpers.R) | Provides shared utilities for seeds, gamma matching, and QLIKE. |
| [02_config.R](Code/02_config.R) | Reads run settings and sets up output and cache directories. |
| [03_data.R](Code/03_data.R) | Loads BTC-USD input, creates the training and test samples, and computes preliminary Ljung–Box diagnostics. |
| [04_methods.R](Code/04_methods.R) | Builds the method grid and selects the estimators to run. |
| [05_stan_program.R](Code/05_stan_program.R) | Writes and compiles the Stan program for the Bayesian fits. |
| [06_fit.R](Code/06_fit.R) | Defines and caches the Bayesian and MY-BM fits, then runs the training fits. |
| [07_forecast.R](Code/07_forecast.R) | Fits the expanding windows, produces one-step-ahead variance and VaR forecasts, and computes evaluation metrics. |
| [08_saved_results.R](Code/08_saved_results.R) | Reads and checks saved summaries and forecasts for postprocessing without fitting. |
| [09_plot_table.R](Code/09_plot_table.R) | Creates the tables and figures from the summaries and forecast paths. |

## Set options

### Options in the entry point

Edit these entries in the `options(...)` block of [run_realdata.R](../run_realdata.R). The script assigns them when it runs.

| Option | Default in the entry point | Effect |
| --- | --- | --- |
| `data_source` | `"csv"` | Uses the bundled manuscript CSV; set `"yahoo"` to download fresh prices. |
| `estimation_methods` | `"all"` | Fits all methods. Use `"stan_only"` for EOPE and EDPE, `"yohai_only"` for MY-BM, or a vector of method IDs such as `c("EOPE_N", "EDPE_g0.20")`. |
| `realdata_mode` | `"all"` | `"fit"` runs training fits; `"forecast"` also evaluates forecasts; `"all"` adds reports; `"postprocess"` recreates reports from saved results. |
| `realdata_input_dir` | `NULL` | Completed input run directory for postprocess mode. Use a separate output RUN_TAG. |
| `gamma_grid` | `seq(0.05, 1.00, by = 0.05)` | Positive DPD tuning values in (0, 1] to fit. Choose values that yield distinct two-decimal EDPE method IDs. |
| `table_gamma_grid` | `c(0, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)` | Values in [0, 1] to display in the gamma-grid table. Zero selects the Gaussian EOPE. |
| `plot_gamma_grid` | `seq(0, 1.00, by = 0.05)` | Values in [0, 1] to display in the forecast-performance figure. Zero places the Gaussian EOPE at the left endpoint. |
| `selected_gamma` | `0.20` | EDPE tuning value to show in the method comparison and VaR figure. Include it in the fitted grid to display this EDPE. |
| `FAST_TEST` | `FALSE` | `TRUE` uses the short-run gamma grid, the first test dates, and shorter HMC chains. |
| `RUN_TAG` | `"main"` | Subdirectory name for the run's results and fit cache. Use a new tag after changing the data or fitting settings. |

The individual method IDs are `EOPE_N`, `EOPE_t5`, `EOPE_t7`, `Yohai_BM`, and `EDPE_g<gamma>` with gamma written to two decimal places. [04_methods.R](Code/04_methods.R)

### Additional options

Set these with `options(...)` in a fresh R session before calling `source("run_realdata.R")` from the repository root. Their defaults and validation are defined in [02_config.R](Code/02_config.R) and [03_data.R](Code/03_data.R).

| Option | Default | Effect |
| --- | --- | --- |
| `train_start` | `"2021-09-01"` | First training return date. |
| `train_end` | `"2024-08-31"` | Last training return date. |
| `test_start` | `"2024-09-01"` | First forecast target date. |
| `test_end` | `"2024-12-31"` | Last forecast target date. |
| `var_prob` | `0.05` | Lower-tail probability for VaR, strictly between 0 and 0.5. Set `0.01` for 99% VaR. |
| `outlier_mad_cutoff` | `5.0` | Absolute robust z-score threshold for marking returns in Figure 3. The marked returns remain in the fitting samples. |
| `OUT_DIR` | `Realdata/Output` under the repository root | Parent directory for the run named by `RUN_TAG`. |
| `WORKERS` | Detected core count minus two, with a minimum of one | Number of workers for parallel method-by-window fits. Use `1L` for serial execution. |
| `verbose_source` | `FALSE` | `TRUE` prints the path of each R module as the entry point sources it. |
| `fast_gamma_grid` | The current `selected_gamma` | Positive EDPE tuning values used with `FAST_TEST = TRUE`. |
| `fast_test_days` | `2L` | Number of leading test dates to keep with `FAST_TEST = TRUE`. |
| `yohai_gamma0_grid` | `c(0.02, 0.10, 0.50, 2.00)` | Positive starting values of the GARCH intercept for the MY-BM multistart optimizer. |
| `yohai_start_alpha0` | `0.15` | Common starting value of alpha for the MY-BM optimizer. |
| `yohai_start_beta0` | `0.75` | Common starting value of beta. Both starting coefficients must be nonnegative and their sum must be less than one. |
| `yohai_timeout_sec` | `120` | Positive CPU and elapsed-time limits in seconds for each MY-BM starting point. |
| `mybm_seed` | `260707L` | Base seed used to derive the MY-BM optimizer seed for each return history. |
| `yohai_retry_failed` | `TRUE` | Retries cached failed MY-BM fits when reusing a run directory. |
| `mybm_retry_failed` | `TRUE` | Alternative option consulted when `yohai_retry_failed` is unset. |

The launcher sets `REALDATA_DIR` to its own `Realdata/` subdirectory. The option of the same name supplies a fallback when [02_config.R](Code/02_config.R) is sourced directly without that variable already defined.

For example, set `RUN_TAG = "btc_custom"` in the entry point, then use the following options to change the sample and evaluate 99% VaR.

```r
options(
  train_start = "2022-01-01",
  train_end = "2024-06-30",
  test_start = "2024-07-01",
  test_end = "2024-12-31",
  var_prob = 0.01
)
source("run_realdata.R")
```

## Find the results

Paths below are relative to `Realdata/Output/<RUN_TAG>/` with the default `OUT_DIR`. The `fit`, `forecast`, and `all` modes write the data and training outputs. The `forecast` and `all` modes also write the forecast results.

The `all` and `postprocess` modes generate the report
tables and figures.

| Output | Contents |
| --- | --- |
| `csv/downloaded_btc_usd.csv` | Snapshot of the closing prices and returns used as the input for fitting. |
| `csv/ljung_box_results.csv` | Training-sample Ljung–Box p-values for returns and squared returns at lags 1–30. |
| `csv/data_split.csv` | Effective training and test date ranges and observation counts. |
| `csv/method_grid.csv`, `csv/training_estimates.csv` | Methods selected for the run and the coefficients fitted to the training sample. |
| `csv/forecast_paths.csv` | One row per method and test date with the variance forecast, realized return, VaR, and violation indicator. |
| `csv/forecast_metrics.csv`, `csv/realdata_summary.csv` | Test-period metrics and counts by method. The summary includes the training estimates and all four forecast measures shown in Table 10. |
| `csv/training_diagnostics.csv`, `csv/fit_diagnostics.csv` | Fit diagnostics for the training sample and, in the latter file, the forecast windows. |
| `csv/highlighted_return_outliers.csv` | Returns marked by the robust z-score rule in Figure 3. |
| `csv/realdata_table_values.csv`, `csv/realdata_method_comparison.csv` | Filtered views of the result summary for the gamma grid and the method comparison, including QLIKE. |
| `latex_tables/realdata_btc_table.tex`, `latex_tables/realdata_method_comparison.tex` | LaTeX table bodies with the estimates, RMSE, MAE, QLIKE, and VaR violation rates. |
| `figures/Data.pdf`, `figures/Data.png` | Closing prices and daily returns with the flagged points, as in Figure 3. |
| `figures/MSE_MAE_p.pdf`, `figures/MSE_MAE_p.png` | RMSE, MAE, QLIKE, and VaR violation rate across gamma values, as in Figure 4. |
| `figures/result_realdata.pdf`, `figures/result_realdata.png` | Realized returns and VaR forecasts for the Gaussian and Student-t(7) EOPEs, selected EDPE, and MY-BM, as in Figure 5. |
| `fit_signature.rds` | Input and fitting signature used to validate cache reuse. |
| `realdata_manifest.rds` | Run settings, input source and checksum, download time (Yahoo mode), and fit tasks. |

In the forecast CSV, `var_05` holds VaR at the configured `var_prob`. The summary counts `n_requested` test dates, `n_forecasts` usable forecasts, and `n_failed` remaining dates for each method. The violation rate is `n_violations / n_forecasts`.

## Reuse a run directory

Fit summaries are saved by method and step under `fit_cache/`. Reuse the same `RUN_TAG` to resume the same analysis. Choose a new tag to refit after changing the data source or input, for a short test, or after changing the sample or fitting settings. Before any input or model files are overwritten, the script compares a saved `fit_signature.rds` with the actual training/test returns and the fitting settings. Compatible summaries are reused; a mismatch stops the run and requests a new tag. If cached fits exist without a signature, use a new RUN_TAG.

The model source and compiled program are stored under `stan/` for Bayesian runs. The default cache contains fit summaries. Set `SAVE_STAN_CSV <- TRUE` in [02_config.R](Code/02_config.R) before a fresh fit to retain CmdStan draw files in `stan_csv/`.
