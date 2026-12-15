# GARCH simulation study

This workflow implements Sections 3.1–3.5 of *Robust Bayesian estimation in conditionally heteroscedastic time series models*. It compares point estimators for GARCH(1,1), evaluates interval coverage and length, and measures one-step-ahead conditional variance forecast accuracy.

## Run the study

Start a fresh R session and set the working directory to the repository root. Open [run_simulation.R](../run_simulation.R) and review the `options(...)` block near the top. Apply the settings for one of the examples below, save the file, and run the full script with **Source** in RStudio or `source("run_simulation.R")` in the R console. For settings supplied separately in the console, run the example's `options(...)` call before sourcing the script.

To inspect the saved results, open [point_estimation_summary.csv](Output/main/csv/point_estimation_summary.csv), [coverage_summary.csv](Output/main/csv/coverage_summary.csv), [forecast_summary.csv](Output/main/csv/forecast_summary.csv), or the [PDF figures](Output/main/figures/).

### Reproduce the results without refitting

Install `data.table`. Set `simulation_mode = "postprocess"`, `simulation_input_dir = "Simulation/Output/main"`, and `RUN_TAG = "reproduced_reports"` in [run_simulation.R](../run_simulation.R), then source the script. This reproduces Tables 1–9 and Figures 1–2 from the bundled fit summaries and population moments. Missing training paths are regenerated in memory from the original data IDs and manifest seeds; no model is fitted again.

### Reproduce the point-estimation results

Install `data.table` as shown in [Dependencies](#dependencies). The two bundled RDS files contain the run settings and the selected fit summaries. They are sufficient to reproduce Tables 1–5 and Figures 1–2 without fitting the models again.

Set `simulation_mode = "estimation"`, `simulation_input_dir = "Simulation/Output/main"`, and `RUN_TAG = "reproduced_estimation"` in [run_simulation.R](../run_simulation.R). Then run the script in R.

```r
source("run_simulation.R")
```

This reads the bundled files in `Simulation/Output/main/` and writes the reports to `Simulation/Output/reproduced_estimation/`.

### Run the full simulation

A full run is computationally intensive. The default design starts with 7,200 training paths and 79,200 fits. HMC diagnostic reruns and replacement paths can add fits. Runtime depends on the hardware and number of workers. To recreate Tables 1 through 5 and Figures 1 and 2 from the bundled fits, use [the point-estimation workflow](#reproduce-the-point-estimation-results).

Install the fitting [dependencies](#dependencies) and use the default simulation settings in [run_simulation.R](../run_simulation.R). Set `RUN_TAG = "full"` in the entry script to write to a separate run directory.

```r
source("run_simulation.R")
```

The default `"all"` mode generates training paths, fits the selected methods, checks the HMC diagnostics, and produces the Section 3 reports. Without a custom `RUN_TAG`, it writes to `Simulation/Output/main/`.

### Check the fitting workflow

This example fits the Gaussian and Student-t EOPEs and the EDPE at gamma 0.20 to one clean Gaussian path of length 100 for each parameter setting. The short run uses four chains with 100 warmup and 100 sampling iterations per chain and writes the fit results to `Simulation/Output/smoke/`.

In [run_simulation.R](../run_simulation.R), set `FAST_TEST = TRUE`, `n_rep = 1L`, `RUN_TAG = "smoke"`, and `estimation_methods = "stan_only"`. Leave `simulation_mode`, `simulation_input_dir`, and `n_grid` at `NULL`. Set the remaining options in R and source the script.

```r
options(
  WORKERS = 1L,
  scenario_id = "normal_clean",
  gamma_grid = 0.20
)
source("run_simulation.R")
```

## Dependencies

Reporting from saved fits or population moments requires R and `data.table`.

```r
install.packages("data.table")
```

New fits also use `future`, `furrr`, and `callr`. The Bayesian methods use `posterior` and CmdStanR. Install CmdStan if needed after checking the C++ toolchain.

```r
install.packages(c("future", "furrr", "callr", "posterior"))
install.packages("cmdstanr", repos = c(
  "https://stan-dev.r-universe.dev",
  "https://cloud.r-project.org"
))
cmdstanr::check_cmdstan_toolchain()
if (is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  cmdstanr::install_cmdstan()
}
```

For the Muler–Yohai bounded-M estimator (MY-BM), install the packages below. The default method selection, `"all"`, uses both fitting engines.

```r
install.packages(c("robustGarch", "Rsolnp", "xts"))
```

## Simulation design

The GARCH parameters `(omega, alpha, beta)` are `(1, 0.20, 0.40)` for `theta1` and `(1, 0.15, 0.80)` for `theta2`. The study uses sample sizes 200, 500, 1,000, and 2,000, with 200 selected replications per parameter, innovation, and sample-size combination. All methods share the same training path within each replication.

| Innovation setting | Parameter settings |
| --- | --- |
| Standard normal | `theta1` and `theta2` |
| Gaussian innovations with 1% contamination | `theta1` and `theta2` |
| Gaussian innovations with 5% contamination | `theta1` |
| Unit-variance Student-t innovations with 5 or 7 degrees of freedom | `theta1` and `theta2` |

The methods are the Gaussian EOPE, the Student-t EOPEs with 5 and 7 degrees of freedom, the EDPEs, and MY-BM. The fitted EDPE grid is `c(0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)`. Figures 1 and 2 include all seven EDPEs and plot the Gaussian EOPE at gamma zero. Initial Bayesian fits use four chains with 500 warmup and 1,000 sampling iterations per chain. The default fitting workflow reruns flagged Bayesian fits on the same path and can generate replacement paths to reach the target number of replications.

## Set options

Edit the settings at the top of [run_simulation.R](../run_simulation.R). Set additional options, such as `OUT_DIR` and `WORKERS`, with `options(...)` in R before sourcing the script. Use a fresh R session when switching between the examples.

| Mode | Work performed |
| --- | --- |
| `"all"` | Generate paths, fit the methods, check HMC diagnostics, and produce the Section 3 reports. |
| `"fit"` | Generate paths and save the selected fit summaries. Use this mode for custom designs or method subsets. |
| `"estimation"` | Use saved point estimates to produce Tables 1–5 and Figures 1–2. |
| `"coverage"` | Produce the population results in Table 6 and the empirical coverage and mean lengths in Table 7. |
| `"forecast"` | Evaluate one-step-ahead conditional variance forecasts for Tables 8 and 9. |
| `"postprocess"` | Run estimation, coverage, and forecasting from the same completed simulation. |
| `"population"` | Produce Table 6 from the bundled population moments. |

| Option | Default | Effect |
| --- | --- | --- |
| `simulation_mode` | `"all"` | Selects a workflow from the table above. With `FAST_TEST = TRUE`, the default mode is `"fit"`. |
| `FAST_TEST` | `FALSE` | Uses two replications at `n = 100` unless overridden, shorter HMC chains, and the run tag `"test"`. |
| `OUT_DIR` | `Simulation/Output` under the repository root | Parent folder for the run. |
| `RUN_TAG` | `"main"` | Subdirectory for outputs and fit caches. Reuse a tag to resume the same fit and choose a new tag after changing the design or fitting settings. |
| `simulation_input_dir` | `NULL` | Reporting modes read from the output run directory by default. Set this to the input directory when reading one run and writing to another. |
| `estimation_methods` | `"all"` | Use `"stan_only"` for EOPE and EDPE or `"yohai_only"` for MY-BM. |
| `n_grid` | `c(200L, 500L, 1000L, 2000L)` | Retained length of each simulated training path. The short test uses `100L`. |
| `n_rep` | `200L` | Monte Carlo replications per parameter setting, innovation scenario, and sample size. The short test uses `2L`. |
| `scenario_id` | The five innovation cases listed above | Selects innovation settings for fitting. The IDs are defined in [02_config.R](Code/02_config.R). |
| `gamma_grid` | The seven positive values listed above | Selects the EDPE tuning values to fit. |
| `WORKERS` | Detected core count minus two, with a minimum of one | Number of workers for parallel fits. Use `1L` for serial execution. |
| `use_topup` | `TRUE` | Generates replacement paths when needed to reach the target number of eligible replications. |
| `run_hmc_diagnostic_rerun` | `TRUE` for a full run | Reruns flagged Bayesian fits. The default is `FALSE` in a short test. |
| `regenerate_population` | `FALSE` | Regenerates the long Gaussian paths for Table 6 in modes that produce that table. |

Use `"fit"` with custom path lengths or replication counts. The reporting modes select the paper's design cells and methods and use the replication count stored with the saved fits. See [00_stepup.R](Code/00_stepup.R) for the additional output and population options and [02_config.R](Code/02_config.R) for the simulation design and fitting settings.

## Resume a fitting run

Reuse the same `RUN_TAG` to resume an interrupted fit with identical generation and fitting settings. Before generating paths or fitting models, the script saves or checks `fit_signature.rds`, including the settings, fitting-code checksums and software versions. If the signature differs or existing datasets or fit caches have no signature, use a new `RUN_TAG`. Reporting from saved results does not require this file.

## Reuse a completed simulation

To regenerate all of the Section 3 reports without refitting, set `simulation_mode = "postprocess"`, `simulation_input_dir = "/path/to/completed_run"`, and `RUN_TAG = "reproduced_reports"` in [run_simulation.R](../run_simulation.R). Use the directory containing the selected fit summaries and run manifest, then run the script in R.

```r
source("run_simulation.R")
```

Keep `simulation_manifest.rds` and the selected fit summary in the input run directory. The manifest selects `all_fit_summaries_hmc_adjusted.rds` when HMC diagnostic reruns were applied and `all_fit_summaries.rds` otherwise. The corresponding CSV under `csv/` is also accepted. If available, the original paths under `datasets/<data_id>.rds` are read directly. Otherwise, the needed paths are regenerated in memory from the saved data IDs, original replication indices and manifest generation settings. The fit summaries use `rep` for the selected replication rank and `rep_orig` for the original generation index.

| Paper results | Inputs |
| --- | --- |
| Tables 1–5 and Figures 1–2 | Selected posterior means and MY-BM estimates from the fit summary. |
| Table 6 | Population moment CSVs bundled in [Code/reference/](Code/reference/). |
| Table 7 | The 2.5% and 97.5% posterior quantiles at `n = 2000`. The adjusted DPD intervals also use the EDPE at gamma 0.20 and the corresponding training paths. |
| Tables 8 and 9 | Fixed estimates and original training paths at `n = 1000`. All methods share 200 future observations simulated from the same true terminal state. The variance forecasts are scored against the true conditional variance. |

The public checkout includes the selected fit summaries and saved coverage and forecast results. The `"coverage"`, `"forecast"`, and `"postprocess"` modes can regenerate the original paths from those bundled fits without new fitting.

For Table 6 alone, set `simulation_mode = "population"`, `simulation_input_dir = NULL`, and `RUN_TAG = "reproduced_population"` in [run_simulation.R](../run_simulation.R). The bundled moment CSVs summarize separate Gaussian paths with 100,000 burn-in and 100,000,000 retained observations per parameter setting.

```r
source("run_simulation.R")
```

To recompute those moments, run `options(regenerate_population = TRUE)` in R before sourcing. This compiles and runs the bundled simulator using a C++17 compiler. Use the bundled moments to reproduce the reported table because regenerated moments can vary with the C++ standard library.

## Code layout

[run_simulation.R](../run_simulation.R) loads the modules needed for the selected mode.

| Files | Role |
| --- | --- |
| [00_stepup.R](Code/00_stepup.R) | Reads the run options, validates the mode, and checks the dependencies. |
| [01_helpers.R](Code/01_helpers.R), [02_config.R](Code/02_config.R) | Define shared utilities, output paths, simulation design, and fitting settings. |
| [03_design.R](Code/03_design.R) through [06_dgp.R](Code/06_dgp.R) | Build the path and method grids, prepare the Stan model, and simulate the training paths. |
| [07_yohai.R](Code/07_yohai.R) through [09_run_tasks.R](Code/09_run_tasks.R) | Fit the MY-BM and Bayesian methods and manage fit tasks and caches. |
| [10_hmc_diagnostics.R](Code/10_hmc_diagnostics.R) through [12_collect_and_adjust_results.R](Code/12_collect_and_adjust_results.R) | Check and rerun flagged fits, select replications, and save the fit summaries. |
| [13_saved_results.R](Code/13_saved_results.R) | Reads the selected fit summaries and loads or regenerates their training paths. |
| [14_point_estimation.R](Code/14_point_estimation.R) | Summarizes point estimates for Tables 1–5 and Figures 1–2. |
| [15_coverage.R](Code/15_coverage.R), [16_population.R](Code/16_population.R) | Compute empirical interval coverage and population results for Tables 6 and 7. |
| [17_forecast.R](Code/17_forecast.R) | Evaluates conditional variance forecasts for Tables 8 and 9. |
| [18_tables_figures.R](Code/18_tables_figures.R) | Writes LaTeX tables and figures in PDF and PNG formats. |

## Find the results

Paths below are relative to `Simulation/Output/<RUN_TAG>/` with the default `OUT_DIR`. The repository includes the CSV results, PDF figures, and selected fit inputs. The LaTeX tables and 300 dpi PNG figures are generated when their reporting modes run.

| Output | Contents |
| --- | --- |
| [`csv/point_estimation_summary.csv`](Output/main/csv/point_estimation_summary.csv) | Mean estimates, total scaled RMSE (tsRMSE), Monte Carlo standard errors, and fit counts by setting and method. |
| [`csv/population_summary.csv`](Output/main/csv/population_summary.csv), [`csv/coverage_summary.csv`](Output/main/csv/coverage_summary.csv) | Limiting coverage for Table 6 and empirical coverage and mean interval lengths for Table 7. |
| [`csv/coverage_per_replication.csv`](Output/main/csv/coverage_per_replication.csv) | Interval endpoints, adjustment factors, coverage indicators, and lengths. |
| [`csv/forecast_summary.csv`](Output/main/csv/forecast_summary.csv), [`csv/forecast_replication_losses.csv`](Output/main/csv/forecast_replication_losses.csv) | Aggregated and per-path forecast losses for the methods in Tables 8 and 9. |
| [`csv/forecast_path_manifest.csv`](Output/main/csv/forecast_path_manifest.csv) | Training and forecast seeds and the terminal state of each selected training path. |
| `latex_tables/table_01.tex` through `latex_tables/table_09.tex` | LaTeX tables using `booktabs` and `makecell`. |
| [`figures/figure_1_tsrmse_clean.pdf`](Output/main/figures/figure_1_tsrmse_clean.pdf), [`figures/figure_2_tsrmse_contam01.pdf`](Output/main/figures/figure_2_tsrmse_contam01.pdf) | tsRMSE curves under clean and 1% contaminated Gaussian innovations. The same plots are also generated as PNGs. |
| [`simulation_manifest.rds`](Output/main/simulation_manifest.rds), [`all_fit_summaries_hmc_adjusted.rds`](Output/main/all_fit_summaries_hmc_adjusted.rds) | Run settings and selected HMC-adjusted fit summaries bundled for reuse. |
| `fit_signature.rds` | Settings used to validate cache reuse in fitting modes. |
| `datasets/`, `fit_cache/`, `fit_cache_yohai/` | Training paths and per-fit results written during fitting. |

The forecast CSVs use the original QLIKE scale. Tables 8 and 9 multiply QLIKE and its Monte Carlo standard error by 100. RMSE is computed within each forecast path and then averaged across replications.
