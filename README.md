# Robust Bayesian estimation in conditionally heteroscedastic time series models

**Jeongho Lee and Junmo Song**

This repository contains R and Stan code for the GARCH(1,1) simulation study and the BTC-USD application in Sections 3 and 4 of the paper.

| Paper section | Analysis | Entry point | Instructions |
| --- | --- | --- | --- |
| Section 3 | GARCH simulation study | [`run_simulation.R`](run_simulation.R) | [Simulation README](Simulation/README.md) |
| Section 4 | BTC-USD real-data analysis | [`run_realdata.R`](run_realdata.R) | [Real-data README](Realdata/README.md) |

## Run from R

1. Install the dependencies listed in the analysis README. Start a fresh R session and set the working directory to the repository root.
2. Open the entry script for your analysis and review the `options(...)` block near the top. Edit the settings you want to change and save the file. Set a new `RUN_TAG` to write results to a separate run directory.
3. Click **Source** in RStudio or run one of the following commands in the R console.

```r
source("run_simulation.R")  # GARCH simulation study
```

```r
source("run_realdata.R")  # BTC-USD analysis
```

The default simulation run is computationally intensive. See the [Simulation README](Simulation/README.md#run-the-study) for a short fitting check and a way to reproduce results from bundled fits.

## Saved results

- **Simulation.** Open the [point-estimation summary](Simulation/Output/main/csv/point_estimation_summary.csv), [coverage summary](Simulation/Output/main/csv/coverage_summary.csv), [forecast summary](Simulation/Output/main/csv/forecast_summary.csv), or [PDF figures](Simulation/Output/main/figures/). The [saved-fit example](Simulation/README.md#reproduce-the-point-estimation-results) reproduces Tables 1–5 and Figures 1–2 without new model fits.
- **Real data.** Open the [real-data summary](Realdata/Output/main/csv/realdata_summary.csv) or [PDF figures](Realdata/Output/main/figures/). The analysis downloads BTC-USD prices using `quantmod` and reads the saved CSV for fitting. See [Data and forecast design](Realdata/README.md#data-and-forecast-design) for the source and its relation to Table 10.

## Citation

Jeongho Lee and Junmo Song. *Robust Bayesian estimation in conditionally heteroscedastic time series models*.
