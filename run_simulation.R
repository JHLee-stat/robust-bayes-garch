# Run the GARCH(1,1) simulation study for Sections 3.1-3.5.
#
# From the repository root, run source("run_simulation.R") in R or RStudio.
# See Simulation/README.md for examples and Simulation/Code/02_config.R for
# the simulation design and fitting settings.

# Edit these settings, then source this file from the repository root.
options(
  simulation_mode = NULL,        # "all" by default or "fit" with FAST_TEST
  estimation_methods = "all",    # "all", "stan_only", or "yohai_only"
  FAST_TEST = FALSE,             # Use a smaller design and shorter HMC chains
  RUN_TAG = NULL,                # "main" by default or "test" with FAST_TEST
  simulation_input_dir = NULL,   # Set to a completed run to reuse its fits

  # Training path lengths and Monte Carlo replications per design cell.
  # Use the "fit" mode for a custom design.
  n_grid = NULL,                 # c(200, 500, 1000, 2000) or 100 with FAST_TEST
  n_rep = NULL                   # 200 or 2 with FAST_TEST
)

# Resolve module paths relative to the sourced file.
source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script_file <- if (length(source_files)) tail(source_files, 1L)[[1L]] else "run_simulation.R"

SCRIPT_DIR <- dirname(normalizePath(script_file, mustWork = TRUE))
SIMULATION_DIR <- file.path(SCRIPT_DIR, "Simulation")
SIMULATION_CODE_DIR <- file.path(SIMULATION_DIR, "Code")
VERBOSE_SOURCE <- isTRUE(getOption("verbose_source", default = FALSE))

# Load modules in the entry script's environment so they share run settings.
SIMULATION_ENV <- environment()
source_simulation_modules <- function(modules) {
  for (module in modules) {
    path <- file.path(SIMULATION_CODE_DIR, module)
    if (!file.exists(path)) stop("Missing simulation module: ", path, call. = FALSE)
    if (VERBOSE_SOURCE) message("Sourcing Simulation/Code/", module)
    source(path, local = SIMULATION_ENV, chdir = FALSE)
  }
}

# Load dependencies, shared helpers, and the simulation settings.
source_simulation_modules(c("00_stepup.R", "01_helpers.R", "02_config.R"))
message("Simulation mode: ", SIMULATION_MODE, " | Output: ", RUN_DIR)

# Generate training paths and fit the selected methods when requested.
if (RUN_FIT) {
  fit_modules <- c(
    "03_design.R", "04_methods.R", "05_stan_program.R", "06_dgp.R",
    "07_yohai.R", "08_stan_fitting.R", "09_run_tasks.R", "10_hmc_diagnostics.R",
    "11_run_fits_pipeline.R", "12_collect_and_adjust_results.R"
  )
  check_simulation_cache(c("00_stepup.R", "01_helpers.R", "02_config.R", fit_modules))
  with_simulation_rng(source_simulation_modules(fit_modules))
}

# Use the same selected fits for point estimation, coverage and forecasts.
if (RUN_ESTIMATION || RUN_COVERAGE || RUN_FORECAST) {
  source_simulation_modules("13_saved_results.R")
  saved <- read_simulation_results(INPUT_RUN_DIR)
}
report_modules <- c(
  if (RUN_ESTIMATION) "14_point_estimation.R",
  if (RUN_POPULATION) c("15_coverage.R", "16_population.R"),
  if ((RUN_COVERAGE || RUN_FORECAST) && !RUN_FIT) "06_dgp.R",
  if (RUN_FORECAST) "17_forecast.R"
)
if (length(report_modules)) source_simulation_modules(c(report_modules, "18_tables_figures.R"))

# Write the requested Section 3 summaries, tables and figures.
if (RUN_ESTIMATION) run_point_estimation(saved)
if (RUN_COVERAGE) run_coverage(saved)
if (RUN_POPULATION) run_population_coverage(regenerate = REGENERATE_POPULATION)
if (RUN_FORECAST) run_forecast(saved)
