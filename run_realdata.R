# Run the BTC-USD application in Section 4 from a fresh R session.
# From the repository root, run Rscript run_realdata.R.
# The modules load the daily returns, fit the GARCH(1,1) methods, evaluate
# the expanding-window forecasts and create the tables and figures.
# The full run writes to Realdata/Output/main by default.

# Start with a clean workspace because the modules share objects via source().
rm(list = ls())

# The defaults below run the full BTC-USD analysis.
# For custom settings, see the getOption() calls in Realdata/Code/00_packages.R,
# 02_config.R and 03_data.R, and verbose_source above.
# Set additional options before sourcing this script. To change options
# assigned below, edit this block.
options(
  # DPD tuning values used to build the EDPE grid.
  gamma_grid = seq(0.05, 1.00, by = 0.05),
  # Select fitted values to show in the table and performance figure.
  # A value of zero displays the Gaussian EOPE.
  table_gamma_grid = c(0.00, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00),
  plot_gamma_grid = seq(0.00, 1.00, by = 0.05),
  # Choose the estimators to fit. "all" runs EOPE, EDPE and MY-BM.
  # Use "stan_only" for the Bayesian estimators or "yohai_only" for MY-BM.
  # A vector such as c("EOPE_N", "EDPE_g0.20") selects individual methods.
  estimation_methods = "all",
  # "fit" runs the training fits. "forecast" also runs test-period forecasts.
  # "all" adds the tables and figures.
  realdata_mode = "all",
  # TRUE uses shorter HMC chains, a smaller EDPE grid and fewer test dates.
  FAST_TEST = FALSE,
  # Name the output subdirectory that holds the results and fit cache.
  # Use a fresh tag after changing the data or fitting settings.
  RUN_TAG = "main",
  # Choose the EDPE value for the Section 4.2 comparison and Figure 5.
  selected_gamma = 0.20
)

resolve_script_dir <- function() {
  # source() may be called by a separate wrapper script. Prefer the sourced
  # file over commandArgs('--file'), which then refers to the wrapper.
  ofiles <- lapply(sys.frames(), function(fr) fr$ofile)
  ofiles <- Filter(function(x) !is.null(x) && length(x) == 1L, ofiles)
  if (length(ofiles)) {
    return(dirname(normalizePath(tail(ofiles, 1L)[[1L]], mustWork = TRUE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)))
  }

  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile)) {
    return(dirname(normalizePath(ofile, mustWork = TRUE)))
  }

  normalizePath(".", mustWork = TRUE)
}

SCRIPT_DIR <- resolve_script_dir()
REALDATA_DIR <- file.path(SCRIPT_DIR, "Realdata")
REALDATA_CODE_DIR <- file.path(REALDATA_DIR, "Code")
# Enable module-path messages with options(verbose_source = TRUE).
VERBOSE_SOURCE <- isTRUE(getOption("verbose_source", default = FALSE))

source_realdata_module <- function(module) {
  module_path <- file.path(REALDATA_CODE_DIR, module)
  if (!file.exists(module_path)) stop("Missing real-data module: ", module_path)
  if (VERBOSE_SOURCE) message("Sourcing ", file.path("Realdata", "Code", module), " ...")
  source(module_path, local = FALSE, chdir = FALSE)
  if (VERBOSE_SOURCE) message("Sourcing ", file.path("Realdata", "Code", module), " ... done")
}

# Load dependencies and shared settings before the data and fitting modules.
config_modules <- c(
  "00_packages.R",
  "01_helpers.R",
  "02_config.R"
)

for (module in config_modules) {
  source_realdata_module(module)
}

analysis_modules <- c(
  "03_data.R",
  "04_methods.R",
  "05_stan_program.R",
  "06_fit.R"
)

# The training fits run in every mode. Forecast and reporting modules
# are included according to realdata_mode.
if (RUN_REALDATA_FORECASTS) {
  analysis_modules <- c(analysis_modules, "07_forecast.R")
}
if (RUN_REALDATA_TABLES) {
  analysis_modules <- c(analysis_modules, "08_plot_table.R")
}

for (module in analysis_modules) {
  if (identical(module, "05_stan_program.R") && !HAS_STAN_METHODS) next
  source_realdata_module(module)
}
