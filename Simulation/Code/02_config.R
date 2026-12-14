# ------------------------------- DIRECTORIES ---------------------------------
# RUN_TAG groups the outputs and fit caches. Use a fresh tag when changing
# the data-generation or fitting settings.
RUN_TAG <- safe_id(RUN_TAG_OPTION)
if (length(RUN_TAG) != 1L || is.na(RUN_TAG) || RUN_TAG %in% c("", ".", "..")) {
  stop("RUN_TAG must name a run directory.", call. = FALSE)
}
OUT_DIR <- normalizePath(OUTPUT_ROOT_OPTION, mustWork = FALSE)
RUN_DIR <- file.path(OUT_DIR, RUN_TAG)
dir.create(RUN_DIR, recursive = TRUE, showWarnings = FALSE)
RUN_DIR <- normalizePath(RUN_DIR, mustWork = TRUE)
# Read fit summaries and paths from the input run when one is supplied.
INPUT_RUN_DIR <- if (is.null(INPUT_DIR_OPTION)) RUN_DIR else normalizePath(INPUT_DIR_OPTION, mustWork = TRUE)

# Keep tables and figures in their own directories under the output run.
CSV_DIR <- file.path(RUN_DIR, "csv")
FIGURE_DIR <- file.path(RUN_DIR, "figures")
LATEX_DIR <- file.path(RUN_DIR, "latex_tables")
STAN_DIR <- file.path(RUN_DIR, "stan")
DATA_DIR <- file.path(RUN_DIR, "datasets")
CACHE_DIR <- file.path(RUN_DIR, "fit_cache")
YOHAI_CACHE_DIR <- file.path(RUN_DIR, "fit_cache_yohai")
STAN_CSV_DIR <- file.path(RUN_DIR, "stan_csv")

output_dirs <- c(CSV_DIR, LATEX_DIR)
if (RUN_ESTIMATION) output_dirs <- c(output_dirs, FIGURE_DIR)
if (RUN_FIT) output_dirs <- c(output_dirs, STAN_DIR, DATA_DIR, CACHE_DIR, YOHAI_CACHE_DIR, STAN_CSV_DIR)
for (directory in output_dirs) dir.create(directory, recursive = TRUE, showWarnings = FALSE)

# ------------------------------- PAPER DESIGN --------------------------------
# Fix the design and display order for the tables and figures in Section 3.
PARAMETERS <- c("omega", "alpha", "beta")
PAPER_THETAS <- list(
  theta1 = c(omega = 1.00, alpha = 0.20, beta = 0.40),
  theta2 = c(omega = 1.00, alpha = 0.15, beta = 0.80)
)
PAPER_N <- c(200L, 500L, 1000L, 2000L)
PAPER_REPS <- 200L
PAPER_GAMMAS <- c(0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)
PAPER_SCENARIOS <- c("normal_clean", "normal_contam01", "normal_contam05", "heavy_t5", "heavy_t7")
PAPER_CELLS <- CJ(theta_id = names(PAPER_THETAS), scenario_id = PAPER_SCENARIOS, sorted = FALSE)
PAPER_CELLS <- PAPER_CELLS[!(theta_id == "theta2" & scenario_id == "normal_contam05")]

# Tables 1-5 and 8-9 use the five displayed EDPE tuning values. Figures 1-2
# use the full EDPE grid and the Gaussian EOPE at gamma = 0.
TABLE_METHODS <- c("EOPE_N", "EOPE_t5", "EOPE_t7", "Yohai_BM", sprintf("EDPE_g%.2f", PAPER_GAMMAS[1:5]))
CURVE_METHODS <- c("EOPE_N", sprintf("EDPE_g%.2f", PAPER_GAMMAS))
# Section 3.4 uses n = 2000 and gamma = 0.20 for the DPD intervals.
COVERAGE_N <- 2000L
COVERAGE_GAMMA <- 0.20
COVERAGE_METHODS <- c("EOPE_N", sprintf("EDPE_g%.2f", COVERAGE_GAMMA), "EOPE_t5", "EOPE_t7")
# Section 3.5 evaluates 200 one-step forecasts following each n = 1000 path.
# The forecast seed is derived separately from the training-path seed.
FORECAST_N <- 1000L
FORECAST_HORIZON <- 200L
FORECAST_BASE_SEED <- 20261124L

# ------------------------------- FIT SETTINGS --------------------------------
# Derive reproducible seeds for training paths and fit tasks from BASE_SEED.
BASE_SEED <- 260602L
# Discard this many initial observations before retaining the training path.
BURN_IN_DGP <- 1000L
# Override these options for a custom fit. FAST_TEST defaults to two short paths
# per design cell.
N_REP <- as.integer(getOption("n_rep", default = if (FAST_TEST) 2L else PAPER_REPS))
N_GRID <- as.integer(getOption("n_grid", default = if (FAST_TEST) 100L else PAPER_N))
THETAS <- getOption("thetas", default = PAPER_THETAS)
# Each positive gamma defines one EDPE method.
GAMMA_GRID <- getOption("gamma_grid", default = PAPER_GAMMAS)

# Each scenario specifies an innovation law and an outlier probability and
# shift size. The 10% contamination setting is available for custom fits.
SCENARIOS <- data.table(
  scenario_id  = c(PAPER_SCENARIOS, "normal_contam10"),
  scenario_tex = c("Clean $N(0,1)$", "1\\% innovation outliers", "5\\% innovation outliers",
                   "$t(5)$ innovations", "$t(7)$ innovations", "10\\% innovation outliers"),
  innov        = c("normal", "normal", "normal", "t5", "t7", "normal"),
  contam_prob  = c(0.00, 0.01, 0.05, 0.00, 0.00, 0.10),
  contam_scale = c(0.0, 5.0, 5.0, 0.0, 0.0, 5.0)
)
SCENARIOS[, scenario_order := .I]
# Retain the paper's scenario definitions for checking completed runs.
PAPER_SCENARIO_SETTINGS <- SCENARIOS[scenario_id %in% PAPER_SCENARIOS,
                                    .(scenario_id, innov, contam_prob, contam_scale)]
SCENARIOS <- SCENARIOS[scenario_id %in% getOption("scenario_id", default = PAPER_SCENARIOS)]

# With top-up enabled, keep paths on which all selected Bayesian methods pass
# fitting and the enabled HMC diagnostics. Fit every selected method on each
# replacement path. Record MY-BM failures in the fit summaries.
# Set options(use_topup = FALSE) to keep the original N_REP paths.
USE_TOPUP <- isTRUE(getOption("use_topup", default = TRUE))
# Limit the number of replacement paths per theta, scenario and sample size.
MAX_EXTRA_PER_CELL <- as.integer(getOption("max_extra_per_cell", default = 50L))
if (length(MAX_EXTRA_PER_CELL) != 1L || !is.finite(MAX_EXTRA_PER_CELL) || MAX_EXTRA_PER_CELL < 0L) {
  stop("max_extra_per_cell must be a nonnegative finite integer.")
}

# -------------------- PARALLEL SIMULATION SETTING ----------------------------
# Many independent method fits are run in parallel. Each future worker runs one
# method fit. Within each Stan fit, chains are run sequentially by default.

N_CORES_PHYSICAL <- suppressWarnings(parallel::detectCores(logical = FALSE))
if (is.na(N_CORES_PHYSICAL) || N_CORES_PHYSICAL < 1L) {
  N_CORES_PHYSICAL <- suppressWarnings(parallel::detectCores(logical = TRUE))
}
if (is.na(N_CORES_PHYSICAL) || N_CORES_PHYSICAL < 1L) N_CORES_PHYSICAL <- 1L

RESERVE_CORES <- 2L
# Override the worker count with options(WORKERS = ...).
FUTURE_WORKERS <- as.integer(getOption("WORKERS", default = max(1L, N_CORES_PHYSICAL - RESERVE_CORES)))
if (length(FUTURE_WORKERS) != 1L || is.na(FUTURE_WORKERS) || FUTURE_WORKERS < 1L) {
  stop("WORKERS must be a positive integer.", call. = FALSE)
}

# MCMC_WARMUP and MCMC_SAMPLING count iterations per chain. FAST_TEST reduces
# both counts for a short run. MCMC_THIN is the interval between saved draws.
MCMC_CHAINS        <- 4L
MCMC_WARMUP        <- if (FAST_TEST) 100L else 500L
MCMC_SAMPLING      <- if (FAST_TEST) 100L else 1000L
MCMC_THIN          <- 1L
MCMC_ADAPT_DELTA   <- 0.95
MCMC_MAX_TREEDEPTH <- 12L

# Keep chains sequential within each Stan fit. Running parallel chains while also
# running many independent fits can easily over-subscribe the CPU.
STAN_PARALLEL_CHAINS <- 1L
HMC_INIT_PROFILE <- "default"

# Check R-hat, effective sample sizes and divergent transitions. Rerun flagged
# Bayesian fits on the same path before selecting replications. FAST_TEST
# defaults to skipping these additional fits.
RUN_HMC_DIAGNOSTIC_RERUN <- isTRUE(getOption("run_hmc_diagnostic_rerun", default = !FAST_TEST))
HMC_DIAG_RHAT_MAX <- as.numeric(getOption("hmc_diag_rhat_max", default = 1.05))
HMC_DIAG_MIN_ESS <- as.numeric(getOption("hmc_diag_min_ess", default = 100))
HMC_DIAG_MAX_DIVERGENT <- as.integer(getOption("hmc_diag_max_divergent", default = 5L))

# The first pass uses longer chains and stricter sampler settings.
HMC_RERUN_FIRST <- list(
  chains = 4L,
  warmup = 1000L,
  sampling = 2000L,
  thin = 1L,
  adapt_delta = 0.99,
  max_treedepth = 14L,
  seed_offset = 0L,
  init_profile = "default"
)

# The second pass further increases the iterations and uses wider starts and
# a different seed for fits still unresolved after the first pass.
HMC_RERUN_SECOND <- list(
  chains = 4L,
  warmup = 2000L,
  sampling = 4000L,
  thin = 1L,
  adapt_delta = 0.995,
  max_treedepth = 15L,
  seed_offset = 1234567L,
  init_profile = "wide"
)

# Prevent hidden multithreading from BLAS/OpenMP/TBB/Stan.
if (RUN_FIT) Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1",
  TBB_NUM_THREADS = "1",
  STAN_NUM_THREADS = "1"
)

# Bounds on omega and the stationary triangle alpha + beta <= 1 - stat_eps.
COMPACT <- list(
  omega_lb = 0.20,
  omega_ub = 5.00,
  stat_eps = 1e-4
)

# Compact prior. Alpha and beta have the uniform compact-triangle prior through
# Stan parameter constraints. Omega has a truncated normal prior on its compact interval.
PRIOR <- list(
  omega_mean = 1.0,
  omega_sd   = 1.0
)

# Posterior diagnostic threshold for near-boundary behavior.
BOUNDARY_CUT <- 0.98

# Yohai / Muler-Yohai bounded-M benchmark.
YOHAI_ROB_TUNE_PARS <- c(0.8, 3.0)
YOHAI_OPT_CHOICE <- "Rsolnp"

# Apply CPU and elapsed-time limits in seconds to each MY-BM optimizer start.
YOHAI_TIMEOUT_SEC <- as.numeric(getOption("yohai_timeout_sec", default = 120))

# Vary gamma0, the optimizer's starting value of omega. Starts share alpha0
# and beta0. The fit keeps the eligible start with the smallest objective.
YOHAI_GAMMA0_GRID  <- getOption("yohai_gamma0_grid", default = c(0.02, 0.10, 0.50, 2.00))
YOHAI_START_ALPHA0 <- as.numeric(getOption("yohai_start_alpha0", default = 0.15))
YOHAI_START_BETA0  <- as.numeric(getOption("yohai_start_beta0", default = 0.75))

# Fit summaries are saved in the cache. Enable this to retain the full draws
# for inspection.
SAVE_STAN_CSV <- FALSE
