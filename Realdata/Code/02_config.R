# ------------------------------- USER SETTINGS -------------------------------
# Base seed for the method-and-step-specific Stan fits.
BASE_SEED <- 260707L
# Keep outputs and per-fit caches for each run together under RUN_TAG.
# Use a fresh tag when changing the data or estimation settings.
OUT_DIR <- getOption("OUT_DIR", default = file.path(SCRIPT_DIR, "Realdata", "Output"))
RUN_TAG <- safe_id(getOption("RUN_TAG", default = "main"))

if (!exists("REALDATA_DIR", inherits = FALSE)) {
  config_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  default_realdata_dir <- if (!is.null(config_file)) {
    normalizePath(file.path(dirname(config_file), ".."), mustWork = TRUE)
  } else {
    file.path(normalizePath(".", mustWork = TRUE), "RealData")
  }
  REALDATA_DIR <- getOption("REALDATA_DIR", default = default_realdata_dir)
}
REALDATA_DIR <- normalizePath(REALDATA_DIR, mustWork = FALSE)

# The split uses inclusive return dates. Section 4 has 1,096 training
# returns and 122 test returns. Use the test dates for both the gamma
# comparison and forecast evaluation.
TRAIN_START <- as.Date(getOption("train_start", default = "2021-09-01"))
TRAIN_END   <- as.Date(getOption("train_end",   default = "2024-08-31"))
TEST_START  <- as.Date(getOption("test_start",  default = "2024-09-01"))
TEST_END    <- as.Date(getOption("test_end",    default = "2024-12-31"))

BTC_CSV_FILE <- file.path(REALDATA_DIR, "Data", "BTC-USD.csv")

# Request one extra day and explicitly retain dates through TEST_END.
# Yahoo's returned date boundaries need not exactly match the query boundaries.
YAHOO_SYMBOL <- "BTC-USD"
YAHOO_FROM <- as.Date("2014-01-01")
YAHOO_TO <- TEST_END + 1L
if (length(TRAIN_START) != 1L || length(TEST_END) != 1L ||
    is.na(TRAIN_START) || is.na(TEST_END) || TRAIN_START >= TEST_END ||
    TRAIN_START <= YAHOO_FROM) stop("Invalid analysis period.")

# A short test run reduces the EDPE grid, test dates and HMC iterations.
FAST_TEST <- isTRUE(getOption("FAST_TEST", default = FALSE))

# GAMMA_GRID controls the positive DPD parameters sent to Stan.
# The table and plot grids can also include zero for the Gaussian EOPE.
GAMMA_GRID <- as.numeric(getOption(
  "gamma_grid",
  default = c(0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)
))

TABLE_GAMMA_GRID <- as.numeric(getOption(
  "table_gamma_grid",
  default = c(0.00, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)
))

PLOT_GAMMA_GRID_OPTION <- as.numeric(getOption(
  "plot_gamma_grid",
  default = c(0.00, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00)
))

# Gamma reported for the EDPE in the paper's method comparison.
SELECTED_GAMMA <- as.numeric(getOption("selected_gamma", default = 0.20))

if (FAST_TEST) {
  GAMMA_GRID <- as.numeric(getOption("fast_gamma_grid", default = SELECTED_GAMMA))
}
GAMMA_GRID <- sort(unique(GAMMA_GRID))
if (any(!is.finite(GAMMA_GRID)) || any(GAMMA_GRID <= 0) || any(GAMMA_GRID > 1)) {
  stop("gamma_grid is for EDPE only and must contain values in (0, 1]. Use table_gamma_grid = 0 to display EOPE.")
}

TABLE_GAMMA_GRID <- sort(unique(TABLE_GAMMA_GRID))
if (any(!is.finite(TABLE_GAMMA_GRID)) || any(TABLE_GAMMA_GRID < 0) || any(TABLE_GAMMA_GRID > 1)) {
  stop("table_gamma_grid must contain values in [0, 1], where 0 denotes EOPE.")
}

PLOT_GAMMA_GRID <- if (is.null(PLOT_GAMMA_GRID_OPTION)) {
  c(0.00, GAMMA_GRID)
} else {
  as.numeric(PLOT_GAMMA_GRID_OPTION)
}
PLOT_GAMMA_GRID <- sort(unique(PLOT_GAMMA_GRID))
if (any(!is.finite(PLOT_GAMMA_GRID)) || any(PLOT_GAMMA_GRID < 0) || any(PLOT_GAMMA_GRID > 1)) {
  stop("plot_gamma_grid must contain values in [0, 1], where 0 denotes EOPE.")
}

# -------------------- PARALLEL FITTING SETTING ------------------------------
# Parallel workers handle different method and date combinations. The
# Stan chains within each of those fits run sequentially by default.
N_CORES_PHYSICAL <- suppressWarnings(parallel::detectCores(logical = FALSE))
if (is.na(N_CORES_PHYSICAL) || N_CORES_PHYSICAL < 1L) {
  N_CORES_PHYSICAL <- suppressWarnings(parallel::detectCores(logical = TRUE))
}
if (is.na(N_CORES_PHYSICAL) || N_CORES_PHYSICAL < 1L) N_CORES_PHYSICAL <- 1L

# The WORKERS option overrides the default number of parallel fits.
RESERVE_CORES <- 2L
FUTURE_WORKERS <- getOption("WORKERS", default = max(1L, N_CORES_PHYSICAL - RESERVE_CORES))
FUTURE_WORKERS <- as.integer(max(1L, FUTURE_WORKERS))

# MCMC_WARMUP and MCMC_SAMPLING count iterations per chain.
# FAST_TEST reduces both counts for a short run.
MCMC_CHAINS        <- 4L
MCMC_WARMUP        <- if (FAST_TEST) 100L else 500L
MCMC_SAMPLING      <- if (FAST_TEST) 100L else 1000L
# MCMC_THIN is the interval between retained draws in each chain.
MCMC_THIN          <- 1L
MCMC_ADAPT_DELTA   <- 0.95
MCMC_MAX_TREEDEPTH <- 12L
STAN_PARALLEL_CHAINS <- 1L
# The fit cache stores summaries. Retain CmdStan draw files when needed.
SAVE_STAN_CSV <- FALSE

# The MY-BM starts vary gamma0, the optimizer's name for the starting
# value of omega. The alpha and beta starts are shared across attempts.
YOHAI_GAMMA0_GRID <- as.numeric(getOption("yohai_gamma0_grid", c(0.02, 0.10, 0.50, 2.00)))
YOHAI_START_ALPHA0 <- as.numeric(getOption("yohai_start_alpha0", 0.15))
YOHAI_START_BETA0 <- as.numeric(getOption("yohai_start_beta0", 0.75))
# These two elements are passed as div and k to the MY-BM fitting routine.
YOHAI_ROB_TUNE_PARS <- c(0.8, 3.0)
YOHAI_OPT_CHOICE <- "Rsolnp"
# Apply the CPU and elapsed-time limits in seconds to each optimizer start.
YOHAI_TIMEOUT_SEC <- as.numeric(getOption("yohai_timeout_sec", 120))
YOHAI_BASE_SEED <- as.integer(getOption("mybm_seed", BASE_SEED))
# Allow a repeat run to retry failed MY-BM fits from the current cache.
YOHAI_RETRY_FAILED <- isTRUE(getOption("yohai_retry_failed",
  getOption("mybm_retry_failed", TRUE)))
if (NEED_BM) {
  if (!length(YOHAI_GAMMA0_GRID) || any(!is.finite(YOHAI_GAMMA0_GRID)) ||
      any(YOHAI_GAMMA0_GRID <= 0)) stop("Invalid yohai_gamma0_grid.")
  if (length(YOHAI_START_ALPHA0) != 1L || length(YOHAI_START_BETA0) != 1L ||
      any(!is.finite(c(YOHAI_START_ALPHA0, YOHAI_START_BETA0))) ||
      min(YOHAI_START_ALPHA0, YOHAI_START_BETA0) < 0 ||
      YOHAI_START_ALPHA0 + YOHAI_START_BETA0 >= 1) stop("Invalid BM starting parameters.")
  if (length(YOHAI_TIMEOUT_SEC) != 1L || !is.finite(YOHAI_TIMEOUT_SEC) ||
      YOHAI_TIMEOUT_SEC <= 0) stop("Invalid yohai_timeout_sec.")
  if (length(YOHAI_BASE_SEED) != 1L || is.na(YOHAI_BASE_SEED) ||
      YOHAI_BASE_SEED < 0) stop("Invalid mybm_seed.")
}

# Lower-tail probability for return VaR and its nominal violation rate.
# The paper uses 0.05 for 95% VaR. Supported probabilities are in (0, 0.5).
VAR_PROB <- as.numeric(getOption("var_prob", default = 0.05))
if (length(VAR_PROB) != 1L || !is.finite(VAR_PROB) || VAR_PROB <= 0 || VAR_PROB >= 0.5) {
  stop("var_prob must be in (0, 0.5).")
}
# Absolute robust z-score threshold for marking returns in Figure 3.
OUTLIER_MAD_CUTOFF <- as.numeric(getOption("outlier_mad_cutoff", default = 5.0))

# The Bayesian fits share a truncated normal prior for omega and a
# uniform prior on the alpha-beta triangle. stat_eps keeps the upper
# bound on alpha + beta strictly below one.
COMPACT <- list(
  omega_lb = 0.20,
  omega_ub = 5.00,
  stat_eps = 1e-4
)

# Mean and standard deviation of the normal prior before truncation.
PRIOR <- list(
  omega_mean = 1.0,
  omega_sd   = 1.0
)

# ------------------------------- DIRECTORIES ---------------------------------
OUT_DIR <- normalizePath(OUT_DIR, mustWork = FALSE)
RUN_DIR <- file.path(OUT_DIR, RUN_TAG)

dir.create(RUN_DIR, showWarnings = FALSE, recursive = TRUE)
RUN_DIR <- normalizePath(RUN_DIR, mustWork = TRUE)

# Read saved results from a completed run and write reports separately.
INPUT_DIR_OPTION <- getOption("realdata_input_dir", default = NULL)
if (RUN_REALDATA_POSTPROCESS) {
  if (is.null(INPUT_DIR_OPTION)) {
    stop("Set realdata_input_dir to a completed run for postprocess.")
  }
  INPUT_RUN_DIR <- normalizePath(INPUT_DIR_OPTION, mustWork = TRUE)
  if (identical(INPUT_RUN_DIR, RUN_DIR)) {
    stop("Use a different RUN_TAG for postprocess output.")
  }
  if (file.exists(file.path(RUN_DIR, "fit_signature.rds")) ||
      length(list.files(file.path(RUN_DIR, "fit_cache"), pattern = "[.]rds$"))) {
    stop("Use a RUN_TAG without fitting caches for postprocess output.")
  }
  # Use the saved input snapshot when available;
  # otherwise use the bundled BTC-USD CSV.
  saved_snapshot <- file.path(INPUT_RUN_DIR, "csv", "downloaded_btc_usd.csv")
  if (file.exists(saved_snapshot)) BTC_CSV_FILE <- saved_snapshot
} else if (!is.null(INPUT_DIR_OPTION)) {
  stop("realdata_input_dir is only used with postprocess mode.")
}

# The Stan model and fit summaries support reruns. The CSV, figure and
# LaTeX directories hold the results from the current run.
STAN_DIR <- file.path(RUN_DIR, "stan")
CACHE_DIR <- file.path(RUN_DIR, "fit_cache")
CSV_DIR <- file.path(RUN_DIR, "csv")
FIGURE_DIR <- file.path(RUN_DIR, "figures")
LATEX_DIR <- file.path(RUN_DIR, "latex_tables")
STAN_CSV_DIR <- file.path(RUN_DIR, "stan_csv")

output_dirs <- c(CSV_DIR, FIGURE_DIR, LATEX_DIR)
if (!RUN_REALDATA_POSTPROCESS) {
  output_dirs <- c(output_dirs, STAN_DIR, CACHE_DIR, STAN_CSV_DIR)
}
for (d in output_dirs) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Prevent hidden multithreading from BLAS/OpenMP/TBB/Stan.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1",
  TBB_NUM_THREADS = "1",
  STAN_NUM_THREADS = "1"
)

# Record the data source and run settings in realdata_manifest.rds.
RUN_MANIFEST <- list(
  BASE_SEED = BASE_SEED,
  OUT_DIR = OUT_DIR,
  RUN_TAG = RUN_TAG,
  RUN_DIR = RUN_DIR,
  DATA_SOURCE = list(provider = DATA_SOURCE, symbol = YAHOO_SYMBOL,
    from = as.character(YAHOO_FROM), request_to = as.character(YAHOO_TO),
    retain_through = as.character(TEST_END), price_column = "BTC-USD.Close",
    return_definition = "100 * diff(log(Close))"),
  TRAIN_START = as.character(TRAIN_START),
  TRAIN_END = as.character(TRAIN_END),
  TEST_START = as.character(TEST_START),
  TEST_END = as.character(TEST_END),
  GAMMA_GRID = GAMMA_GRID,
  TABLE_GAMMA_GRID = TABLE_GAMMA_GRID,
  PLOT_GAMMA_GRID = PLOT_GAMMA_GRID,
  SELECTED_GAMMA = SELECTED_GAMMA,
  ESTIMATION_METHODS = ESTIMATION_METHODS,
  REALDATA_MODE = REALDATA_MODE,
  FUTURE_WORKERS = FUTURE_WORKERS,
  OUTLIER_MAD_CUTOFF = OUTLIER_MAD_CUTOFF,
  FAST_TEST = FAST_TEST,
  MCMC = list(
    chains = MCMC_CHAINS,
    warmup = MCMC_WARMUP,
    sampling = MCMC_SAMPLING,
    thin = MCMC_THIN,
    adapt_delta = MCMC_ADAPT_DELTA,
    max_treedepth = MCMC_MAX_TREEDEPTH,
    stan_parallel_chains = STAN_PARALLEL_CHAINS
  ),
  BM = list(gamma0_grid = YOHAI_GAMMA0_GRID, alpha0 = YOHAI_START_ALPHA0,
    beta0 = YOHAI_START_BETA0, rob_tune = YOHAI_ROB_TUNE_PARS,
    opt_choice = YOHAI_OPT_CHOICE, timeout = YOHAI_TIMEOUT_SEC,
    base_seed = YOHAI_BASE_SEED, retry_failed = YOHAI_RETRY_FAILED),
  VAR_PROB = VAR_PROB,
  COMPACT = COMPACT,
  PRIOR = PRIOR,
  created_at = as.character(Sys.time())
)

message("RUN_TAG: ", RUN_TAG)
message("RUN_DIR: ", RUN_DIR)
message("FAST_TEST: ", FAST_TEST)
message("REALDATA_MODE: ", REALDATA_MODE)
