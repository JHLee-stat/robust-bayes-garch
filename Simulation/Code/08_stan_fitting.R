# ------------------------------- STAN FITTING --------------------------------
# Fit Bayesian methods one path at a time. Store posterior summaries and
# sampler diagnostics together for the downstream tables and forecasts.
clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

# Construct reproducible chain starts within the compact parameter bounds.
make_init_fun <- function(y, seed_base) {
  force(y)
  force(seed_base)
  
  function(chain_id = 1L) {
    seed_i <- as.integer((as.double(seed_base) + 1009 * chain_id) %% .Machine$integer.max)
    set.seed(seed_i)
    
    vy <- stats::var(y)
    if (!is.finite(vy) || vy <= 0) vy <- 1
    
    # Propose the starting persistence and ARCH share, using wider draws
    # on the second diagnostic rerun.
    if (identical(HMC_INIT_PROFILE, "wide")) {
      persist0 <- clamp(0.70 + rnorm(1, 0, 0.10), 0.15, 0.97)
      share0   <- clamp(0.25 + rnorm(1, 0, 0.10), 0.03, 0.90)
    } else {
      persist0 <- clamp(0.75 + rnorm(1, 0, 0.05), 0.20, 0.95)
      share0   <- clamp(0.25 + rnorm(1, 0, 0.05), 0.05, 0.85)
    }
    alpha0   <- clamp(persist0 * share0, 1e-4, 1 - COMPACT$stat_eps - 2e-4)
    beta0    <- clamp(persist0 * (1 - share0), 1e-4, 1 - COMPACT$stat_eps - alpha0 - 1e-4)
    # Use the sample variance and the starting persistence to initialize omega.
    omega0   <- clamp(vy * (1 - alpha0 - beta0), COMPACT$omega_lb + 1e-3, COMPACT$omega_ub - 1e-3)
    
    list(omega = omega0, alpha = alpha0, beta = beta0)
  }
}

# Assemble one training path and the selected method's Stan inputs. Supply
# finite placeholders for tuning parameters unused by the chosen likelihood.
stan_data_for_task <- function(dat, task) {
  y <- as.numeric(dat$y)
  list(
    T = length(y), y = y,
    likelihood = as.integer(task$likelihood),
    gamma = ifelse(is.na(task$gamma), 0.0, as.numeric(task$gamma)),
    nu = ifelse(is.na(task$nu), 7.0, as.numeric(task$nu)),
    omega_lb = COMPACT$omega_lb,
    omega_ub = COMPACT$omega_ub,
    stat_eps = COMPACT$stat_eps,
    omega_prior_mean = PRIOR$omega_mean,
    omega_prior_sd = PRIOR$omega_sd
  )
}

# Save posterior means and 95% equal-tailed interval endpoints. Section 3.4
# uses these stored quantiles for the unadjusted and adjusted intervals.
extract_fit_summary <- function(fit, task, dat, runtime_sec) {
  vars <- c("omega", "alpha", "beta", "persist", "arch_share")
  draws <- posterior::as_draws_df(fit$draws(variables = vars))
  
  out <- base_result_fields(dat, task, runtime_sec, ok = TRUE)
  
  set1 <- function(nm, val) data.table::set(out, i = 1L, j = nm, value = val)
  
  for (v in vars) {
    x <- draws[[v]]
    set1(paste0("est_", v), mean(x))
    set1(paste0("lo_", v),  unname(stats::quantile(x, 0.025, names = FALSE, type = 8)))
    set1(paste0("hi_", v),  unname(stats::quantile(x, 0.975, names = FALSE, type = 8)))
  }
  
  set1("post_cor_ab", stats::cor(draws$alpha, draws$beta))
  set1("boundary_mass", mean(draws$persist > BOUNDARY_CUT))
  
  # Save the sampler diagnostics used to identify fits that need a rerun.
  diag <- tryCatch(posterior::as_draws_df(fit$sampler_diagnostics()), error = function(e) NULL)
  if (!is.null(diag)) {
    set1("n_divergent", as.integer(sum(diag$divergent__, na.rm = TRUE)))
    set1("n_max_treedepth", as.integer(sum(diag$treedepth__ >= MCMC_MAX_TREEDEPTH, na.rm = TRUE)))
  } else {
    set1("n_divergent", NA_integer_)
    set1("n_max_treedepth", NA_integer_)
  }
  
  sm <- tryCatch(fit$summary(variables = vars), error = function(e) NULL)
  if (!is.null(sm)) {
    val <- suppressWarnings(max(sm$rhat, na.rm = TRUE))
    set1("max_rhat", if (is.finite(val)) val else NA_real_)
    
    val <- suppressWarnings(min(sm$ess_bulk, na.rm = TRUE))
    set1("min_ess_bulk", if (is.finite(val)) val else NA_real_)
    
    val <- suppressWarnings(min(sm$ess_tail, na.rm = TRUE))
    set1("min_ess_tail", if (is.finite(val)) val else NA_real_)
  } else {
    set1("max_rhat", NA_real_)
    set1("min_ess_bulk", NA_real_)
    set1("min_ess_tail", NA_real_)
  }
  
  for (v in vars) {
    true_val <- out[[paste0(v, "_true")]]
    lo_val   <- out[[paste0("lo_", v)]]
    hi_val   <- out[[paste0("hi_", v)]]
    
    set1(paste0("cover_", v), as.numeric(lo_val <= true_val & hi_val >= true_val))
    set1(paste0("ci_width_", v), hi_val - lo_val)
  }
  
  out[]
}

# Dispatch MY-BM to its optimizer. For Bayesian tasks, reuse a cached result
# or run Stan on the training path and save its outcome.
fit_one_task <- function(task_row) {
  task <- as.list(task_row)
  if (identical(task$stan_key, "yohai")) return(fit_yohai_task(task_row))
  if (file.exists(task$result_file)) return(readRDS(task$result_file))
  
  dat <- readRDS(task$data_file)
  mod <- get_stan_model(task$stan_key)
  sdata <- stan_data_for_task(dat, task)
  init_fun <- make_init_fun(dat$y, task$stan_seed)
  
  t0 <- proc.time()[["elapsed"]]
  ans <- tryCatch({
    fit <- mod$sample(
      data = sdata,
      seed = as.integer(task$stan_seed),
      chains = MCMC_CHAINS,
      parallel_chains = STAN_PARALLEL_CHAINS,
      iter_warmup = MCMC_WARMUP,
      iter_sampling = MCMC_SAMPLING,
      thin = MCMC_THIN,
      adapt_delta = MCMC_ADAPT_DELTA,
      max_treedepth = MCMC_MAX_TREEDEPTH,
      init = init_fun,
      refresh = 0,
      show_messages = FALSE,
      show_exceptions = FALSE,
      output_dir = if (SAVE_STAN_CSV) STAN_CSV_DIR else NULL
    )
    runtime_sec <- proc.time()[["elapsed"]] - t0
    extract_fit_summary(fit, task, dat, runtime_sec)
  }, error = function(e) {
    runtime_sec <- proc.time()[["elapsed"]] - t0
    base_result_fields(dat, task, runtime_sec, ok = FALSE, error = conditionMessage(e))
  })
  
  saveRDS(ans, task$result_file)
  ans
}

# Pair each design row with every selected method. task_id identifies a
# path-method fit and determines its seed and cache filename.
build_tasks <- function(design, methods) {
  d <- copy(design)
  m <- copy(methods)
  d[, join_key_tmp := 1L]
  m[, join_key_tmp := 1L]
  tasks <- merge(d, m, by = "join_key_tmp", allow.cartesian = TRUE, sort = FALSE)
  tasks[, join_key_tmp := NULL]
  setorder(tasks, theta_id, scenario_id, n, rep, method_order)
  tasks[, task_id := safe_id(data_id, method_id)]
  tasks[, stan_seed := vapply(task_id, make_seed_from_id, integer(1), base_seed = BASE_SEED + 1000000L)]
  tasks[, result_file := fifelse(
    stan_key == "yohai",
    normalizePath(file.path(YOHAI_CACHE_DIR, paste0(task_id, ".rds")), mustWork = FALSE),
    normalizePath(file.path(CACHE_DIR, paste0(task_id, ".rds")), mustWork = FALSE)
  )]
  tasks[]
}

TASKS <- build_tasks(DESIGN, METHODS)
if (anyDuplicated(TASKS$task_id)) stop("Duplicated task_id values detected.")
fwrite(TASKS, file.path(CSV_DIR, "method_fit_tasks.csv"))

# Record the fit settings. Collection adds the final selection and HMC details.
SIM_MANIFEST <- list(
  BASE_SEED = BASE_SEED,
  OUT_DIR = OUT_DIR,
  RUN_TAG = RUN_TAG,
  RUN_DIR = RUN_DIR,
  BURN_IN_DGP = BURN_IN_DGP,
  FAST_TEST = FAST_TEST,
  ESTIMATION_METHODS = ESTIMATION_METHODS,
  use_topup = USE_TOPUP,
  N_REP = N_REP,
  N_GRID = N_GRID,
  THETAS = THETAS,
  SCENARIOS = SCENARIOS,
  METHODS = METHODS,
  MCMC = list(
    chains = MCMC_CHAINS,
    warmup = MCMC_WARMUP,
    sampling = MCMC_SAMPLING,
    thin = MCMC_THIN,
    adapt_delta = MCMC_ADAPT_DELTA,
    max_treedepth = MCMC_MAX_TREEDEPTH,
    stan_parallel_chains = STAN_PARALLEL_CHAINS
  ),
  COMPACT = COMPACT,
  PRIOR = PRIOR,
  BOUNDARY_CUT = BOUNDARY_CUT,
  expected_n_datasets = nrow(DESIGN),
  expected_n_tasks = nrow(TASKS),
  created_at = as.character(Sys.time())
)

message("Total method fits: ", nrow(TASKS), "  (Yohai BM is not a Stan fit.)")
message("Already completed: ", sum(file.exists(TASKS$result_file)))
message("Detected CPU cores: physical=", N_CORES_PHYSICAL, "; reserved=", RESERVE_CORES)
message("Future workers: ", FUTURE_WORKERS,
        "; chains per Stan fit: ", MCMC_CHAINS,
        "; parallel_chains per Stan fit: ", STAN_PARALLEL_CHAINS)
message("RUN_TAG: ", RUN_TAG)
message("RUN_DIR: ", normalizePath(RUN_DIR, mustWork = FALSE))
message("FAST_TEST: ", FAST_TEST, "; N_REP: ", N_REP, "; N_GRID: ", paste(N_GRID, collapse = ","))
