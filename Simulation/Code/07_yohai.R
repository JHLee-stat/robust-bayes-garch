# ------------------------------- YOHAI BM BENCHMARK --------------------------
# Fit the Muler-Yohai bounded-M estimator used as MY-BM in the paper.
# Use the same coefficient order as the Bayesian methods in the fit summaries.
make_yohai_xts <- function(y) {
  # Use consecutive placeholder dates when an xts index is needed.
  xts::xts(as.numeric(y), order.by = as.Date("2000-01-01") + seq_along(y) - 1L)
}

# Fit from a single starting point and check the stationary GARCH constraints.
yohai_bm_est_only <- function(y,
                              initialPars = c(gamma0 = 5e-4,
                                              alpha0 = 0.15,
                                              beta0  = 0.75),
                              robTunePars = c(0.8, 3.0),
                              optChoice = "Rsolnp",
                              optControl = list(trace = 0)) {
  if (!requireNamespace("robustGarch", quietly = TRUE)) {
    stop("Package 'robustGarch' is required.")
  }

  y <- as.numeric(y)
  if (any(!is.finite(y))) stop("y contains non-finite values.")
  if (length(y) < 10L) stop("y is too short.")

  # Pass the bounded-M tuning constants as div and k to robustGarch.
  shared_vars <- list(
    fitMethod = "BM",
    div = robTunePars[1],
    k = robTunePars[2]
  )

  rgFit_local <- getFromNamespace("rgFit_local", "robustGarch")
  fit <- rgFit_local(
    data = y,
    optChoice = optChoice,
    initialPars = initialPars,
    optControl = optControl,
    shared_vars = shared_vars
  )

  est <- fit$fitted_pars
  if (is.null(est) || length(est) < 3L || any(!is.finite(est))) {
    stop("Yohai BM estimation returned non-finite estimates.")
  }

  est <- est[1:3]
  names(est) <- c("omega", "alpha", "beta")

  if (est["omega"] <= 0 || est["alpha"] < 0 || est["beta"] < 0 ||
      est["alpha"] + est["beta"] >= 1) {
    stop("Yohai BM estimate is outside the stationary GARCH region.")
  }

  list(
    est = est,
    objective = fit$objective,
    message = fit$message,
    initial = fit$initialPars,
    sigma = fit$sigma
  )
}

# Vary the starting omega (gamma0) on the same path. Keep the eligible fit
# with the smallest objective and record the starting value that produced it.
fit_yohai_multistart <- function(y) {
  best_co <- NULL
  best_obj <- Inf
  best_start <- NA_real_
  n_ok <- 0L
  last_err <- NA_character_

  for (g in YOHAI_GAMMA0_GRID) {
    ft <- tryCatch({
      setTimeLimit(cpu = YOHAI_TIMEOUT_SEC, elapsed = YOHAI_TIMEOUT_SEC, transient = TRUE)
      f <- yohai_bm_est_only(
        y = y,
        initialPars = c(
          gamma0 = g,
          alpha0 = YOHAI_START_ALPHA0,
          beta0  = YOHAI_START_BETA0
        ),
        robTunePars = YOHAI_ROB_TUNE_PARS,
        optChoice = YOHAI_OPT_CHOICE,
        optControl = list(trace = 0)
      )
      setTimeLimit()
      f
    }, error = function(e) {
      setTimeLimit()
      last_err <<- conditionMessage(e)
      NULL
    })

    if (is.null(ft)) next

    obj <- tryCatch(as.numeric(ft$objective), error = function(e) NA_real_)
    co <- tryCatch(ft$est, error = function(e) NULL)
    if (is.finite(obj) && !is.null(co) && all(is.finite(co))) {
      n_ok <- n_ok + 1L
      if (obj < best_obj) {
        best_obj <- obj
        best_co <- co
        best_start <- as.numeric(g)
      }
    }
  }

  if (is.null(best_co)) {
    stop("All Yohai multi-start fits failed. Last error: ", last_err)
  }

  attr(best_co, "objective") <- best_obj
  attr(best_co, "n_start_ok") <- n_ok
  attr(best_co, "start_gamma0") <- best_start
  best_co
}

# Record the shared task, method and path identifiers for both fitting engines.
base_result_fields <- function(dat, task, runtime_sec, ok = TRUE, error = NA_character_) {
  data.table(
    ok = ok,
    error = error,
    runtime_sec = runtime_sec,
    task_id = task$task_id,
    result_file = task$result_file,
    original_result_file = if ("original_result_file" %in% names(task)) task$original_result_file else NA_character_,
    stan_seed = as.integer(task$stan_seed),
    data_id = dat$data_id,
    theta_id = dat$theta_id,
    scenario_id = dat$scenario_id,
    scenario_tex = dat$scenario_tex,
    scenario_order = as.integer(dat$scenario_order),
    n = as.integer(dat$n),
    rep = if ("rep" %in% names(task)) as.integer(task$rep) else as.integer(dat$rep),
    rep_orig = if ("rep_orig" %in% names(task)) as.integer(task$rep_orig) else as.integer(dat$rep),
    innov = dat$innov,
    contam_prob = as.numeric(dat$contam_prob),
    contam_scale = as.numeric(dat$contam_scale),
    omega_true = as.numeric(dat$omega_true),
    alpha_true = as.numeric(dat$alpha_true),
    beta_true = as.numeric(dat$beta_true),
    persist_true = as.numeric(dat$persist_true),
    arch_share_true = as.numeric(dat$arch_share_true),
    method_id = task$method_id,
    method_group = task$method_group,
    method_tex = task$method_tex,
    method_order = as.integer(task$method_order),
    stan_key = task$stan_key,
    gamma = as.numeric(task$gamma),
    nu = as.numeric(task$nu)
  )
}

# Store the BM point estimates in the shared result format. Posterior interval
# and sampler diagnostic fields are NA for this estimator.
extract_yohai_summary <- function(co, task, dat, runtime_sec) {
  omega_hat <- as.numeric(co["omega"])
  alpha_hat <- as.numeric(co["alpha"])
  beta_hat  <- as.numeric(co["beta"])
  persist_hat <- alpha_hat + beta_hat
  arch_share_hat <- if (is.finite(persist_hat) && abs(persist_hat) > 0) alpha_hat / persist_hat else NA_real_
  attr_num <- function(nm) {
    val <- attr(co, nm, exact = TRUE)
    if (is.null(val) || length(val) == 0L) return(NA_real_)
    as.numeric(val)[1]
  }
  
  out <- base_result_fields(dat, task, runtime_sec, ok = TRUE)
  
  set1 <- function(nm, val) data.table::set(out, i = 1L, j = nm, value = val)
  
  set1("est_omega", omega_hat); set1("lo_omega", NA_real_); set1("hi_omega", NA_real_)
  set1("est_alpha", alpha_hat); set1("lo_alpha", NA_real_); set1("hi_alpha", NA_real_)
  set1("est_beta", beta_hat); set1("lo_beta", NA_real_); set1("hi_beta", NA_real_)
  set1("est_persist", persist_hat); set1("lo_persist", NA_real_); set1("hi_persist", NA_real_)
  set1("est_arch_share", arch_share_hat); set1("lo_arch_share", NA_real_); set1("hi_arch_share", NA_real_)
  set1("post_cor_ab", NA_real_)
  set1("boundary_mass", NA_real_)
  set1("n_divergent", NA_integer_)
  set1("n_max_treedepth", NA_integer_)
  set1("max_rhat", NA_real_)
  set1("min_ess_bulk", NA_real_)
  set1("min_ess_tail", NA_real_)
  set1("yohai_objective", attr_num("objective"))
  set1("yohai_n_start_ok", as.integer(attr_num("n_start_ok")))
  set1("yohai_start_gamma0", attr_num("start_gamma0"))
  
  for (v in c("omega", "alpha", "beta", "persist", "arch_share")) {
    set1(paste0("cover_", v), NA_real_)
    set1(paste0("ci_width_", v), NA_real_)
  }
  
  out[]
}

# Reuse the MY-BM cache and keep a result row when all optimizer starts fail.
fit_yohai_task <- function(task_row) {
  task <- as.list(task_row)
  if (file.exists(task$result_file)) return(readRDS(task$result_file))
  
  dat <- readRDS(task$data_file)
  t0 <- proc.time()[["elapsed"]]
  
  ans <- tryCatch({
    co <- fit_yohai_multistart(dat$y)
    runtime_sec <- proc.time()[["elapsed"]] - t0
    extract_yohai_summary(co, task, dat, runtime_sec)
  }, error = function(e) {
    setTimeLimit()  # reset on error/timeout
    runtime_sec <- proc.time()[["elapsed"]] - t0
    base_result_fields(dat, task, runtime_sec, ok = FALSE, error = conditionMessage(e))
  })
  
  saveRDS(ans, task$result_file)
  ans
}
