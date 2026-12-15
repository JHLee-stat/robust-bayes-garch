# Fit GARCH(1,1) on the training sample and the growing histories used
# in Section 4. Each method-step fit yields an estimates row and a diagnostics
# row for the forecast code and exported results.

# Fit the Muler-Yohai bounded-M estimator to a vector of percentage log
# returns from one optimizer starting point. Return the GARCH coefficients
# in the same omega, alpha, beta order used by the Bayesian methods.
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

# Vary the starting value of omega and keep the stationary fit with the
# smallest finite bounded-M objective.
# n_start_ok records the number of eligible starts, and start_gamma0
# records the starting omega of the selected fit.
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


# ------------------------------- FITTING -------------------------------------
# Construct reproducible chain starts inside the Bayesian parameter bounds.
# Initial persistence and ARCH share determine the starting alpha and beta.
make_init_fun <- function(y, seed_base) {
  force(y)
  force(seed_base)

  function(chain_id = 1L) {
    seed_i <- as.integer((as.integer(seed_base) + 1009L * as.integer(chain_id)) %% .Machine$integer.max)
    set.seed(seed_i)

    vy <- stats::var(y)
    if (!is.finite(vy) || vy <= 0) vy <- 1

    # persist0 and share0 propose alpha + beta and alpha / (alpha + beta)
    # before clipping the individual starting coefficients.
    persist0 <- clamp(0.75 + rnorm(1, 0, 0.05), 0.20, 0.95)
    share0 <- clamp(0.25 + rnorm(1, 0, 0.05), 0.05, 0.85)
    alpha0 <- clamp(persist0 * share0, 1e-4, 1 - COMPACT$stat_eps - 2e-4)
    beta0 <- clamp(persist0 * (1 - share0), 1e-4, 1 - COMPACT$stat_eps - alpha0 - 1e-4)
    # Set the starting omega from the sample variance and persistence,
    # then constrain it to the interior of the prior support.
    omega0 <- clamp(vy * (1 - alpha0 - beta0), COMPACT$omega_lb + 1e-3, COMPACT$omega_ub - 1e-3)

    list(omega = omega0, alpha = alpha0, beta = beta0)
  }
}

# Translate a method registry row into the Stan data list. Inactive gamma
# and nu receive valid placeholders so that every Stan data field has a value.
stan_data_for_method <- function(y, method_row) {
  method <- as.list(method_row)
  list(
    T = length(y),
    y = as.numeric(y),
    likelihood = as.integer(method$likelihood),
    gamma = ifelse(is.na(method$gamma), 0.0, as.numeric(method$gamma)),
    nu = ifelse(is.na(method$nu), 7.0, as.numeric(method$nu)),
    omega_lb = COMPACT$omega_lb,
    omega_ub = COMPACT$omega_ub,
    stat_eps = COMPACT$stat_eps,
    omega_prior_mean = PRIOR$omega_mean,
    omega_prior_sd = PRIOR$omega_sd
  )
}

# Use one summary file per estimator and step within the current run tag.
fit_cache_file <- function(method_row, step) {
  method <- as.list(method_row)
  step_lab <- if (step == 0L) "training" else sprintf("step_%03d", step)
  file.path(CACHE_DIR, paste0(method$method_id, "_", step_lab, ".rds"))
}


# Attach the estimator ID and tuning values to each exported result row.
method_fields <- function(method_row) {
  method <- as.list(method_row)
  data.table(
    method_id = method$method_id,
    method_group = method$method_group,
    method_tex = method$method_tex,
    method_order = as.integer(method$method_order),
    stan_key = method$stan_key,
    likelihood = as.integer(method$likelihood),
    gamma = ifelse(is.na(method$gamma), NA_real_, as.numeric(method$gamma)),
    nu = ifelse(is.na(method$nu), NA_real_, as.numeric(method$nu))
  )
}

# The posterior means of omega, alpha and beta are the point estimates used
# in forecasts. The lo_* and hi_* columns hold 95% equal-tailed intervals.
# ok marks successful extraction of the fit summary. The diagnostic values
# describe the sampling quality.
extract_fit_summary <- function(fit, method_row, step, step_date, n_obs, runtime_sec) {
  # draws contains parameter samples, sm has summaries by parameter,
  # and diag has diagnostics for each sampling transition.
  vars <- c("omega", "alpha", "beta", "persist", "arch_share")
  draws <- posterior::as_draws_df(fit$draws(variables = vars))
  sm <- fit$summary(variables = vars)
  diag <- tryCatch(posterior::as_draws_df(fit$sampler_diagnostics()), error = function(e) NULL)

  base <- method_fields(method_row)
  estimates <- cbind(
    base,
    data.table(
      step = as.integer(step),
      date = as.character(step_date),
      n_obs = as.integer(n_obs),
      omega = mean(draws$omega),
      alpha = mean(draws$alpha),
      beta = mean(draws$beta),
      persist = mean(draws$persist),
      # Average the ARCH share computed within each posterior draw.
      arch_share = mean(draws$arch_share),
      lo_omega = unname(stats::quantile(draws$omega, 0.025, names = FALSE, type = 8)),
      hi_omega = unname(stats::quantile(draws$omega, 0.975, names = FALSE, type = 8)),
      lo_alpha = unname(stats::quantile(draws$alpha, 0.025, names = FALSE, type = 8)),
      hi_alpha = unname(stats::quantile(draws$alpha, 0.975, names = FALSE, type = 8)),
      lo_beta = unname(stats::quantile(draws$beta, 0.025, names = FALSE, type = 8)),
      hi_beta = unname(stats::quantile(draws$beta, 0.975, names = FALSE, type = 8))
    )
  )

  # Summarize the reported parameters by maximum R-hat and minimum
  # bulk and tail ESS. Count divergences across the sampling chains.
  diagnostics <- cbind(
    base,
    data.table(
      step = as.integer(step),
      max_rhat = suppressWarnings(max(sm$rhat, na.rm = TRUE)),
      min_ess_bulk = suppressWarnings(min(sm$ess_bulk, na.rm = TRUE)),
      min_ess_tail = suppressWarnings(min(sm$ess_tail, na.rm = TRUE)),
      n_divergent = if (is.null(diag)) NA_integer_ else as.integer(sum(diag$divergent__, na.rm = TRUE)),
      runtime_sec = as.numeric(runtime_sec),
      ok = TRUE,
      error = NA_character_
    )
  )

  list(ok = TRUE, estimates = estimates, diagnostics = diagnostics)
}

# Preserve the method and step in the outputs even when the estimates are
# missing. Later modules use these rows to account for failed forecasts.
failed_fit_summary <- function(method_row, step, step_date, n_obs, runtime_sec, error) {
  base <- method_fields(method_row)
  estimates <- cbind(
    base,
    data.table(
      step = as.integer(step),
      date = as.character(step_date),
      n_obs = as.integer(n_obs),
      omega = NA_real_,
      alpha = NA_real_,
      beta = NA_real_,
      persist = NA_real_,
      arch_share = NA_real_,
      lo_omega = NA_real_,
      hi_omega = NA_real_,
      lo_alpha = NA_real_,
      hi_alpha = NA_real_,
      lo_beta = NA_real_,
      hi_beta = NA_real_
    )
  )

  diagnostics <- cbind(
    base,
    data.table(
      step = as.integer(step),
      max_rhat = NA_real_,
      min_ess_bulk = NA_real_,
      min_ess_tail = NA_real_,
      n_divergent = NA_integer_,
      runtime_sec = as.numeric(runtime_sec),
      ok = FALSE,
      error = as.character(error)
    )
  )

  list(ok = FALSE, estimates = estimates, diagnostics = diagnostics)
}

refresh_fit_metadata <- function(ans, method_row) {
  base <- method_fields(method_row)
  meta_cols <- names(base)

  for (slot in c("estimates", "diagnostics")) {
    if (!is.null(ans[[slot]]) && nrow(ans[[slot]]) > 0L) {
      tab <- as.data.table(ans[[slot]])
      old_meta_cols <- intersect(meta_cols, names(tab))
      if (length(old_meta_cols) > 0L) tab[, (old_meta_cols) := NULL]
      ans[[slot]] <- cbind(base[rep(1L, nrow(tab))], tab)
    }
  }

  ans
}

read_fit_cache <- function(result_file, method_row, step = NULL, step_date = NULL, n_obs = NULL) {
  ans <- refresh_fit_metadata(readRDS(result_file), method_row)
  request_step <- as.integer(step)
  request_n_obs <- as.integer(n_obs)
  # The training fit and first forecast share the same return history.
  # Attach the date and step of the current request to the cached results.
  for (slot in c("estimates", "diagnostics")) {
    if (!is.null(step)) ans[[slot]][, step := request_step]
    if (!is.null(step_date) && (slot == "estimates" || "date" %in% names(ans[[slot]]))) {
      ans[[slot]][, date := as.character(step_date)]
    }
    if (!is.null(n_obs) && "n_obs" %in% names(ans[[slot]])) {
      ans[[slot]][, n_obs := request_n_obs]
    }
  }
  if (identical(as.character(method_row$stan_key), "yohai")) {
    # A cache hit means the summary was read from disk, including
    # summaries created earlier in the current run.
    ans$diagnostics[, cache_hit := TRUE]
  }
  ans
}


# The estimator definitions, optimizer settings and versions enter
# the MY-BM history fingerprint and its recorded seed.
BM_SIGNATURE <- if (HAS_BM_METHODS) list(
  schema = 1L, estimator = deparse(body(yohai_bm_est_only)),
  multistart = deparse(body(fit_yohai_multistart)), R = R.version.string,
  packages = vapply(c("robustGarch", "Rsolnp", "xts"),
    function(p) as.character(utils::packageVersion(p)), ""),
  gamma0_grid = YOHAI_GAMMA0_GRID, alpha0 = YOHAI_START_ALPHA0,
  beta0 = YOHAI_START_BETA0, rob_tune = YOHAI_ROB_TUNE_PARS,
  opt_choice = YOHAI_OPT_CHOICE, timeout = YOHAI_TIMEOUT_SEC,
  base_seed = YOHAI_BASE_SEED, rng_kind = RNGkind()) else NULL
RUN_MANIFEST$BM_SIGNATURE <- BM_SIGNATURE

# Hash the returns, dates and fitting settings. The training fit and
# forecast step 1 use the same history and get the same MY-BM seed.
bm_cache_key <- function(y, step) {
  dates <- if (step <= 1L) TRAIN_DATA$Date else
    c(TRAIN_DATA$Date, TEST_DATA$Date[seq_len(step - 1L)])
  hash_object(list(y = as.numeric(y), dates = as.character(dates), signature = BM_SIGNATURE))
}

fit_bm_window <- function(y, method_row, step, step_date) {
  # key is the history fingerprint used for the MY-BM seed. The fit
  # filename is based on method_id and step.
  key <- bm_cache_key(y, step)
  seed <- as.integer((strtoi(substr(key, 1L, 7L), base = 16L) +
    as.double(YOHAI_BASE_SEED)) %% 2147483646 + 1)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  fit_warnings <- character()
  ans <- tryCatch(withCallingHandlers({
    co <- fit_yohai_multistart(y)
    if (!all(c("omega", "alpha", "beta") %in% names(co)) ||
        any(!is.finite(co)) || co["omega"] <= 0 || min(co[c("alpha", "beta")]) < 0 ||
        sum(co[c("alpha", "beta")]) >= 1) stop("Invalid MY-BM coefficients.")
    result <- failed_fit_summary(method_row, step, step_date, length(y), 0, NA_character_)
    result$ok <- TRUE
    p <- unname(co["alpha"] + co["beta"])
    result$estimates[, `:=`(omega = unname(co["omega"]), alpha = unname(co["alpha"]),
      beta = unname(co["beta"]), persist = p,
      arch_share = if (p > 0) unname(co["alpha"]) / p else NA_real_)]
    result$diagnostics[, `:=`(ok = TRUE, error = NA_character_,
      yohai_objective = as.numeric(attr(co, "objective")),
      yohai_n_start_ok = as.integer(attr(co, "n_start_ok")),
      yohai_start_gamma0 = as.numeric(attr(co, "start_gamma0")))]
    result
  }, warning = function(w) {
    fit_warnings <<- c(fit_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) failed_fit_summary(method_row, step, step_date, length(y), 0,
                                           conditionMessage(e)))
  ans$diagnostics[, `:=`(runtime_sec = proc.time()[["elapsed"]] - t0, cache_hit = FALSE,
    warnings = paste(unique(fit_warnings), collapse = " | "), cache_key = key, seed = seed)]
  ans
}

# Existing Stan summaries are reusable. A cached MY-BM failure can be
# scheduled again when YOHAI_RETRY_FAILED is enabled.
cache_reusable <- function(path, method_row) {
  if (!file.exists(path)) return(FALSE)
  if (!identical(as.character(method_row$stan_key), "yohai")) return(TRUE)
  old <- tryCatch(readRDS(path), error = function(e) NULL)
  !is.null(old) && (isTRUE(old$ok) || !YOHAI_RETRY_FAILED)
}

# Use the cached summary or fit the requested method on y. Either fitting
# engine returns an estimates table and a diagnostics table for reporting.
fit_window <- function(y, method_row, step, step_date = NA, retry_failed = FALSE) {
  step <- as.integer(step)
  method <- as.list(method_row)
  cache_file <- fit_cache_file(method_row, step)
  if (file.exists(cache_file) && (!retry_failed || cache_reusable(cache_file, method_row))) {
    return(read_fit_cache(cache_file, method_row, step, step_date, length(y)))
  }
  if (identical(as.character(method$stan_key), "yohai")) {
    ans <- fit_bm_window(y, method_row, step, step_date)
    saveRDS(ans, cache_file)
    return(ans)
  }

  mod <- get_stan_model(method$stan_key)
  seed <- make_seed_from_id(paste(method$method_id, step, sep = "_"), BASE_SEED)
  t0 <- proc.time()[["elapsed"]]

  ans <- tryCatch({
    fit <- mod$sample(
      data = stan_data_for_method(y, method_row),
      seed = seed,
      chains = MCMC_CHAINS,
      parallel_chains = STAN_PARALLEL_CHAINS,
      iter_warmup = MCMC_WARMUP,
      iter_sampling = MCMC_SAMPLING,
      thin = MCMC_THIN,
      adapt_delta = MCMC_ADAPT_DELTA,
      max_treedepth = MCMC_MAX_TREEDEPTH,
      init = make_init_fun(y, seed),
      refresh = 0,
      show_messages = FALSE,
      show_exceptions = FALSE,
      output_dir = if (SAVE_STAN_CSV) STAN_CSV_DIR else NULL
    )
    runtime_sec <- proc.time()[["elapsed"]] - t0
    extract_fit_summary(fit, method_row, step, step_date, length(y), runtime_sec)
  }, error = function(e) {
    runtime_sec <- proc.time()[["elapsed"]] - t0
    failed_fit_summary(method_row, step, step_date, length(y), runtime_sec, conditionMessage(e))
  })

  saveRDS(ans, cache_file)
  ans
}

# The expanding window ends on the day before the forecast target.
# For test step k, use the training returns and the first k - 1 test returns.
# Step zero supplies the parameter estimates reported in the tables.
history_for_step <- function(step) {
  step <- as.integer(step)
  if (step == 0L || step == 1L) {
    TRAIN_DATA$Log_return
  } else {
    c(TRAIN_DATA$Log_return, TEST_DATA$Log_return[seq_len(step - 1L)])
  }
}

# Pair each method with each requested step and record the sample size.
# A forecast task's date is the date of the return being predicted.
make_fit_tasks <- function(steps) {
  tasks <- CJ(
    method_index = seq_len(nrow(METHODS)),
    step = as.integer(steps),
    sorted = FALSE
  )
  tasks[, method_id := METHODS$method_id[method_index]]
  tasks[, method_order := METHODS$method_order[method_index]]
  tasks[, date := as.Date(NA)]
  tasks[step == 0L, date := max(TRAIN_DATA$Date)]
  tasks[step > 0L, date := TEST_DATA$Date[step]]
  # n_obs counts the returns used in the fit for this step.
  tasks[, n_obs := nrow(TRAIN_DATA) + pmax(step - 1L, 0L)]
  tasks[, result_file := mapply(
    function(i, s) fit_cache_file(METHODS[i], s),
    method_index, step,
    USE.NAMES = FALSE
  )]
  setorder(tasks, -n_obs, method_order)
  tasks[]
}

fit_one_window_task <- function(task) {
  method_row <- METHODS[task$method_index]
  fit_window(
    y = history_for_step(task$step),
    method_row = method_row,
    step = task$step,
    step_date = task$date,
    retry_failed = TRUE
  )
}

# Schedule the method-step fits without reusable summaries.
# Saved summaries let an interrupted analysis pick up completed fits.
run_all_fits <- function(tasks, workers = FUTURE_WORKERS, label = "fits") {
  fit_start_time <- Sys.time()
  cat(label, " started at: ",
      format(fit_start_time, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")

  if (nrow(tasks) == 0L) {
    cat(label, ": no tasks.\n", sep = "")
    return(invisible(tasks))
  }

  task_result_files <- tasks$result_file
  n_total <- nrow(tasks)
  reusable <- vapply(seq_len(nrow(tasks)), function(i) {
    cache_reusable(tasks$result_file[i], METHODS[tasks$method_index[i]])
  }, logical(1))
  n_cached <- sum(reusable)
  # todo holds requests that need a new fit, including eligible MY-BM retries.
  todo <- tasks[!reusable]
  n_todo <- nrow(todo)

  workers_to_use <- if (n_todo > 0L) {
    as.integer(max(1L, min(workers, n_todo)))
  } else {
    0L
  }

  cat(sprintf(
    "%s task summary: total=%d | cached=%d | remaining=%d | workers=%d\n",
    label, n_total, n_cached, n_todo, workers_to_use
  ))

  if (nrow(todo) == 0L) {
    cat(label, ": no remaining fits. Reusing existing cache files.\n", sep = "")
    return(invisible(tasks))
  }

  cat(label, ": running ", n_todo, " remaining fit(s) with ", workers_to_use, " worker(s).\n", sep = "")

  if (workers_to_use > 1L) {
    future::plan(future::multisession, workers = workers_to_use)
    on.exit(future::plan(future::sequential), add = TRUE)
    opts <- furrr::furrr_options(
      seed = TRUE,
      packages = c("data.table", if (HAS_STAN_METHODS) c("cmdstanr", "posterior"),
                   if (HAS_BM_METHODS) c("robustGarch", "Rsolnp", "xts")),
      scheduling = 1
    )

    # For new tasks, report progress by counting fit files written by workers.
    monitor <- if (any(file.exists(todo$result_file))) NULL else callr::r_bg(
      func = function(result_files, n_before, n_todo, n_total, label, start_time) {
        repeat {
          Sys.sleep(5)
          n_cached_now <- sum(file.exists(result_files))
          n_done <- max(0L, min(n_cached_now - n_before, n_todo))
          pct <- 100 * n_done / n_todo
          elapsed_sec <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
          eta_str <- "--:--:--"
          if (n_done > 0L) {
            est_total <- elapsed_sec / n_done * n_todo
            remaining <- max(0, est_total - elapsed_sec)
            eta_str <- format(Sys.time() + remaining, "%H:%M:%S")
          }
          cat(sprintf(
            "\r%s progress: %6.2f%% (%d/%d) | cached total: %d/%d | elapsed: %.1f min | ETA: %s   ",
            label, pct, n_done, n_todo, n_cached_now, n_total, elapsed_sec / 60, eta_str
          ))
          flush.console()
          if (n_done >= n_todo) break
        }
      },
      args = list(
        result_files = task_result_files,
        n_before = n_cached,
        n_todo = n_todo,
        n_total = n_total,
        label = label,
        start_time = fit_start_time
      ),
      stdout = ""
    )
    on.exit(try(monitor$kill(), silent = TRUE), add = TRUE)

    furrr::future_walk(
      seq_len(nrow(todo)),
      function(i) fit_one_window_task(todo[i]),
      .options = opts,
      .progress = FALSE
    )
    try(monitor$kill(), silent = TRUE)
  } else {
    invisible(lapply(seq_len(nrow(todo)), function(i) {
      fit_one_window_task(todo[i])
      n_done <- i
      n_cached_now <- n_cached + n_done
      pct <- 100 * n_done / n_todo
      elapsed_sec <- as.numeric(difftime(Sys.time(), fit_start_time, units = "secs"))
      cat(sprintf(
        "\r%s progress: %6.2f%% (%d/%d) | cached total: %d/%d | elapsed: %.1f min   ",
        label, pct, n_done, n_todo, n_cached_now, n_total, elapsed_sec / 60
      ))
      flush.console()
    }))
  }

  elapsed_min <- as.numeric(difftime(Sys.time(), fit_start_time, units = "mins"))
  n_cached_end <- sum(file.exists(task_result_files))
  cat(sprintf(
    "\r%s progress: 100.00%% (%d/%d) | cached total: %d/%d | elapsed: %.1f min | ETA: done         \n",
    label, n_todo, n_todo, n_cached_end, n_total, elapsed_min
  ))
  cat(label, " finished at: ",
      format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  cat(label, " elapsed time: ", round(elapsed_min, 2), " minutes\n", sep = "")

  invisible(tasks)
}

# Validate the run before publishing any new input, model or report files.
FIT_SIGNATURE <- list(
  schema = 1L,
  data_hash = realdata_input_hash(TRAIN_DATA, TEST_DATA),
  periods = RUN_MANIFEST[c("TRAIN_START", "TRAIN_END", "TEST_START", "TEST_END")],
  fast_test = FAST_TEST,
  methods = fit_method_settings(METHODS),
  base_seed = BASE_SEED,
  mcmc = RUN_MANIFEST$MCMC,
  compact = COMPACT,
  prior = PRIOR,
  bm = BM_SIGNATURE,
  stan = if (HAS_STAN_METHODS) list(
    code = STAN_DPD_T_CODE,
    init = deparse(body(make_init_fun)),
    data = deparse(body(stan_data_for_method)),
    fit = deparse(body(fit_window)),
    seed = deparse(body(make_seed_from_id)),
    R = R.version.string,
    rng_kind = RNGkind(),
    cmdstan = as.character(cmdstanr::cmdstan_version()),
    packages = vapply(c("cmdstanr", "posterior"),
      function(p) as.character(utils::packageVersion(p)), "")
  ) else NULL
)
check_realdata_cache(FIT_SIGNATURE)
write_realdata_inputs()
if (HAS_STAN_METHODS) {
  stan_build <- compile_stan_model()
  STAN_FILES <- stan_build$files
  STAN_EXE_FILES <- stan_build$exe_files
}

TRAINING_FIT_TASKS <- make_fit_tasks(0L)
run_all_fits(TRAINING_FIT_TASKS, label = "Training fits")
TRAINING_FIT_TASKS_ORDERED <- TRAINING_FIT_TASKS[order(method_order)]
TRAINING_FITS_LIST <- lapply(seq_len(nrow(TRAINING_FIT_TASKS_ORDERED)), function(i) {
  task <- TRAINING_FIT_TASKS_ORDERED[i]
  read_fit_cache(task$result_file, METHODS[task$method_index], task$step, task$date, task$n_obs)
})
TRAINING_ESTIMATES <- rbindlist(lapply(TRAINING_FITS_LIST, `[[`, "estimates"), fill = TRUE)
TRAINING_DIAGNOSTICS <- rbindlist(lapply(TRAINING_FITS_LIST, `[[`, "diagnostics"), fill = TRUE)

fwrite(TRAINING_ESTIMATES, file.path(CSV_DIR, "training_estimates.csv"))
fwrite(TRAINING_DIAGNOSTICS, file.path(CSV_DIR, "training_diagnostics.csv"))
if (any(!TRAINING_DIAGNOSTICS$ok)) warning("Some training fits failed; inspect training_diagnostics.csv.")

RUN_MANIFEST$n_train <- nrow(TRAIN_DATA)
RUN_MANIFEST$training_fit_tasks <- TRAINING_FIT_TASKS
RUN_MANIFEST$output_files <- list(
  training_estimates = file.path(CSV_DIR, "training_estimates.csv"),
  training_diagnostics = file.path(CSV_DIR, "training_diagnostics.csv")
)

if (!RUN_REALDATA_FORECASTS) {
  saveRDS(RUN_MANIFEST, file.path(RUN_DIR, "realdata_manifest.rds"))
  message("Training estimates written to: ", file.path(CSV_DIR, "training_estimates.csv"))
}
