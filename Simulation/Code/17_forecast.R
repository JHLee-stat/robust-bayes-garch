# ------------------------------- SECTION 3.5 ---------------------------------
# Start at h_1 and filter through y[n - 1] to obtain h_n.
last_filtered_variance <- function(y, omega, alpha, beta, h) {
  for (t in seq_along(y)[-1L]) h <- omega + alpha * y[t - 1L]^2 + beta * h
  h
}
last_filtered_variance <- compiler::cmpfun(last_filtered_variance)

# Recover the true variance at the final training observation.
terminal_variance <- function(dat, theta, burn_in) {
  h_last <- dat$sigma2_n
  if (is.null(h_last)) {
    # Legacy dataset files store the seed and the path. Replay the original
    # draw order and check the saved observations before using the true state.
    if (length(dat$data_seed) != 1L || !is.finite(dat$data_seed)) {
      stop("Missing simulation seed for ", dat$data_id, ".", call. = FALSE)
    }
    set.seed(dat$data_seed)
    replay <- simulate_garch11(dat$n, theta, burn = burn_in, innov = dat$innov,
                               contam_prob = dat$contam_prob, contam_scale = dat$contam_scale)
    error <- max(abs(dat$y - replay$y) / pmax(1, abs(dat$y)))
    if (!is.finite(error) || error >= 1e-12) {
      stop("Original training path replay differs for ", dat$data_id, ".", call. = FALSE)
    }
    h_last <- replay$sigma2_n
  }
  if (length(h_last) != 1L || !is.finite(h_last) || h_last <= 0) {
    stop("Invalid true terminal variance for ", dat$data_id, ".", call. = FALSE)
  }
  initial_h <- theta[1L] / (1 - theta[2L] - theta[3L])
  h_check <- last_filtered_variance(dat$y, theta[1L], theta[2L], theta[3L], initial_h)
  # At n = 1000 the true filter forgets this approximation to its first state.
  if (!isTRUE(abs(h_check - h_last) / max(1, abs(h_last)) < 1e-12)) {
    stop("Terminal variance check failed for ", dat$data_id, ".", call. = FALSE)
  }
  unname(h_last)
}

# Extend one training path using the true parameters. Compute one-step-ahead
# predictions with each method's fixed in-sample estimates.
forecast_one_path <- function(fits, saved, seed) {
  dat <- read_saved_dataset(saved, fits)
  y <- dat$y
  theta <- setNames(unlist(dat[paste0(PARAMETERS, "_true")], use.names = FALSE), PARAMETERS)
  sigma2_n <- terminal_variance(dat, theta, saved$burn_in)
  set.seed(seed)
  eps <- std_innov(FORECAST_HORIZON, dat$innov)
  # All methods share the same continuation, with standardized innovations
  # and zero added innovation contamination over the forecast horizon.
  future_h <- numeric(FORECAST_HORIZON)
  predictions <- matrix(NA_real_, FORECAST_HORIZON, nrow(fits))
  previous_x <- y[length(y)]
  true_h <- sigma2_n
  fit_ok <- fits$ok
  w <- ifelse(fit_ok, fits$est_omega, NA_real_)
  a <- ifelse(fit_ok, fits$est_alpha, NA_real_)
  b <- ifelse(fit_ok, fits$est_beta, NA_real_)
  if (any(!is.finite(c(w[fit_ok], a[fit_ok], b[fit_ok]))) ||
      any(w[fit_ok] <= 0 | a[fit_ok] < 0 | b[fit_ok] < 0)) {
    stop("Invalid successful estimates on path ", dat$data_id, ".", call. = FALSE)
  }
  # The fitted filter uses Eq. (12). Each fixed estimate is applied to the
  # training sample and then updated one observation at a time by Eq. (19).
  fitted_h <- last_filtered_variance(y, w, a, b, w + (a + b) * y[1L]^2)
  # The current observation updates both variances for the next step.
  for (t in seq_len(FORECAST_HORIZON)) {
    true_h <- theta[1L] + theta[2L] * previous_x^2 + theta[3L] * true_h
    fitted_h <- w + a * previous_x^2 + b * fitted_h
    future_h[t] <- true_h
    predictions[t, ] <- fitted_h
    previous_x <- sqrt(true_h) * eps[t]
  }
  valid_predictions <- predictions[, fit_ok, drop = FALSE]
  if (any(!is.finite(future_h) | future_h <= 0) ||
      any(!is.finite(valid_predictions) | valid_predictions <= 0)) {
    stop("Invalid forecast variance on path ", dat$data_id, ".", call. = FALSE)
  }
  # Score variance forecasts against the true conditional variance. QLIKE
  # uses the ratio of the true to the predicted variance.
  ratio <- future_h / predictions
  absolute_error <- abs(predictions - future_h)
  # Average forecast losses within a path before taking Monte Carlo averages.
  losses <- fits[, .(data_id, theta_id, scenario_id, n, rep, rep_orig, method_id, ok,
                     est_omega, est_alpha, est_beta)]
  losses[, `:=`(QLIKE = colMeans(pmax(ratio - 1 - log(ratio), 0)),
                MAE = colMeans(absolute_error), RMSE = sqrt(colMeans(absolute_error^2)))]
  valid_losses <- losses[ok == TRUE, .(QLIKE, MAE, RMSE)]
  if (any(!is.finite(unlist(valid_losses)))) {
    stop("Invalid loss on path ", dat$data_id, ".", call. = FALSE)
  }
  state <- fits[1L, .(data_id, theta_id, scenario_id, n, rep, rep_orig, innov,
                      omega_true, alpha_true, beta_true)]
  state[, `:=`(data_seed = dat$data_seed, forecast_seed = seed, sigma2_n = sigma2_n,
               x_n = y[length(y)], first_future_variance = future_h[1L], H = FORECAST_HORIZON)]
  list(losses = losses, state = state)
}

run_forecast <- function(saved) {
  fits <- select_saved_fits(saved, PAPER_CELLS, FORECAST_N, TABLE_METHODS, "Tables 8-9")
  require_result_columns(fits, paste0("est_", PARAMETERS), "Point estimates")
  if (any(!fits$ok & fits$method_id != "Yohai_BM")) {
    stop("Tables 8-9 require successful posterior summaries on every selected path.", call. = FALSE)
  }
  groups <- split(fits, by = "data_id")
  suffix <- sprintf("_forecast_H%04d", FORECAST_HORIZON)
  seeds <- vapply(paste0(names(groups), suffix), make_seed_from_id,
                  integer(1L), base_seed = FORECAST_BASE_SEED)
  if (anyDuplicated(seeds)) stop("Duplicate forecast seeds.", call. = FALSE)

  # Use a reproducible future seed per path, shared across its methods.
  paths <- with_simulation_rng(lapply(seq_along(groups), function(i) {
    group <- groups[[i]]
    forecast_one_path(group[match(TABLE_METHODS, group$method_id)], saved, seeds[i])
  }))
  losses <- rbindlist(lapply(paths, `[[`, "losses"))
  state <- rbindlist(lapply(paths, `[[`, "state"))
  metrics <- c("MAE", "RMSE", "QLIKE")
  # Estimate the mean loss and its Monte Carlo standard error across paths.
  summary <- losses[, {
    values <- lapply(.SD, function(x) x[ok])
    means <- lapply(values, safe_mean)
    mcse <- setNames(lapply(values, mcse_mean), paste0(metrics, "_MCSE"))
    c(list(H = FORECAST_HORIZON, R = sum(ok), R_selected = .N, n_failed = sum(!ok)), means, mcse)
  }, by = .(theta_id, scenario_id, n, method_id), .SDcols = metrics]

  fwrite(losses, file.path(CSV_DIR, "forecast_replication_losses.csv"))
  fwrite(state, file.path(CSV_DIR, "forecast_path_manifest.csv"))
  fwrite(summary, file.path(CSV_DIR, "forecast_summary.csv"))
  write_forecast_tables(summary)
  message("Section 3.5: ", nrow(summary), " forecasting summaries from ", nrow(state), " paths.")
  invisible(summary)
}
