# ------------------------------- FORECASTS -----------------------------------
# Produce one-step-ahead variance and VaR forecasts on the test sample.
# forecast_paths.csv stores one row per method and test date.

# Equation (19) uses the window-specific coefficients in par and the observed
# returns y through time t. Initialize Eq. (12) with r_0^2 = h_0 = r_1^2 so
# sigma2 starts at h_1. Each return y[i] updates h_i to h_{i+1}.
forecast_sigma2 <- function(par, y) {
  omega <- as.numeric(par[["omega"]])
  alpha <- as.numeric(par[["alpha"]])
  beta <- as.numeric(par[["beta"]])
  y <- as.numeric(y)
  n <- length(y)
  if (n < 1L || any(!is.finite(c(omega, alpha, beta)))) return(NA_real_)

  sigma2 <- omega + alpha * y[1]^2 + beta * y[1]^2
  for (i in seq_len(n)) {
    sigma2 <- omega + alpha * y[i]^2 + beta * sigma2
  }
  sigma2
}

# The 95% VaR in Section 4.2 uses the 0.05 innovation quantile. Use a
# unit-variance Student-t quantile for each Student-t EOPE and a standard
# normal quantile for the Gaussian EOPE, EDPE and MY-BM.
var_quantile <- function(method_row) {
  method <- as.list(method_row)
  if (isTRUE(as.integer(method$likelihood) == 3L)) {
    # The sqrt((nu - 2) / nu) factor rescales the usual t quantile
    # to the unit-variance innovation scale.
    stats::qt(VAR_PROB, df = as.numeric(method$nu)) * sqrt((as.numeric(method$nu) - 2) / as.numeric(method$nu))
  } else {
    stats::qnorm(VAR_PROB)
  }
}

# Use the fit on the observed history to predict the return's variance
# and VaR on TEST_DATA$Date[step]. The target return is used for scoring.
forecast_one_step <- function(method_row, step) {
  # history contains the observed returns available before the target date.
  history <- history_for_step(step)

  fit <- fit_window(
    y = history,
    method_row = method_row,
    step = step,
    step_date = TEST_DATA$Date[step]
  )

  # Plug in posterior means for EOPE and EDPE and fitted coefficients for MY-BM.
  # sigma2_hat is the forecast of h_{t+1|t}, in squared percentage points.
  est <- fit$estimates[1]
  sigma2_hat <- if (isTRUE(fit$ok)) {
    forecast_sigma2(as.list(est[, .(omega, alpha, beta)]), history)
  } else {
    NA_real_
  }
  # ok requires a completed fit and a finite positive variance forecast.
  ok <- isTRUE(fit$ok) && is.finite(sigma2_hat) && sigma2_hat > 0
  if (!ok) sigma2_hat <- NA_real_
  # Scale the innovation quantile by the forecast standard deviation.
  # var_hat is the resulting return threshold in percentage points.
  var_hat <- sqrt(sigma2_hat) * var_quantile(method_row)
  # realized is the log return on the target date, in percentage points.
  realized <- TEST_DATA$Log_return[step]

  cbind(
    method_fields(method_row),
    data.table(
      step = as.integer(step),
      date = TEST_DATA$Date[step],
      n_obs = length(history),
      realized_return = realized,
      # Squared return on the forecast date, used as the variance proxy.
      realized_return2 = realized^2,
      omega = est$omega,
      alpha = est$alpha,
      beta = est$beta,
      sigma2_hat = sigma2_hat,
      # var_05 follows the paper's default 0.05 tail level. Values use VAR_PROB.
      var_05 = var_hat,
      # A violation is a return below the forecast lower-tail quantile.
      violation = as.logical(realized < var_hat),
      ok = ok
    )
  )
}

forecast_one_method <- function(i) {
  method_row <- METHODS[i]
  message("Collecting forecasts ", method_row$method_id, " across ", nrow(TEST_DATA), " test day(s)")
  rbindlist(lapply(seq_len(nrow(TEST_DATA)), function(step) forecast_one_step(method_row, step)), fill = TRUE)
}

# Fit each requested method and date before collecting the forecast paths.
# forecast_one_step() then uses the fitted summaries in the cache.
FORECAST_FIT_TASKS <- make_fit_tasks(seq_len(nrow(TEST_DATA)))
run_all_fits(FORECAST_FIT_TASKS, label = "Forecast fits")

FORECAST_PATHS <- rbindlist(lapply(seq_len(nrow(METHODS)), forecast_one_method), fill = TRUE)
fwrite(FORECAST_PATHS, file.path(CSV_DIR, "forecast_paths.csv"))

# Section 4 compares all methods over the same 122 test dates. n_requested
# counts the scheduled dates and n_forecasts counts the usable forecasts.
# The VaR violation rate divides n_violations by n_forecasts. RMSE, MAE and
# QLIKE score the variance forecasts against squared returns on usable dates.
FORECAST_METRICS <- FORECAST_PATHS[, {
  # good marks dates with a usable variance, VaR and realized return proxy.
  # n_failed counts requested dates outside this set.
  good <- !is.na(ok) & ok & is.finite(sigma2_hat) & sigma2_hat > 0 &
    is.finite(var_05) & is.finite(realized_return2)
  z <- .SD[good]
  list(n_requested = .N, n_forecasts = nrow(z), n_failed = sum(!good),
    n_violations = sum(z$violation),
    violation_rate = if (nrow(z)) mean(z$violation) else NA_real_,
    rmse = if (nrow(z)) sqrt(mean((z$realized_return2 - z$sigma2_hat)^2)) else NA_real_,
    mae = if (nrow(z)) mean(abs(z$realized_return2 - z$sigma2_hat)) else NA_real_,
    qlike = mean_qlike(z$realized_return2, z$sigma2_hat))
}, by = .(method_id, method_group, method_tex, method_order, stan_key, likelihood, gamma, nu)]

# Link diagnostic summaries for the training and forecast fits to their steps.
FIT_DIAGNOSTICS <- rbindlist(c(list(TRAINING_DIAGNOSTICS),
  lapply(seq_len(nrow(FORECAST_FIT_TASKS)), function(i) {
    task <- FORECAST_FIT_TASKS[i]
    read_fit_cache(task$result_file, METHODS[task$method_index],
                   task$step, task$date, task$n_obs)$diagnostics
  })), fill = TRUE)
fwrite(FIT_DIAGNOSTICS, file.path(CSV_DIR, "fit_diagnostics.csv"))
if (any(FORECAST_METRICS$n_failed > 0L)) {
  warning("Some forecasts failed; inspect n_requested/n_forecasts/n_failed and fit_diagnostics.csv.")
}

# Combine the coefficients fitted once on the full training sample with
# the scores from the day-specific expanding-window forecasts.
REALDATA_SUMMARY <- merge(
  TRAINING_ESTIMATES[, .(method_id, method_group, method_tex, method_order,
                         stan_key, likelihood, gamma, nu, omega, alpha, beta, persist, arch_share)],
  FORECAST_METRICS[, .(method_id, rmse, mae, qlike,
                       violation_rate, n_violations, n_forecasts, n_requested, n_failed)],
  by = "method_id",
  all.x = TRUE,
  sort = TRUE
)
setorder(REALDATA_SUMMARY, method_order)
setcolorder(REALDATA_SUMMARY, c(
  "method_id", "method_group", "method_tex", "method_order",
  "stan_key", "likelihood", "gamma", "nu",
  "omega", "alpha", "beta", "persist", "arch_share",
  "rmse", "mae", "qlike", "violation_rate", "n_violations", "n_forecasts", "n_requested", "n_failed"
))

fwrite(FORECAST_METRICS, file.path(CSV_DIR, "forecast_metrics.csv"))
fwrite(REALDATA_SUMMARY, file.path(CSV_DIR, "realdata_summary.csv"))

RUN_MANIFEST$n_train <- nrow(TRAIN_DATA)
RUN_MANIFEST$n_test <- nrow(TEST_DATA)
RUN_MANIFEST$forecast_fit_tasks <- FORECAST_FIT_TASKS
RUN_MANIFEST$output_files <- c(
  RUN_MANIFEST$output_files,
  list(
    forecast_paths = file.path(CSV_DIR, "forecast_paths.csv"),
    forecast_metrics = file.path(CSV_DIR, "forecast_metrics.csv"),
    realdata_summary = file.path(CSV_DIR, "realdata_summary.csv")
  )
)
saveRDS(RUN_MANIFEST, file.path(RUN_DIR, "realdata_manifest.rds"))
