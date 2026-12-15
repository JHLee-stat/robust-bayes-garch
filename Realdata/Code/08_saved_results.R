# ------------------------------- SAVED RESULTS -------------------------------
# Recreate the Section 4 displays from the saved result CSVs, not fit caches.
read_saved_realdata <- function(run_dir, name, columns) {
  path <- file.path(run_dir, "csv", name)
  if (!file.exists(path)) stop("Missing saved real-data results: ", path)
  tab <- fread(path)
  missing <- setdiff(columns, names(tab))
  if (!nrow(tab) || length(missing)) {
    stop("Invalid saved results in ", path, "; missing columns: ", paste(missing, collapse = ", "))
  }
  tab
}

method_columns <- c("method_id", "method_group", "method_tex", "method_order",
                    "stan_key", "likelihood", "gamma", "nu")
REALDATA_SUMMARY <- read_saved_realdata(
  INPUT_RUN_DIR, "realdata_summary.csv",
  c(method_columns, "omega", "alpha", "beta", "rmse", "mae", "qlike",
    "violation_rate", "n_requested")
)
FORECAST_PATHS <- read_saved_realdata(
  INPUT_RUN_DIR, "forecast_paths.csv",
  c(method_columns, "step", "date", "n_obs", "realized_return", "sigma2_hat",
    "var_05", "ok")
)
FORECAST_PATHS[, date := as.Date(date)]

# Check that the saved forecast dates, realized returns and history lengths
# agree with the input data and sample split used for the figures.
if (anyNA(REALDATA_SUMMARY$method_id) || anyDuplicated(REALDATA_SUMMARY$method_id) ||
    anyNA(FORECAST_PATHS$method_id) || anyNA(FORECAST_PATHS$step) ||
    anyDuplicated(FORECAST_PATHS[, .(method_id, step)]) ||
    !setequal(REALDATA_SUMMARY$method_id, FORECAST_PATHS$method_id)) {
  stop("Saved summary and forecast methods do not match.")
}
for (id in REALDATA_SUMMARY$method_id) {
  paths <- FORECAST_PATHS[method_id == id][order(step)]
  if (!isTRUE(all.equal(paths$step, seq_len(nrow(TEST_DATA)))) ||
      !identical(as.character(paths$date), as.character(TEST_DATA$Date)) ||
      !isTRUE(all.equal(paths$n_obs, nrow(TRAIN_DATA) + paths$step - 1L)) ||
      !isTRUE(all.equal(paths$realized_return, TEST_DATA$Log_return, tolerance = 1e-10)) ||
      !isTRUE(REALDATA_SUMMARY[method_id == id, n_requested] == nrow(TEST_DATA))) {
    stop("Saved forecast sample differs for ", id, ". Check the input and sample settings.")
  }
  # Verify that the saved forecasts use the configured VaR probability.
  use <- which(paths$ok & is.finite(paths$sigma2_hat) & paths$sigma2_hat > 0 &
                 is.finite(paths$var_05))
  if (length(use)) {
    method <- REALDATA_SUMMARY[method_id == id]
    quantile <- if (isTRUE(method$likelihood == 3L)) {
      stats::qt(VAR_PROB, df = method$nu) * sqrt((method$nu - 2) / method$nu)
    } else stats::qnorm(VAR_PROB)
    if (!isTRUE(all.equal(paths$var_05[use],
                         sqrt(paths$sigma2_hat[use]) * quantile, tolerance = 1e-10))) {
      stop("Saved VaR differs for ", id, ". Check var_prob.")
    }
  }
}

METHODS <- REALDATA_SUMMARY[, ..method_columns]
write_realdata_inputs()
fwrite(REALDATA_SUMMARY, file.path(CSV_DIR, "realdata_summary.csv"))
fwrite(FORECAST_PATHS, file.path(CSV_DIR, "forecast_paths.csv"))
message("Loaded saved real-data summaries and forecasts: ", INPUT_RUN_DIR)
