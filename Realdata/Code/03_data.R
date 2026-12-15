# ------------------------------- DATA ----------------------------------------
# Read the manuscript CSV by default, or download fresh Yahoo closing prices.
# Log_return = 100 * diff(log(Price)), expressed in percentage points.
if (DATA_SOURCE == "csv") {
  if (!file.exists(BTC_CSV_FILE)) stop("Missing manuscript CSV: ", BTC_CSV_FILE)
  message("Reading BTC-USD prices and returns from ", BTC_CSV_FILE, " ...")
  BTC_DATA <- fread(BTC_CSV_FILE, colClasses = c(Day = "character"))
  if (!all(c("Day", "Price", "Log_return") %in% names(BTC_DATA))) {
    stop("BTC CSV must contain Day, Price and Log_return.")
  }
  BTC_DATA <- BTC_DATA[, .(Date = as.Date(substr(Day, 1L, 10L)), Price, Log_return)]
  RUN_MANIFEST$DATA_SOURCE$input_file <- BTC_CSV_FILE
  RUN_MANIFEST$DATA_SOURCE$input_md5 <- unname(tools::md5sum(BTC_CSV_FILE))
} else {
  message("Downloading ", YAHOO_SYMBOL, " closing prices from Yahoo ...")
  BTC <- quantmod::getSymbols(
    YAHOO_SYMBOL, src = "yahoo", from = as.character(YAHOO_FROM),
    to = as.character(YAHOO_TO), auto.assign = FALSE
  )[, "BTC-USD.Close"]
  BTC_DATA <- data.table(Date = as.Date(zoo::index(BTC)), Price = as.numeric(BTC))
  RUN_MANIFEST$DATA_SOURCE$downloaded_at <- as.character(Sys.time())
  RUN_MANIFEST$DATA_SOURCE$quantmod_version <- as.character(utils::packageVersion("quantmod"))
}
BTC_DATA <- BTC_DATA[Date >= YAHOO_FROM & Date <= TEST_END]
setorder(BTC_DATA, Date)
if (nrow(BTC_DATA) < 2L || anyNA(BTC_DATA$Date) || anyDuplicated(BTC_DATA$Date)) {
  stop("BTC input contains insufficient or invalid observation dates.")
}
if (any(!is.finite(BTC_DATA$Price)) || any(BTC_DATA$Price <= 0)) {
  stop("BTC closing prices contain missing, non-finite or non-positive values.")
}
# Require consecutive daily closes, including the price before TRAIN_START.
required_dates <- seq(TRAIN_START - 1L, TEST_END, by = "day")
if (!all(required_dates %in% BTC_DATA$Date)) {
  stop("BTC input does not cover every analysis day and the preceding closing price.")
}

# Compute percentage log returns before splitting by date so that the first
# return in each period uses its preceding closing price.
# Date indexes returns by their closing day. Day is its UTC timestamp.
BTC_DATA[, Day := as.POSIXct(Date, tz = "UTC")]
if (DATA_SOURCE == "yahoo") {
  BTC_DATA[, Log_return := c(NA_real_, 100 * diff(log(Price)))]
} else {
  # Preserve the stored return precision used for the manuscript fits.
  expected_returns <- c(NA_real_, 100 * diff(log(BTC_DATA$Price)))
  in_analysis <- BTC_DATA$Date >= TRAIN_START & BTC_DATA$Date <= TEST_END
  if (any(!is.finite(BTC_DATA$Log_return[in_analysis])) ||
      any(abs(BTC_DATA$Log_return[in_analysis] - expected_returns[in_analysis]) > 1e-8)) {
    stop("Stored BTC returns are missing or inconsistent with closing prices.")
  }
}
setcolorder(BTC_DATA, c("Day", "Date", "Price", "Log_return"))
# Use the stored CSV values consistently for fitting and reporting.
snapshot_file <- file.path(CSV_DIR, "downloaded_btc_usd.csv")
pending_snapshot <- tempfile("btc_input_", fileext = ".csv")
fwrite(BTC_DATA, pending_snapshot)

BTC_DATA <- fread(pending_snapshot)
BTC_DATA[, Date := as.Date(Date)]
BTC_DATA[, Day := as.POSIXct(Date, tz = "UTC")]

RUN_MANIFEST$DATA_SOURCE$snapshot_file <- snapshot_file
RUN_MANIFEST$DATA_SOURCE$snapshot_md5 <- unname(tools::md5sum(pending_snapshot))
RUN_MANIFEST$DATA_SOURCE$n_prices <- nrow(BTC_DATA)
BTC_DATA <- BTC_DATA[!is.na(Log_return)]
if (any(BTC_DATA$Date > TRAIN_END & BTC_DATA$Date < TEST_START)) {
  stop("Observed returns lie between train_end and test_start. Use adjacent sample splits.")
}

# The full analysis range is used in Figure 3. The training sample is
# the initial fitting history, and the test dates are forecast targets.
REALDATA_ALL <- BTC_DATA[Date >= TRAIN_START & Date <= TEST_END]
TRAIN_DATA <- BTC_DATA[Date >= TRAIN_START & Date <= TRAIN_END]
TEST_DATA <- BTC_DATA[Date >= TEST_START & Date <= TEST_END]

if (nrow(TRAIN_DATA) == 0L) stop("No training observations after date filtering.")
if (nrow(TEST_DATA) == 0L) stop("No test observations after date filtering.")
if (max(TRAIN_DATA$Date) >= min(TEST_DATA$Date)) {
  stop("Training and test periods overlap or are not ordered.")
}

# Preliminary diagnostics in Section 4, based on the training returns.
ljung_box_results <- data.table(
  lag = seq_len(30L),
  return_p = vapply(seq_len(30L), function(k) {
    if (k >= nrow(TRAIN_DATA)) return(NA_real_)
    stats::Box.test(TRAIN_DATA$Log_return, lag = k, type = "Ljung-Box")$p.value
  }, numeric(1L)),
  squared_return_p = vapply(seq_len(30L), function(k) {
    if (k >= nrow(TRAIN_DATA)) return(NA_real_)
    stats::Box.test(TRAIN_DATA$Log_return^2, lag = k, type = "Ljung-Box")$p.value
  }, numeric(1L))
)

# Keep the first few forecast dates for a short run.
if (FAST_TEST) {
  n_fast <- as.integer(getOption("fast_test_days", default = 2L))
  TEST_DATA <- TEST_DATA[seq_len(min(n_fast, .N))]
}

# Flag the potential outliers in Figure 3 using the training-sample median
# and MAD. The factor 1.4826 scales the MAD to estimate a standard deviation
# under a normal distribution. The default threshold is |z| > 5, and the
# flagged returns remain in their fitting windows.
return_center <- stats::median(TRAIN_DATA$Log_return, na.rm = TRUE)
return_scale <- stats::mad(TRAIN_DATA$Log_return, center = return_center, constant = 1.4826, na.rm = TRUE)
# If the scaled MAD is unusable, try the training standard deviation
# and then a scale of one percentage point.
if (!is.finite(return_scale) || return_scale <= 0) {
  return_scale <- stats::sd(TRAIN_DATA$Log_return, na.rm = TRUE)
}
if (!is.finite(return_scale) || return_scale <= 0) return_scale <- 1

# robust_return_z is the absolute deviation in units of return_scale.
REALDATA_ALL[, robust_return_z := abs(Log_return - return_center) / return_scale]
REALDATA_ALL[, return_outlier := robust_return_z > OUTLIER_MAD_CUTOFF]


RUN_MANIFEST$outlier_robust_normalization <- list(
  center = return_center,
  scale = return_scale,
  cutoff = OUTLIER_MAD_CUTOFF
)


message("Training observations: ", nrow(TRAIN_DATA), " (", min(TRAIN_DATA$Date), " to ", max(TRAIN_DATA$Date), ")")
message("Test observations: ", nrow(TEST_DATA), " (", min(TEST_DATA$Date), " to ", max(TEST_DATA$Date), ")")


# Write the validated input data and diagnostic results.
write_realdata_inputs <- function() {
  if (!file.copy(pending_snapshot, snapshot_file, overwrite = TRUE)) {
    stop("Cannot write input snapshot: ", snapshot_file)
  }
  unlink(pending_snapshot)
  fwrite(ljung_box_results, file.path(CSV_DIR, "ljung_box_results.csv"))
  fwrite(
    REALDATA_ALL[
      return_outlier == TRUE,
      .(Date, Day, Price, Log_return, robust_return_z)
    ],
    file.path(CSV_DIR, "highlighted_return_outliers.csv")
  )

  fwrite(
    data.table(
      split = c("train", "test"),
      start = c(min(TRAIN_DATA$Date), min(TEST_DATA$Date)),
      end = c(max(TRAIN_DATA$Date), max(TEST_DATA$Date)),
      n = c(nrow(TRAIN_DATA), nrow(TEST_DATA))
    ),
    file.path(CSV_DIR, "data_split.csv")
  )
  fwrite(METHODS, file.path(CSV_DIR, "method_grid.csv"))
}
