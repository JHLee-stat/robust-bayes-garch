# ------------------------------- DATA ----------------------------------------
# Download BTC-USD from Yahoo Finance and use the daily Close series X_t.
# Log_return is r_t = 100 * log(X_t / X_{t-1}) from Section 4, expressed in
# percentage points.
message("Downloading ", YAHOO_SYMBOL, " closing prices from Yahoo ...")
BTC <- quantmod::getSymbols(
  YAHOO_SYMBOL, src = "yahoo", from = as.character(YAHOO_FROM),
  to = as.character(YAHOO_TO), auto.assign = FALSE
)[, "BTC-USD.Close"]

BTC_DATA <- data.table(
  Date = as.Date(zoo::index(BTC)),
  Price = as.numeric(BTC)
)
BTC_DATA <- BTC_DATA[Date >= YAHOO_FROM & Date <= TEST_END]
setorder(BTC_DATA, Date)
if (nrow(BTC_DATA) < 2L || anyNA(BTC_DATA$Date) || anyDuplicated(BTC_DATA$Date)) {
  stop("Yahoo returned insufficient or invalid observation dates.")
}
if (any(!is.finite(BTC_DATA$Price)) || any(BTC_DATA$Price <= 0)) {
  stop("Yahoo closing prices contain missing, non-finite or non-positive values.")
}
# Require consecutive daily closes, including the price before TRAIN_START.
required_dates <- seq(TRAIN_START - 1L, TEST_END, by = "day")
if (!all(required_dates %in% BTC_DATA$Date)) {
  stop("Yahoo data do not cover every analysis day and the preceding closing price.")
}

# Compute percentage log returns before splitting by date so that the first
# return in each period uses its preceding closing price.
# Date indexes returns by their closing day. Day is its UTC timestamp.
BTC_DATA[, Day := as.POSIXct(Date, tz = "UTC")]
BTC_DATA[, Log_return := c(NA_real_, 100 * diff(log(Price)))]
setcolorder(BTC_DATA, c("Day", "Date", "Price", "Log_return"))
# Fit to the values stored in the CSV, as in the manuscript's data workflow.
snapshot_file <- file.path(CSV_DIR, "downloaded_btc_usd.csv")
fwrite(BTC_DATA, snapshot_file)

BTC_DATA <- fread(snapshot_file)
BTC_DATA[, Date := as.Date(Date)]
BTC_DATA[, Day := as.POSIXct(Date, tz = "UTC")]

RUN_MANIFEST$DATA_SOURCE$downloaded_at <- as.character(Sys.time())
RUN_MANIFEST$DATA_SOURCE$quantmod_version <- as.character(utils::packageVersion("quantmod"))
RUN_MANIFEST$DATA_SOURCE$snapshot_file <- snapshot_file
RUN_MANIFEST$DATA_SOURCE$snapshot_md5 <- unname(tools::md5sum(snapshot_file))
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

fwrite(
  REALDATA_ALL[
    return_outlier == TRUE,
    .(Date, Day, Price, Log_return, robust_return_z)
  ],
  file.path(CSV_DIR, "highlighted_return_outliers.csv")
)

RUN_MANIFEST$outlier_robust_normalization <- list(
  center = return_center,
  scale = return_scale,
  cutoff = OUTLIER_MAD_CUTOFF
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

message("Training observations: ", nrow(TRAIN_DATA), " (", min(TRAIN_DATA$Date), " to ", max(TRAIN_DATA$Date), ")")
message("Test observations: ", nrow(TEST_DATA), " (", min(TEST_DATA$Date), " to ", max(TEST_DATA$Date), ")")
