# ------------------------------- HELPERS -------------------------------------
# Collapse a run label to a string suitable for an output-directory name.
safe_id <- function(...) {
  x <- paste(..., sep = "_")
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

make_seed_from_id <- function(id, base_seed) {
  # Derive a seed from the method ID and forecast step supplied by the caller.
  # The same fit request gets the same seed across task orders and subsets.
  # Keep the rolling hash in range for a positive R integer seed.
  modulus <- .Machine$integer.max - 1L
  h <- as.numeric(base_seed %% modulus)
  z <- utf8ToInt(as.character(id))
  if (length(z) > 0L) {
    for (v in z) h <- (h * 131 + v) %% modulus
  }
  as.integer(h + 1L)
}

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

# Match fitted and displayed gamma values at floating-point precision.
same_gamma <- function(x, y, tol = 1e-10) {
  abs(as.numeric(x) - as.numeric(y)) < tol
}

# Render numeric table cells to three decimals and missing cells as '--'.
fmt3 <- function(x) {
  ifelse(is.na(x), "--", sprintf("%.3f", as.numeric(x)))
}

# realized_variance is the squared return and forecast_variance is the
# one-step-ahead forecast, both in squared percentage points. QLIKE is
# ratio - log(ratio) - 1, where ratio = realized_variance / forecast_variance.
# A zero squared return gives infinite loss.
qlike_loss <- function(realized_variance, forecast_variance) {
  if (length(realized_variance) != length(forecast_variance)) stop("QLIKE lengths differ.")
  # Keep one loss per input pair, with NA for pairs outside the domain.
  loss <- rep(NA_real_, length(realized_variance))
  valid <- is.finite(realized_variance) & realized_variance >= 0 &
    is.finite(forecast_variance) & forecast_variance > 0
  y <- realized_variance[valid]; h <- forecast_variance[valid]
  # Separate logs avoid log(y / h) underflow for positive y and h.
  loss[valid] <- y / h - (log(y) - log(h)) - 1
  loss
}

mean_qlike <- function(realized_variance, forecast_variance) {
  loss <- qlike_loss(realized_variance, forecast_variance)
  if (all(is.na(loss))) NA_real_ else mean(loss, na.rm = TRUE)
}

# Fingerprint the MY-BM fit inputs for its seed and diagnostic record.
hash_object <- function(x) {
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(x, f, version = 2, compress = FALSE)
  unname(tools::md5sum(f))
}


# Hash the actual return histories rather than the input file format.
realdata_input_hash <- function(train, test) {
  hash_object(list(
    train_date = as.character(train$Date), train_return = as.numeric(train$Log_return),
    test_date = as.character(test$Date), test_return = as.numeric(test$Log_return)
  ))
}

# Only method fields that affect the fit, not display labels and ordering.
fit_method_settings <- function(methods) {
  tab <- as.data.table(copy(methods))
  keys <- c("method_id", "stan_key", "likelihood", "gamma", "nu")
  if (!all(keys %in% names(tab))) stop("Invalid saved method settings.")
  as.list(tab[order(method_id), ..keys])
}

# One signature per run tag. It is saved before the first fit, so interrupted
# runs can resume even when the final manifest has not yet been written.
check_realdata_cache <- function(signature) {
  path <- file.path(RUN_DIR, "fit_signature.rds")
  cache_files <- list.files(CACHE_DIR, pattern = "[.]rds$", full.names = TRUE)
  fail <- function(reason) {
    stop("Cannot reuse fit cache for RUN_TAG '", RUN_TAG, "': ", reason,
         ". Use a new RUN_TAG.", call. = FALSE)
  }

  if (length(cache_files)) {
    if (!file.exists(path)) fail("missing fit signature")
    old <- readRDS(path)
    if (!identical(old, signature)) fail("input data or fitting settings have changed")
    message("Fit signature verified; existing caches can be reused.")
    return(invisible(signature))
  }

  saveRDS(signature, path)
  invisible(signature)
}
