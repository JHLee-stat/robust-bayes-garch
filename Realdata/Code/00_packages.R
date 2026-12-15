# ------------------------------- PACKAGE CHECK -------------------------------
# Check dependencies before loading data. EOPE and EDPE require
# CmdStan, and the MY-BM benchmark uses robustGarch with Rsolnp.

normalize_realdata_mode <- function(x) {
  x <- tolower(as.character(x)[1])
  x <- gsub("[^a-z0-9]+", "_", x)
  aliases <- c(
    all = "all",
    postprocess = "postprocess",
    full = "all",
    both = "all",
    fit = "fit",
    train = "fit",
    training = "fit",
    training_only = "fit",
    estimate = "fit",
    estimates = "fit",
    estimation = "fit",
    forecast = "forecast",
    forecasts = "forecast",
    forecast_only = "forecast",
    one_step = "forecast",
    one_step_ahead = "forecast"
  )
  if (!x %in% names(aliases)) {
    stop("Unknown realdata_mode: ", x, ". Use 'fit', 'forecast', 'all', or 'postprocess'.")
  }
  unname(aliases[[x]])
}

# Normalize the run mode before checking package dependencies.
REALDATA_MODE <- normalize_realdata_mode(getOption("realdata_mode", default = "all"))
RUN_REALDATA_FORECASTS <- REALDATA_MODE %in% c("forecast", "all")
RUN_REALDATA_POSTPROCESS <- identical(REALDATA_MODE, "postprocess")
RUN_REALDATA_TABLES <- REALDATA_MODE %in% c("all", "postprocess")

# Convert a family alias to one of all, stan_only or yohai_only.
# A selection by method_id is passed on to the method registry.
normalize_estimation_methods <- function(x) {
  raw <- unique(as.character(x))
  raw <- raw[!is.na(raw) & nzchar(raw)]
  if (!length(raw)) raw <- "all"
  key <- gsub("[^a-z0-9]+", "_", tolower(raw))
  aliases <- c(all = "all", stan = "stan_only", stan_only = "stan_only",
    bayes = "stan_only", bayesian = "stan_only", bayesian_only = "stan_only",
    bm = "yohai_only", mybm = "yohai_only", yohai = "yohai_only",
    bm_only = "yohai_only", mybm_only = "yohai_only", yohai_only = "yohai_only")
  if (length(key) == 1L && key %in% names(aliases)) return(unname(aliases[[key]]))
  raw
}

# ESTIMATION_METHODS holds the normalized group or the requested method IDs.
# NEED_BM and NEED_STAN determine which dependencies to check.
ESTIMATION_METHODS <- normalize_estimation_methods(getOption("estimation_methods", "all"))
NEED_BM <- !RUN_REALDATA_POSTPROCESS && (identical(ESTIMATION_METHODS, "all") ||
  identical(ESTIMATION_METHODS, "yohai_only") || "Yohai_BM" %in% ESTIMATION_METHODS)
NEED_STAN <- !RUN_REALDATA_POSTPROCESS && (identical(ESTIMATION_METHODS, "all") ||
  identical(ESTIMATION_METHODS, "stan_only") ||
  any(grepl("^(EOPE_|EDPE_)", ESTIMATION_METHODS)))

DATA_SOURCE <- if (RUN_REALDATA_POSTPROCESS) "csv" else
  match.arg(getOption("data_source", "csv"), c("csv", "yahoo"))
required_pkgs <- c("data.table", "ggplot2")
if (!RUN_REALDATA_POSTPROCESS) {
  required_pkgs <- c(required_pkgs, "future", "furrr", "parallelly", "callr", "xts", "zoo")
}
if (DATA_SOURCE == "yahoo") required_pkgs <- c(required_pkgs, "quantmod")
if (NEED_STAN) required_pkgs <- c(required_pkgs, "cmdstanr", "posterior")
if (NEED_BM) required_pkgs <- c(required_pkgs, "robustGarch", "Rsolnp", "xts")
required_pkgs <- unique(required_pkgs)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))
suppressPackageStartupMessages(library(data.table))
if (NEED_STAN && is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  stop("CmdStan is not installed or cannot be found by cmdstanr.")
}
if (NEED_BM) {
  # The bounded-M fit calls this package routine with explicit optimizer
  # starts. Check the arguments the wrapper expects.
  bm_api <- getFromNamespace("rgFit_local", "robustGarch")
  if (!all(c("data", "optChoice", "initialPars", "optControl", "shared_vars") %in%
           names(formals(bm_api)))) stop("robustGarch::rgFit_local API has changed.")
}
