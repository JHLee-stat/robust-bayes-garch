# ------------------------------- RUN OPTIONS ---------------------------------
# Set these options in R before sourcing run_simulation.R.
# FAST_TEST defaults to a small fit run under the test tag.
FAST_TEST <- isTRUE(getOption("FAST_TEST", default = FALSE))
SIMULATION_MODE <- getOption("simulation_mode", default = if (FAST_TEST) "fit" else "all")
modes <- c("all", "fit", "postprocess", "estimation", "coverage", "forecast", "population")
if (length(SIMULATION_MODE) != 1L || !SIMULATION_MODE %in% modes) {
  stop("simulation_mode must be one of ", paste(modes, collapse = ", "), ".", call. = FALSE)
}
RUN_FIT <- SIMULATION_MODE %in% c("all", "fit")
RUN_ESTIMATION <- SIMULATION_MODE %in% c("all", "postprocess", "estimation")
RUN_COVERAGE <- SIMULATION_MODE %in% c("all", "postprocess", "coverage")
RUN_FORECAST <- SIMULATION_MODE %in% c("all", "postprocess", "forecast")
RUN_POPULATION <- RUN_COVERAGE || identical(SIMULATION_MODE, "population")

# Post-processing can read a completed run and write to a separate directory.
OUTPUT_ROOT_OPTION <- getOption("OUT_DIR", default = file.path(SIMULATION_DIR, "Output"))
INPUT_DIR_OPTION <- getOption("simulation_input_dir", default = NULL)
RUN_TAG_OPTION <- getOption("RUN_TAG", default = if (FAST_TEST) "test" else "main")
REGENERATE_POPULATION <- isTRUE(getOption("regenerate_population", default = FALSE))
if (RUN_FIT && !is.null(INPUT_DIR_OPTION)) {
  stop("Set simulation_input_dir to NULL for fit or all mode, or select a reporting mode.",
       call. = FALSE)
}

# ------------------------------- PACKAGE CHECK -------------------------------
# Check for dependencies required by the run mode and the selected methods.
# Reporting from saved results uses data.table.

# Resolve aliases for method groups. Pass explicit IDs to the method registry.
normalize_estimation_methods <- function(x) {
  x_raw <- unique(as.character(x))
  x_raw <- x_raw[nzchar(x_raw)]
  if (length(x_raw) == 0L) x_raw <- "all"
  x <- tolower(x_raw)
  x <- gsub("[^a-z0-9]+", "_", x)
  if (length(x) == 0L) x <- "all"

  aliases <- c(
    all = "all",
    stan = "stan_only",
    stan_only = "stan_only",
    bayes = "stan_only",
    bayesian = "stan_only",
    bayesian_only = "stan_only",
    no_yohai = "stan_only",
    without_yohai = "stan_only",
    exclude_yohai = "stan_only",
    yohai = "yohai_only",
    yohai_bm = "yohai_only",
    yohai_only = "yohai_only"
  )

  if (length(x) == 1L && x %in% names(aliases)) return(unname(aliases[[x]]))
  x_raw
}

# EOPE and EDPE use CmdStan. MY-BM uses robustGarch with Rsolnp.
ESTIMATION_METHODS <- normalize_estimation_methods(getOption("estimation_methods", default = "all"))
FIT_STAN <- RUN_FIT && !all(ESTIMATION_METHODS %in% c("yohai_only", "Yohai_BM"))
FIT_BM <- RUN_FIT && any(ESTIMATION_METHODS %in% c("all", "yohai_only", "Yohai_BM"))

required_pkgs <- "data.table"
if (RUN_FIT) required_pkgs <- c(required_pkgs, "future", "furrr", "callr")
if (FIT_STAN) required_pkgs <- c(required_pkgs, "cmdstanr", "posterior")
if (FIT_BM) required_pkgs <- c(required_pkgs, "robustGarch", "xts", "Rsolnp")

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install the required R packages: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages(library(data.table))

if (FIT_STAN && is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  stop("Set the CmdStan path with cmdstanr::set_cmdstan_path() or install CmdStan.", call. = FALSE)
}
