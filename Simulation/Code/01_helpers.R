# ------------------------------- HELPERS -------------------------------------
# Build names for run directories, dataset files and fit caches.
safe_id <- function(...) {
  x <- paste(..., sep = "_")
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

make_seed_from_id <- function(id, base_seed) {
  # Deterministic base-R rolling hash. This keeps seeds stable even when only
  # a subset of scenarios, methods, or theta values is run.
  modulus <- .Machine$integer.max - 1L
  h <- as.numeric(base_seed %% modulus)
  z <- utf8ToInt(as.character(id))
  if (length(z) > 0L) {
    for (v in z) h <- (h * 131 + v) %% modulus
  }
  as.integer(h + 1L)
}

# Use the RNG settings of the original simulation for generation and replay.
# Restore the calling session's RNG kind and .Random.seed on exit.
with_simulation_rng <- function(code) {
  kind <- RNGkind()
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  force(code)
}

# Validate the run settings before creating or reusing training paths and fits.
check_simulation_cache <- function(modules) {
  settings <- c(
    "FAST_TEST", "ESTIMATION_METHODS", "BASE_SEED", "BURN_IN_DGP",
    "N_REP", "N_GRID", "THETAS", "SCENARIOS", "GAMMA_GRID",
    "COMPACT", "PRIOR", "BOUNDARY_CUT",
    "MCMC_CHAINS", "MCMC_WARMUP", "MCMC_SAMPLING", "MCMC_THIN",
    "MCMC_ADAPT_DELTA", "MCMC_MAX_TREEDEPTH", "STAN_PARALLEL_CHAINS",
    "HMC_INIT_PROFILE", "RUN_HMC_DIAGNOSTIC_RERUN",
    "HMC_DIAG_RHAT_MAX", "HMC_DIAG_MIN_ESS", "HMC_DIAG_MAX_DIVERGENT",
    "HMC_RERUN_FIRST", "HMC_RERUN_SECOND", "USE_TOPUP", "MAX_EXTRA_PER_CELL",
    "YOHAI_ROB_TUNE_PARS", "YOHAI_OPT_CHOICE", "YOHAI_TIMEOUT_SEC",
    "YOHAI_GAMMA0_GRID", "YOHAI_START_ALPHA0", "YOHAI_START_BETA0",
    "SAVE_STAN_CSV"
  )
  signature <- mget(settings, envir = environment(check_simulation_cache))
  signature$SCENARIOS <- as.data.frame(signature$SCENARIOS)
  signature$code_md5 <- setNames(unname(tools::md5sum(
    file.path(SIMULATION_CODE_DIR, modules))), modules)
  if (anyNA(signature$code_md5)) {
    stop("Could not checksum the simulation fitting modules.", call. = FALSE)
  }
  signature$R_version <- R.version.string
  signature$platform <- R.version$platform
  pkgs <- sort(unique(required_pkgs))
  signature$package_versions <- setNames(vapply(pkgs, function(pkg) {
    as.character(utils::packageVersion(pkg))
  }, character(1)), pkgs)
  signature$cmdstan_version <- if (FIT_STAN) as.character(cmdstanr::cmdstan_version()) else NULL

  path <- file.path(RUN_DIR, "fit_signature.rds")
  fail <- function(reason) {
    stop("Cannot reuse simulation run ", RUN_TAG, ": ", reason,
         ". Use a new RUN_TAG.", call. = FALSE)
  }
  if (file.exists(path)) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!identical(old, signature)) fail("fitting signature differs or cannot be read")
    message("Fit signature verified; existing simulation caches can be reused.")
  } else {
    cache_dirs <- c(DATA_DIR, CACHE_DIR, YOHAI_CACHE_DIR,
                    file.path(RUN_DIR, c("hmc_rerun", "hmc_rerun_second_pass"), "cache"))
    if (length(list.files(cache_dirs, pattern = "\\.rds$", recursive = TRUE))) {
      fail("existing datasets or fit caches have no signature")
    }
    # Save before fitting so an interrupted run can resume with the same settings.
    tmp <- tempfile("fit_signature_", tmpdir = RUN_DIR)
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(signature, tmp)
    if (!file.rename(tmp, path)) stop("Could not save the simulation fit signature.", call. = FALSE)
    message("Simulation fit signature saved.")
  }
  invisible(TRUE)
}

# Monte Carlo standard error for a mean across replications.
mcse_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  stats::sd(x) / sqrt(length(x))
}

# Monte Carlo standard error for a coverage proportion.
mcse_binom <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  p <- mean(x)
  sqrt(p * (1 - p) / length(x))
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  stats::sd(x)
}

# Sum the RMSEs after scaling each parameter's errors by its true value.
calc_total_srmse <- function(est_mat, true_vec) {
  complete <- stats::complete.cases(est_mat)
  est_mat <- est_mat[complete, , drop = FALSE]
  if (nrow(est_mat) == 0L) return(NA_real_)
  E <- sweep(est_mat, 2L, true_vec, "-")
  E <- sweep(E, 2L, true_vec, "/")
  sum(sqrt(colMeans(E^2, na.rm = TRUE)))
}

# Apply the delta method to the mean squared relative errors. Use their
# covariance across parameters because each replication supplies all estimates.
calc_mcse_total_srmse <- function(est_mat, true_vec) {
  complete <- stats::complete.cases(est_mat)
  est_mat <- est_mat[complete, , drop = FALSE]
  if (nrow(est_mat) <= 1L) return(NA_real_)
  E <- sweep(est_mat, 2L, true_vec, "-")
  E <- sweep(E, 2L, true_vec, "/")
  E2 <- E^2
  m <- colMeans(E2)
  rmse <- sqrt(pmax(m, 0))
  grad <- ifelse(rmse > 0, 1 / (2 * rmse), 0)
  S <- stats::cov(E2) / nrow(E2)
  as.numeric(sqrt(t(grad) %*% S %*% grad))
}

