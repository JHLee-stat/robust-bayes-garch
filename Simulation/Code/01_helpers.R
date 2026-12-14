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

