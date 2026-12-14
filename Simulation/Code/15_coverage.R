# ------------------------------- SECTION 3.4 ---------------------------------
# Filter the sample and differentiate the conditional variance in Eq. (12).
# The presample variance and squared observation are initialized at y[1]^2.
garch_filter_gradient <- function(y, theta) {
  theta <- setNames(as.numeric(theta), PARAMETERS)
  if (length(theta) != 3L || any(!is.finite(theta)) || theta[1L] <= 0 ||
      any(theta[2:3] < 0) || sum(theta[2:3]) >= 1) {
    stop("Invalid EDPE for the covariance plug-in.", call. = FALSE)
  }
  n <- length(y)
  h <- numeric(n)
  d <- matrix(0, n, 3L, dimnames = list(NULL, PARAMETERS))
  previous_h <- previous_x_sq <- y[1L]^2
  previous_d <- numeric(3L)
  for (t in seq_len(n)) {
    h[t] <- theta[1L] + theta[2L] * previous_x_sq + theta[3L] * previous_h
    # The observations and initialization are fixed in the derivative.
    d[t, ] <- c(1, previous_x_sq, previous_h) + theta[3L] * previous_d
    previous_h <- h[t]
    previous_x_sq <- y[t]^2
    previous_d <- d[t, ]
  }
  if (any(!is.finite(h) | h <= 0) || any(!is.finite(d))) {
    stop("Invalid filtered variance or gradient.", call. = FALSE)
  }
  list(h = h, d = d)
}
garch_filter_gradient <- compiler::cmpfun(garch_filter_gradient)

# Use the Gaussian J and I coefficients in Eq. (18) to obtain V_P and V_F.
# Both matrices describe the asymptotic covariance on the sqrt(n) scale.
gaussian_dpd_covariances <- function(M_half, M_full, gamma) {
  A <- (2 * pi)^(-gamma / 2) * (gamma^2 + 2) / (4 * (1 + gamma)^(5 / 2))
  B <- (2 * pi)^(-gamma) / 4 *
    ((4 * gamma^2 + 2) / (1 + 2 * gamma)^(5 / 2) - gamma^2 / (1 + gamma)^3)
  J <- A * M_half
  I <- B * M_full
  # Check positive definiteness before computing the covariance matrices.
  chol(J)
  chol(I)
  V_P <- solve(J)
  V_F <- V_P %*% I %*% V_P
  list(J = J, I = I, V_P = (V_P + t(V_P)) / 2, V_F = (V_F + t(V_F)) / 2)
}

# Compute the moment matrices along the saved path at the EDPE. Rescale
# each endpoint's distance from the EDPE as in Eq. (10).
adjusted_interval <- function(y, center, lower, upper, gamma) {
  filtered <- garch_filter_gradient(y, center)
  D <- filtered$d / filtered$h  # Derivative of log h_t.
  weighted_moment <- function(a) crossprod(D * filtered$h^(-a / 2)) / length(y)
  covariance <- gaussian_dpd_covariances(weighted_moment(gamma / 2), weighted_moment(gamma), gamma)
  # Both asymptotic covariance approximations carry the same 1/n in the ratio.
  scale <- sqrt(diag(covariance$V_F) / diag(covariance$V_P))
  list(lower = center + scale * (lower - center),
       upper = center + scale * (upper - center), scale = scale)
}

# Compute empirical coverage and mean length for Table 7.
run_coverage <- function(saved) {
  cells <- PAPER_CELLS[scenario_id %in% c("normal_clean", "normal_contam01", "normal_contam05")]
  fits <- select_saved_fits(saved, cells, COVERAGE_N, COVERAGE_METHODS, "Table 7")
  columns <- c(paste0("est_", PARAMETERS), paste0("lo_", PARAMETERS), paste0("hi_", PARAMETERS), "gamma")
  require_result_columns(fits, columns, "Posterior interval summaries")
  if (!all(fits$ok)) stop("Table 7 requires successful fits for all selected intervals.", call. = FALSE)

  record_interval <- function(row, method, lower, upper, scale = rep(1, 3L)) {
    truth <- unlist(row[, paste0(PARAMETERS, "_true"), with = FALSE], use.names = FALSE)
    center <- unlist(row[, paste0("est_", PARAMETERS), with = FALSE], use.names = FALSE)
    if (any(!is.finite(c(center, lower, upper, scale))) || any(lower > upper) || any(scale <= 0)) {
      stop("Invalid interval for ", row$task_id, ".", call. = FALSE)
    }
    data.table(task_id = row$task_id, data_id = row$data_id, theta_id = row$theta_id,
               scenario_id = row$scenario_id, n = row$n, rep = row$rep, rep_orig = row$rep_orig,
               method_id = method, parameter = PARAMETERS, truth = truth, center = center,
               lower = lower, upper = upper, scale = scale,
               covered = as.integer(lower <= truth & truth <= upper), length = upper - lower)
  }

  # Use the original equal-tailed endpoints from the posterior summary. The
  # adjustment uses those same endpoints, the EDPE and the original path.
  dpd_method <- sprintf("EDPE_g%.2f", COVERAGE_GAMMA)
  rows <- lapply(seq_len(nrow(fits)), function(i) {
    row <- fits[i]
    lower <- unlist(row[, paste0("lo_", PARAMETERS), with = FALSE], use.names = FALSE)
    upper <- unlist(row[, paste0("hi_", PARAMETERS), with = FALSE], use.names = FALSE)
    raw <- record_interval(row, row$method_id, lower, upper)
    if (row$method_id != dpd_method) return(raw)

    if (!isTRUE(all.equal(row$gamma, COVERAGE_GAMMA))) stop("Unexpected gamma for ", row$task_id)
    dat <- read_saved_dataset(saved, row)
    adj <- adjusted_interval(dat$y, raw$center, lower, upper, row$gamma)
    rbind(raw, record_interval(row, "Adjusted_DPD", adj$lower, adj$upper, adj$scale))
  })
  per_rep <- rbindlist(rows)
  # Aggregate the coverage indicators and lengths across replications.
  summary <- per_rep[, .(R = .N, coverage = mean(covered), coverage_MCSE = mcse_binom(covered),
                        mean_length = mean(length), length_MCSE = mcse_mean(length)),
                     by = .(theta_id, scenario_id, n, parameter, method_id)]
  fwrite(per_rep, file.path(CSV_DIR, "coverage_per_replication.csv"))
  fwrite(summary, file.path(CSV_DIR, "coverage_summary.csv"))
  write_coverage_table(summary)
  message("Section 3.4: ", nrow(summary), " coverage summaries from ", nrow(per_rep), " intervals.")
  invisible(summary)
}
