# ------------------------------- DGP -----------------------------------------
# Draw unit-variance innovations. Scale the usual t draw by sqrt((nu - 2) / nu).
std_innov <- function(n, innov = c("normal", "t5", "t7")) {
  innov <- match.arg(innov)
  if (innov == "normal") return(rnorm(n))
  nu <- if (innov == "t5") 5 else 7
  rt(n, df = nu) * sqrt((nu - 2) / nu)
}

# Simulate Eq. (16) at the true parameters and retain n observations after burn-in.
simulate_garch11 <- function(n, theta, burn = 1000L,
                             innov = c("normal", "t5", "t7"),
                             contam_prob = 0, contam_scale = 5) {
  innov <- match.arg(innov)
  omega <- unname(theta["omega"])
  alpha <- unname(theta["alpha"])
  beta  <- unname(theta["beta"])
  rho <- alpha + beta
  if (rho >= 1) stop("DGP requires alpha + beta < 1.")
  
  total_n <- as.integer(n + burn)
  eps <- std_innov(total_n, innov)
  
  # With probability contam_prob after burn-in, shift the innovation away
  # from zero by contam_scale.
  if (contam_prob > 0) {
    p <- c(rep(0L, burn), rbinom(n, size = 1L, prob = contam_prob))
    eps <- eps + contam_scale * p * ifelse(eps >= 0, 1, -1)
  }
  
  h <- numeric(total_n)
  x <- numeric(total_n)
  # Start at the unconditional variance of the uncontaminated model.
  h[1] <- omega / (1 - rho)
  x[1] <- sqrt(h[1]) * eps[1]
  if (total_n > 1L) {
    for (t in 2:total_n) {
      h[t] <- omega + alpha * x[t - 1L]^2 + beta * h[t - 1L]
      x[t] <- sqrt(h[t]) * eps[t]
    }
  }

  # Save the true terminal variance so Section 3.5 can continue this path.
  list(y = x[seq.int(burn + 1L, total_n)], sigma2_n = h[total_n])
}

# Save one path per data_id and reuse it for every method fitted to that path.
make_dataset_file <- function(row) {
  if (file.exists(row$data_file)) return(row$data_file)
  set.seed(row$data_seed)
  theta <- c(omega = row$omega_true, alpha = row$alpha_true, beta = row$beta_true)
  simulated <- simulate_garch11(
    n = row$n,
    theta = theta,
    burn = BURN_IN_DGP,
    innov = row$innov,
    contam_prob = row$contam_prob,
    contam_scale = row$contam_scale
  )
  obj <- as.list(row)
  obj$y <- simulated$y
  obj$sigma2_n <- simulated$sigma2_n
  obj$burn_in <- BURN_IN_DGP
  saveRDS(obj, row$data_file, compress = FALSE)
  row$data_file
}

generate_datasets <- function(design) {
  invisible(lapply(seq_len(nrow(design)), function(i) make_dataset_file(design[i])))
  missing_data <- design[!file.exists(data_file)]
  if (nrow(missing_data) > 0L) stop("Some dataset files were not created.")
  invisible(TRUE)
}
