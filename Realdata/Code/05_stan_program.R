# ------------------------------- STAN PROGRAM --------------------------------
# Write the GARCH(1,1) model in Eq. (16) to garch11_dpd_t.stan. In Stan,
# T counts the observed returns in y. h[t] is the filtered variance from
# Eq. (12), in squared percentage points. omega is the variance intercept,
# alpha weights the lagged squared return and beta weights the lagged
# filtered variance.
# The target adds the log prior to the ordinary log likelihood for EOPE
# or the sum of normal_dpd_lpdf() contributions for EDPE. Stan also reports
# persistence (alpha + beta) and the ARCH share (alpha / persistence)
# when persistence is positive.

# gamma controls the density power in the DPD branch. In the Student-t
# branch, nu gives the degrees of freedom, with the scale adjusted so
# the innovation variance is one.

STAN_DPD_T_CODE <- r"(
functions {
  real normal_dpd_lpdf(real y, real h, real gamma) {
    real logf;
    real integral_f_1pg;
    logf = normal_lpdf(y | 0, sqrt(h));
    // Integral of N(0,h)^(1+gamma) over y:
    // (2*pi*h)^(-gamma/2) / sqrt(1+gamma).
    integral_f_1pg = exp(-0.5 * gamma * log(2 * pi()) - 0.5 * gamma * log(h)) / sqrt(1 + gamma);
    // DPD pseudo-log-likelihood contribution. The omitted constant is theta-free.
    return exp(gamma * logf) / gamma - integral_f_1pg / (1 + gamma);
  }
}

data {
  int<lower=1> T;
  vector[T] y;

  // 1 = ordinary Gaussian likelihood; 2 = DPD pseudo likelihood; 3 = standardized Student-t likelihood.
  int<lower=1, upper=3> likelihood;
  real<lower=0, upper=1> gamma;
  real<lower=2.0001> nu;

  real<lower=0> omega_lb;
  real<lower=omega_lb> omega_ub;
  real<lower=0, upper=0.2> stat_eps;

  real<lower=0> omega_prior_mean;
  real<lower=0> omega_prior_sd;
}

parameters {
  real<lower=omega_lb, upper=omega_ub> omega;

  // Direct alpha-beta parameterization.
  // The dependent upper bound on beta enforces alpha >= 0, beta >= 0,
  // and alpha + beta <= 1 - stat_eps. With no prior statements on alpha
  // and beta, the prior is uniform on this compact triangle.
  real<lower=0, upper=1 - stat_eps> alpha;
  real<lower=0, upper=1 - stat_eps - alpha> beta;
}

transformed parameters {
  real<lower=0, upper=1 - stat_eps> persist;
  real<lower=0, upper=1> arch_share;

  persist = alpha + beta;
  if (persist > 0) {
    arch_share = alpha / persist;
  } else {
    arch_share = 0.5;
  }
}

model {
  vector[T] h;

  // Initialization: X_0^2 = h_0 = X_1^2.
  h[1] = omega + persist * square(y[1]);
  if (T > 1) {
    for (t in 2:T) {
      h[t] = omega + alpha * square(y[t - 1]) + beta * h[t - 1];
    }
  }

  // Truncated normal prior for omega on [omega_lb, omega_ub]. Alpha and beta
  // have the uniform compact-triangle prior through their parameter constraints.
  omega ~ normal(omega_prior_mean, omega_prior_sd);

  if (likelihood == 1) {
    for (t in 1:T) {
      target += normal_lpdf(y[t] | 0, sqrt(h[t]));
    }
  } else if (likelihood == 2) {
    for (t in 1:T) {
      target += normal_dpd_lpdf(y[t] | h[t], gamma);
    }
  } else {
    real t_scale;
    t_scale = sqrt((nu - 2) / nu);  // makes Student-t innovation variance equal to 1
    for (t in 1:T) {
      target += student_t_lpdf(y[t] | nu, 0, sqrt(h[t]) * t_scale);
    }
  }
}
)"

write_stan_files <- function() {
  dpd_t_file <- file.path(STAN_DIR, "garch11_dpd_t.stan")
  writeLines(STAN_DPD_T_CODE, dpd_t_file, useBytes = TRUE)
  list(dpd_t = dpd_t_file)
}

# Compile only after existing caches have passed the compatibility check.
compile_stan_model <- function() {
  files <- write_stan_files()
  message("Compiling Stan model ...")
  compiled <- cmdstanr::cmdstan_model(files$dpd_t, quiet = TRUE)
  list(files = files, exe_files = list(dpd_t = compiled$exe_file()))
}

# Recover the compiled model from its paths in a fitting worker.
get_stan_model <- function(stan_key) {
  cmdstanr::cmdstan_model(
    stan_file = STAN_FILES[[stan_key]],
    exe_file = STAN_EXE_FILES[[stan_key]],
    compile = FALSE,
    quiet = TRUE
  )
}
