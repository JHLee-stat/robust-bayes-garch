# ------------------------------- DESIGN --------------------------------------
# Use one design row per training path. A data_id identifies its parameter
# setting, innovation scenario, sample size and original replicate index.

# Record the true persistence and ARCH share alongside the GARCH parameters.
make_theta_dt <- function(theta_list) {
  if (!is.list(theta_list) || length(theta_list) == 0L) stop("THETAS must be a non-empty named list.")
  rbindlist(lapply(names(theta_list), function(id) {
    th <- theta_list[[id]]
    if (!all(c("omega", "alpha", "beta") %in% names(th))) {
      stop("Each THETAS element must contain named entries omega, alpha, and beta. Problem: ", id)
    }
    data.table(
      theta_id = id,
      omega_true = as.numeric(th["omega"]),
      alpha_true = as.numeric(th["alpha"]),
      beta_true  = as.numeric(th["beta"]),
      persist_true = as.numeric(th["alpha"] + th["beta"]),
      arch_share_true = as.numeric(th["alpha"] / (th["alpha"] + th["beta"]))
    )
  }))
}

# Check the design, tuning grid and optimizer starts before allocating fits.
validate_settings <- function() {
  if (length(N_GRID) == 0L || any(!is.finite(N_GRID)) || any(N_GRID < 1L)) {
    stop("N_GRID must contain positive finite sample sizes.")
  }
  if (!is.finite(N_REP) || N_REP < 1L) stop("N_REP must be a positive integer.")
  if (nrow(SCENARIOS) == 0L) stop("No scenarios selected. Check getOption('scenario_id').")
  if (any(!is.finite(GAMMA_GRID) | GAMMA_GRID <= 0 | GAMMA_GRID > 1)) {
    stop("GAMMA_GRID must contain finite values in (0, 1].")
  }
  if (length(YOHAI_GAMMA0_GRID) == 0L || any(!is.finite(YOHAI_GAMMA0_GRID) | YOHAI_GAMMA0_GRID <= 0)) {
    stop("YOHAI_GAMMA0_GRID must contain positive finite starting values.")
  }
  if (!is.finite(YOHAI_START_ALPHA0) || YOHAI_START_ALPHA0 < 0) {
    stop("YOHAI_START_ALPHA0 must be finite and nonnegative.")
  }
  if (!is.finite(YOHAI_START_BETA0) || YOHAI_START_BETA0 < 0) {
    stop("YOHAI_START_BETA0 must be finite and nonnegative.")
  }
  if (YOHAI_START_ALPHA0 + YOHAI_START_BETA0 >= 1) {
    stop("Yohai starting alpha0 + beta0 must be less than 1.")
  }
  theta_dt <- make_theta_dt(THETAS)
  if (any(!is.finite(theta_dt$omega_true)) || any(!is.finite(theta_dt$alpha_true)) || any(!is.finite(theta_dt$beta_true))) {
    stop("All true parameter values must be finite.")
  }
  if (any(theta_dt$omega_true < COMPACT$omega_lb | theta_dt$omega_true > COMPACT$omega_ub)) {
    stop("True omega values must lie inside [COMPACT$omega_lb, COMPACT$omega_ub].")
  }
  if (any(theta_dt$alpha_true < 0 | theta_dt$beta_true < 0 | theta_dt$persist_true >= 1)) {
    stop("Each true theta must satisfy alpha >= 0, beta >= 0, and alpha + beta < 1.")
  }
  invisible(TRUE)
}
validate_settings()

# Use the same design builder for the original and replacement paths.
# The data_id supplies the same seed across task orders and subsets.
design_from_combos <- function(combos) {
  theta_dt <- make_theta_dt(THETAS)
  base <- copy(as.data.table(combos))
  base[, n := as.integer(n)]
  base[, rep := as.integer(rep)]
  base <- merge(base, theta_dt, by = "theta_id", sort = FALSE)
  base <- merge(base, SCENARIOS, by = "scenario_id", sort = FALSE)
  base[, data_id := safe_id(theta_id, scenario_id, sprintf("n%04d", n), sprintf("r%04d", rep))]
  setorder(base, theta_id, scenario_id, n, rep)
  base[, data_seed := vapply(data_id, make_seed_from_id, integer(1), base_seed = BASE_SEED)]
  base[, data_file := normalizePath(file.path(DATA_DIR, paste0(data_id, ".rds")), mustWork = FALSE)]
  base[]
}

build_design <- function() {
  theta_dt <- make_theta_dt(THETAS)
  combos <- CJ(theta_id = theta_dt$theta_id,
               scenario_id = SCENARIOS$scenario_id,
               n = as.integer(N_GRID),
               rep = seq_len(N_REP),
               sorted = FALSE)
  # The paper omits 5% contamination for the highly persistent theta2.
  combos <- combos[!(theta_id == "theta2" & scenario_id == "normal_contam05")]
  design_from_combos(combos)
}

# Export the base design before any replacement replications are generated.
DESIGN <- build_design()
if (!nrow(DESIGN)) stop("The selected settings contain no simulation cells.", call. = FALSE)
if (anyDuplicated(DESIGN$data_id)) stop("Duplicated data_id values detected.")
fwrite(DESIGN, file.path(CSV_DIR, "dataset_design.csv"))
