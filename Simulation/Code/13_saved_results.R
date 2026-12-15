# ------------------------------- SHARED INPUT --------------------------------
# Read the selected fits and training paths shared by the Section 3 reports.
# The manifest identifies the base or HMC-adjusted summary to use.
read_simulation_results <- function(run_dir) {
  manifest_path <- file.path(run_dir, "simulation_manifest.rds")
  manifest <- if (file.exists(manifest_path)) readRDS(manifest_path) else list()
  base_stem <- "all_fit_summaries"
  adjusted_stem <- "all_fit_summaries_hmc_adjusted"
  # Prefer the RDS summary. Support CSV layouts from completed runs.
  result_paths <- function(stem) {
    c(file.path(run_dir, paste0(stem, ".rds")),
      file.path(run_dir, "csv", paste0(stem, ".csv")),
      file.path(run_dir, paste0(stem, ".csv")))
  }

  # Older runs use the diagnostic flag. If the old manifest has no flag,
  # prefer an adjusted file when available.
  stem <- manifest$analysis_result_stem
  if (is.null(stem)) {
    adjusted <- manifest$hmc_diagnostic_rerun$enabled
    if (is.null(adjusted)) adjusted <- any(file.exists(result_paths(adjusted_stem)))
    stem <- if (isTRUE(adjusted)) adjusted_stem else base_stem
  }
  if (length(stem) != 1L || !stem %in% c(base_stem, adjusted_stem)) {
    stop("Invalid analysis result in ", manifest_path, call. = FALSE)
  }
  paths <- result_paths(stem)
  files <- paths[file.exists(paths)]
  if (!length(files)) {
    stop("Missing ", stem, " in ", run_dir,
         ". Run fit first or set options(simulation_input_dir = ...) to the completed run.",
         call. = FALSE)
  }
  path <- files[1L]
  message("Reading selected fits: ", path)
  fits <- if (endsWith(path, ".rds")) as.data.table(readRDS(path)) else fread(path)

  required <- c("task_id", "data_id", "theta_id", "scenario_id", "n", "rep", "method_id", "ok",
                "innov", "contam_prob", "contam_scale", paste0(PARAMETERS, "_true"))
  require_result_columns(fits, required, "Saved fit summaries")
  if (!nrow(fits) || anyNA(fits[, ..required]) || anyDuplicated(fits$task_id) || !is.logical(fits$ok)) {
    stop("Invalid keys or status in the selected fit summaries: ", path, call. = FALSE)
  }
  if (!"rep_orig" %in% names(fits)) fits[, rep_orig := rep]

  n_rep <- if (is.null(manifest$N_REP)) PAPER_REPS else manifest$N_REP
  if (length(n_rep) != 1L || !is.finite(n_rep) || n_rep < 1L || n_rep != floor(n_rep)) {
    stop("Invalid replication count in ", manifest_path, ".", call. = FALSE)
  }
  list(fits = fits, datasets_dir = file.path(run_dir, "datasets"), n_rep = n_rep,
       base_seed = manifest$BASE_SEED, replay_burn_in = manifest$BURN_IN_DGP,
       burn_in = if (is.null(manifest$BURN_IN_DGP)) BURN_IN_DGP else manifest$BURN_IN_DGP)
}

require_result_columns <- function(fits, columns, label) {
  missing <- setdiff(columns, names(fits))
  if (length(missing)) stop(label, " missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
}

# Match the report's methods and design cells to a complete set of saved rows.
select_saved_fits <- function(saved, cells, sample_sizes, methods, label) {
  # rep is the selected rank and rep_orig is the generation index. All
  # methods at the same selected rank must point to the same original path.
  keys <- c("theta_id", "scenario_id", "n", "method_id")
  expected <- CJ(theta_id = unique(cells$theta_id), scenario_id = unique(cells$scenario_id),
                 n = sample_sizes, method_id = methods, sorted = FALSE)
  expected <- expected[cells, on = .(theta_id, scenario_id), nomatch = 0L]
  selected <- saved$fits[expected, on = keys, nomatch = 0L]
  n_rep <- saved$n_rep
  ranks <- seq_len(n_rep)
  counts <- selected[, .(n_fit = .N, ranks_match = setequal(rep, ranks)), by = keys]
  incomplete <- counts[expected, on = keys][is.na(n_fit) | n_fit != n_rep | !ranks_match]
  if (nrow(incomplete)) {
    cell <- incomplete[1L]
    stop(label, " needs ", n_rep, " selected fit rows per method and design cell. First incomplete cell: ",
         cell$theta_id, "/", cell$scenario_id, "/n=", cell$n, "/", cell$method_id, call. = FALSE)
  }
  # Report labels use the paper's parameter settings and innovation scenarios.
  truth_columns <- paste0(PARAMETERS, "_true")
  for (setting in unique(cells$theta_id)) {
    truth <- unlist(unique(selected[theta_id == setting, ..truth_columns]), use.names = FALSE)
    if (!isTRUE(all.equal(truth, unname(PAPER_THETAS[[setting]])))) {
      stop(label, " found true parameters that differ from the paper for ", setting, ".", call. = FALSE)
    }
  }
  scenarios <- unique(selected[, .(scenario_id, innov, contam_prob, contam_scale)])
  reference <- PAPER_SCENARIO_SETTINGS[match(scenarios$scenario_id, PAPER_SCENARIO_SETTINGS$scenario_id)]
  different <- scenarios$innov != reference$innov | scenarios$contam_prob != reference$contam_prob |
    (reference$contam_prob > 0 & scenarios$contam_scale != reference$contam_scale)
  if (any(different)) {
    stop(label, " found an innovation design that differs from the paper for ",
         paste(unique(scenarios$scenario_id[different]), collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(selected[, .(data_id, method_id)]) || anyNA(selected$rep_orig)) {
    stop(label, " found duplicate path/method rows or missing original replicate indices.", call. = FALSE)
  }
  pairs <- selected[, .(paths = uniqueN(data_id), original_ranks = uniqueN(rep_orig)),
                    by = .(theta_id, scenario_id, n, rep)]
  if (any(pairs$paths != 1L | pairs$original_ranks != 1L)) {
    stop(label, " found methods fitted to different paths at the same selected rank.", call. = FALSE)
  }
  selected
}

# Recreate a missing path from its original data ID and saved DGP settings.
regenerate_saved_dataset <- function(saved, fits) {
  keys <- c("data_id", "theta_id", "scenario_id", "n", "innov",
            "contam_prob", "contam_scale", paste0(PARAMETERS, "_true"))
  dat <- as.list(fits[1L, ..keys])
  dat$rep <- fits$rep_orig[1L]
  expected_id <- safe_id(dat$theta_id, dat$scenario_id,
                         sprintf("n%04d", dat$n), sprintf("r%04d", dat$rep))
  if (!identical(dat$data_id, expected_id) || length(saved$base_seed) != 1L ||
      !is.finite(saved$base_seed) || length(saved$replay_burn_in) != 1L ||
      !is.finite(saved$replay_burn_in)) {
    stop("Cannot replay training dataset: ", dat$data_id)
  }
  dat$data_seed <- make_seed_from_id(dat$data_id, saved$base_seed)
  theta <- c(omega = dat$omega_true, alpha = dat$alpha_true, beta = dat$beta_true)
  simulated <- with_simulation_rng({
    set.seed(dat$data_seed)
    simulate_garch11(n = dat$n, theta = theta, burn = saved$replay_burn_in,
                     innov = dat$innov, contam_prob = dat$contam_prob,
                     contam_scale = dat$contam_scale)
  })
  dat$y <- simulated$y
  dat$sigma2_n <- simulated$sigma2_n
  dat$burn_in <- saved$replay_burn_in
  dat
}

# Resolve the training path by data_id relative to the input run directory.
# Check its design values and original index against the selected fit rows.
read_saved_dataset <- function(saved, fits) {
  id <- fits$data_id[1L]
  if (is.na(id) || !grepl("^[A-Za-z0-9_.-]+$", id)) stop("Invalid simulation data_id.", call. = FALSE)
  path <- file.path(saved$datasets_dir, paste0(id, ".rds"))
  dat <- if (file.exists(path)) readRDS(path) else regenerate_saved_dataset(saved, fits)
  keys <- c("data_id", "theta_id", "scenario_id", "n", "innov", "contam_prob", "contam_scale",
            paste0(PARAMETERS, "_true"))
  for (key in keys) {
    recorded <- unique(fits[[key]])
    if (length(recorded) != 1L || !isTRUE(all.equal(recorded, dat[[key]], check.attributes = FALSE))) {
      stop("Fit/dataset mismatch for ", id, " in ", key, ".", call. = FALSE)
    }
  }
  if (length(dat$rep) != 1L || !all(fits$rep_orig == dat$rep)) {
    stop("Original replicate mismatch for ", id, ".", call. = FALSE)
  }
  if (!is.numeric(dat$y) || length(dat$y) != dat$n || any(!is.finite(dat$y))) {
    stop("Invalid training observations for ", id, ".", call. = FALSE)
  }
  dat
}
