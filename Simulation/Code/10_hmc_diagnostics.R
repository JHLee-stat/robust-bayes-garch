# ------------------------ HMC DIAGNOSTIC RERUN -------------------------------
# Check completed Bayesian fits against the configured R-hat, effective
# sample size and divergence thresholds.
hmc_flagged_rows <- function(results) {
  if (nrow(results) == 0L) return(results[0])
  # An all-error batch may lack the sampler diagnostic columns.
  if (!any(results$method_id != "Yohai_BM" & results$ok %in% TRUE)) return(results[0])

  required_cols <- c("method_id", "ok", "max_rhat", "min_ess_bulk", "min_ess_tail", "n_divergent")
  missing_cols <- setdiff(required_cols, names(results))
  if (length(missing_cols) > 0L) {
    stop("HMC diagnostic check needs missing columns: ", paste(missing_cols, collapse = ", "))
  }

  results[
    method_id != "Yohai_BM" &
      ok == TRUE &
      (
        (is.finite(max_rhat) & max_rhat > HMC_DIAG_RHAT_MAX) |
          (is.finite(min_ess_bulk) & min_ess_bulk < HMC_DIAG_MIN_ESS) |
          (is.finite(min_ess_tail) & min_ess_tail < HMC_DIAG_MIN_ESS) |
          (is.finite(n_divergent) & n_divergent > HMC_DIAG_MAX_DIVERGENT)
      )
  ]
}

# A rerun is unresolved if fitting failed or a diagnostic is still outside
# its allowed range.
hmc_unresolved_rows <- function(results) {
  if (nrow(results) == 0L) return(results[0])

  failed <- results[ok != TRUE | is.na(ok)]
  flagged <- hmc_flagged_rows(results)
  unresolved <- rbindlist(list(failed, flagged), fill = TRUE)
  if (nrow(unresolved) > 0L) unresolved <- unique(unresolved, by = "task_id")
  unresolved[]
}

# Keep the original training path and write each pass to a separate cache.
prepare_hmc_rerun_tasks <- function(tasks, flagged, cache_dir, seed_offset = 0L) {
  rerun_tasks <- copy(tasks[task_id %in% flagged$task_id])
  if (nrow(rerun_tasks) == 0L) return(rerun_tasks)

  setorder(rerun_tasks, theta_id, scenario_id, n, rep, method_order)
  rerun_tasks[, original_result_file := result_file]
  rerun_tasks[, result_file := normalizePath(file.path(cache_dir, paste0(task_id, ".rds")), mustWork = FALSE)]

  if (!is.null(seed_offset) && as.integer(seed_offset) != 0L) {
    rerun_tasks[, stan_seed := as.integer((as.double(stan_seed) + as.double(seed_offset)) %% .Machine$integer.max)]
  }

  rerun_tasks[]
}

# Apply the sampler settings for a single rerun pass and restore the base
# settings on exit.
with_hmc_settings <- function(settings, expr) {
  old <- list(
    MCMC_CHAINS = MCMC_CHAINS,
    MCMC_WARMUP = MCMC_WARMUP,
    MCMC_SAMPLING = MCMC_SAMPLING,
    MCMC_THIN = MCMC_THIN,
    MCMC_ADAPT_DELTA = MCMC_ADAPT_DELTA,
    MCMC_MAX_TREEDEPTH = MCMC_MAX_TREEDEPTH,
    STAN_PARALLEL_CHAINS = STAN_PARALLEL_CHAINS,
    SAVE_STAN_CSV = SAVE_STAN_CSV,
    HMC_INIT_PROFILE = HMC_INIT_PROFILE
  )

  on.exit({
    MCMC_CHAINS <<- old$MCMC_CHAINS
    MCMC_WARMUP <<- old$MCMC_WARMUP
    MCMC_SAMPLING <<- old$MCMC_SAMPLING
    MCMC_THIN <<- old$MCMC_THIN
    MCMC_ADAPT_DELTA <<- old$MCMC_ADAPT_DELTA
    MCMC_MAX_TREEDEPTH <<- old$MCMC_MAX_TREEDEPTH
    STAN_PARALLEL_CHAINS <<- old$STAN_PARALLEL_CHAINS
    SAVE_STAN_CSV <<- old$SAVE_STAN_CSV
    HMC_INIT_PROFILE <<- old$HMC_INIT_PROFILE
  }, add = TRUE)

  MCMC_CHAINS <<- as.integer(settings$chains)
  MCMC_WARMUP <<- as.integer(settings$warmup)
  MCMC_SAMPLING <<- as.integer(settings$sampling)
  MCMC_THIN <<- as.integer(settings$thin)
  MCMC_ADAPT_DELTA <<- as.numeric(settings$adapt_delta)
  MCMC_MAX_TREEDEPTH <<- as.integer(settings$max_treedepth)
  STAN_PARALLEL_CHAINS <<- 1L
  SAVE_STAN_CSV <<- FALSE
  HMC_INIT_PROFILE <<- settings$init_profile

  force(expr)
}

# Record the inputs, results and diagnostic flags for one rerun pass.
run_hmc_rerun_pass <- function(tasks, flagged, pass_dir, settings,
                               pass_label,
                               tasks_filename,
                               input_filename,
                               results_filename,
                               still_filename) {
  cache_dir <- file.path(pass_dir, "cache")
  csv_dir <- file.path(pass_dir, "csv")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

  rerun_tasks <- prepare_hmc_rerun_tasks(
    tasks = tasks,
    flagged = flagged,
    cache_dir = cache_dir,
    seed_offset = settings$seed_offset
  )

  fwrite(rerun_tasks, file.path(csv_dir, tasks_filename))
  fwrite(flagged, file.path(csv_dir, input_filename))

  if (nrow(rerun_tasks) == 0L) {
    empty_results <- flagged[0L]
    fwrite(empty_results, file.path(csv_dir, results_filename))
    fwrite(empty_results, file.path(csv_dir, still_filename))
    return(list(tasks = rerun_tasks, results = empty_results, still_flagged = empty_results))
  }

  message(pass_label, ": ", nrow(rerun_tasks), " fit(s) to rerun.")
  message(
    pass_label, " HMC settings: chains=", settings$chains,
    ", warmup=", settings$warmup,
    ", sampling=", settings$sampling,
    ", adapt_delta=", settings$adapt_delta,
    ", max_treedepth=", settings$max_treedepth
  )

  rerun_results <- with_hmc_settings(
    settings,
    run_all_fits(
      rerun_tasks,
      workers = min(FUTURE_WORKERS, nrow(rerun_tasks)),
      label = pass_label
    )
  )

  # An older cache may contain a renumbered rep. Restore the replicate indices
  # from the current task grid by matching the stable task_id.
  idx <- match(rerun_results$task_id, rerun_tasks$task_id)
  if (anyNA(idx) || anyDuplicated(rerun_results$task_id) || nrow(rerun_results) != nrow(rerun_tasks)) {
    stop("Incomplete or inconsistent cached results in ", pass_label, ".")
  }
  rerun_results[, rep := as.integer(rerun_tasks$rep[idx])]
  rerun_results[, rep_orig := as.integer(
    if ("rep_orig" %in% names(rerun_tasks)) rerun_tasks$rep_orig[idx] else rerun_tasks$rep[idx]
  )]

  still_flagged <- hmc_flagged_rows(rerun_results)

  fwrite(rerun_results, file.path(csv_dir, results_filename))
  saveRDS(rerun_results, file.path(pass_dir, sub("\\.csv$", ".rds", results_filename)))
  fwrite(still_flagged, file.path(csv_dir, still_filename))

  message(pass_label, " complete; still flagged: ", nrow(still_flagged))

  list(tasks = rerun_tasks, results = rerun_results, still_flagged = still_flagged)
}

replace_adjusted_rows <- function(adjusted, replacements) {
  if (nrow(replacements) == 0L) return(adjusted)

  preserve_cols <- c(
    "task_id", "data_id", "theta_id", "scenario_id", "n", "rep", "rep_orig",
    "scenario_tex", "scenario_order", "innov", "contam_prob", "contam_scale",
    "omega_true", "alpha_true", "beta_true", "persist_true", "arch_share_true",
    "method_id", "method_group", "method_tex", "method_order", "stan_key",
    "likelihood", "gamma", "nu"
  )

  for (tid in unique(replacements$task_id)) {
    idx <- which(adjusted$task_id == tid)
    if (length(idx) == 0L) next

    rr <- replacements[task_id == tid][1]
    common <- setdiff(intersect(names(adjusted), names(rr)), preserve_cols)
    for (nm in common) {
      set(adjusted, i = idx, j = nm, value = rr[[nm]][1])
    }
  }

  adjusted[]
}

mark_persistent_hmc_failures <- function(adjusted, persistent_rows) {
  if (nrow(persistent_rows) == 0L) return(adjusted)

  estimate_cols <- grep(
    "^(est_|lo_|hi_|cover_|ci_width_|post_cor_ab$|boundary_mass$)",
    names(adjusted),
    value = TRUE
  )

  # Preserve design identifiers (especially rep/rep_orig) just as for a
  # successful rerun; a cached canonical rank must not change the data identity.
  adjusted <- replace_adjusted_rows(adjusted, persistent_rows)
  for (tid in unique(persistent_rows$task_id)) {
    idx <- which(adjusted$task_id == tid)
    if (length(idx) == 0L) next

    set(adjusted, i = idx, j = "ok", value = FALSE)
    if ("hmc_rerun_pass" %in% names(adjusted)) set(adjusted, i = idx, j = "hmc_rerun_pass", value = 2L)
    set(
      adjusted,
      i = idx,
      j = "error",
      value = "Persistent HMC diagnostic failure after two conservative reruns; excluded from method summary."
    )
    for (nm in estimate_cols) set(adjusted, i = idx, j = nm, value = NA_real_)
  }

  adjusted[]
}

# Aggregate fit estimates, intervals, diagnostics and failure counts by
# design cell and method for the run audit.
summarise_results <- function(results) {
  vars <- c("omega", "alpha", "beta", "persist", "arch_share")
  by_cols <- c(
    "theta_id", "scenario_id", "scenario_tex", "scenario_order", "n",
    "method_id", "method_group", "method_tex", "method_order",
    "gamma", "nu", "omega_true", "alpha_true", "beta_true",
    "persist_true", "arch_share_true"
  )
  skeleton <- unique(results[, ..by_cols])
  good <- copy(results[ok == TRUE])

  if (nrow(good) > 0L) {
    summ_good <- good[, {
      out <- list(n_ok = .N)
      for (v in vars) {
        est <- get(paste0("est_", v))
        lo <- get(paste0("lo_", v))
        hi <- get(paste0("hi_", v))
        tru <- get(paste0(v, "_true"))[1]
        cover <- as.numeric(lo <= tru & hi >= tru)
        out[[paste0("mean_", v)]] <- safe_mean(est)
        out[[paste0("mcse_mean_", v)]] <- mcse_mean(est)
        out[[paste0("sd_", v)]] <- safe_sd(est)
        out[[paste0("rmse_scaled_", v)]] <- sqrt(mean(((est - tru) / tru)^2, na.rm = TRUE))
        out[[paste0("cover_", v)]] <- safe_mean(cover)
        out[[paste0("mcse_cover_", v)]] <- mcse_binom(cover)
        out[[paste0("mean_ciwidth_", v)]] <- safe_mean(hi - lo)
        out[[paste0("mcse_ciwidth_", v)]] <- mcse_mean(hi - lo)
      }
      est_core <- cbind(est_omega, est_alpha, est_beta)
      true_core <- c(omega_true[1], alpha_true[1], beta_true[1])
      out$total_srmse <- calc_total_srmse(est_core, true_core)
      out$mcse_total_srmse <- calc_mcse_total_srmse(est_core, true_core)
      out$mean_post_cor_ab <- safe_mean(post_cor_ab)
      out$mcse_post_cor_ab <- mcse_mean(post_cor_ab)
      out$mean_boundary_mass <- safe_mean(boundary_mass)
      out$mcse_boundary_mass <- mcse_mean(boundary_mass)
      out$mean_runtime_sec <- safe_mean(runtime_sec)
      out$mean_divergent <- safe_mean(n_divergent)
      out$max_rhat <- suppressWarnings(max(max_rhat, na.rm = TRUE))
      if (!is.finite(out$max_rhat)) out$max_rhat <- NA_real_
      out$min_ess_bulk <- suppressWarnings(min(min_ess_bulk, na.rm = TRUE))
      if (!is.finite(out$min_ess_bulk)) out$min_ess_bulk <- NA_real_
      out$min_ess_tail <- suppressWarnings(min(min_ess_tail, na.rm = TRUE))
      if (!is.finite(out$min_ess_tail)) out$min_ess_tail <- NA_real_
      out
    }, by = by_cols]
  } else {
    summ_good <- skeleton[, .SD[0]]
    summ_good[, n_ok := integer()]
  }

  summ <- merge(skeleton, summ_good, by = by_cols, all.x = TRUE, sort = FALSE)
  summ[is.na(n_ok), n_ok := 0L]

  fail <- results[, .(
    n_started = .N,
    n_failed = sum(ok != TRUE | is.na(ok)),
    error_messages = paste(unique(na.omit(error)), collapse = " | ")
  ), by = .(theta_id, scenario_id, n, method_id)]
  summ <- merge(summ, fail, by = c("theta_id", "scenario_id", "n", "method_id"), all.x = TRUE, sort = FALSE)
  summ[, fail_rate := n_failed / n_started]
  setorder(summ, theta_id, scenario_order, n, method_order)
  summ[]
}

build_hmc_adjusted_task_grid <- function(selected_tasks, adjusted) {
  task_cols <- names(selected_tasks)
  out <- copy(selected_tasks)
  adjusted_task_ids <- unique(adjusted$task_id)
  out <- out[task_id %in% adjusted_task_ids]

  missing <- adjusted[!(task_id %in% out$task_id)]
  if (nrow(missing) > 0L) {
    add_cols <- intersect(task_cols, names(missing))
    add <- unique(missing[, ..add_cols], by = "task_id")

    if (
      "data_id" %in% names(add) &&
        all(c("data_id", "data_seed", "data_file") %in% task_cols) &&
        all(c("data_id", "data_seed", "data_file") %in% names(selected_tasks))
    ) {
      design_map <- unique(selected_tasks[, .(data_id, data_seed, data_file)])
      for (nm in intersect(c("data_seed", "data_file"), names(add))) add[, (nm) := NULL]
      add <- merge(add, design_map, by = "data_id", all.x = TRUE, sort = FALSE)
    }

    for (nm in setdiff(task_cols, names(add))) add[, (nm) := NA]
    add <- add[, ..task_cols]
    out <- rbindlist(list(out, add), fill = TRUE)
  }

  # Point the adjusted task grid at the cache that actually supplied the fit.
  idx <- match(out$task_id, adjusted$task_id)
  for (nm in intersect(c("result_file", "original_result_file", "stan_seed", "rep", "rep_orig", "hmc_rerun_pass"), names(adjusted))) {
    out[, (nm) := adjusted[[nm]][idx]]
  }
  setorder(out, theta_id, scenario_id, n, rep, method_order)
  out[]
}

# Rerun flagged fits before selecting the analysis paths. The second pass
# handles unresolved first-pass fits. Each pass can reuse its own caches.
build_hmc_adjusted_outputs <- function(results, selected_tasks, write_outputs = TRUE) {
  hmc_first_dir <- file.path(RUN_DIR, "hmc_rerun")
  hmc_second_dir <- file.path(RUN_DIR, "hmc_rerun_second_pass")
  original_flagged <- hmc_flagged_rows(results)
  adjusted <- copy(results)
  if (!"original_result_file" %in% names(adjusted)) adjusted[, original_result_file := NA_character_]
  adjusted[, hmc_rerun_pass := 0L]
  # Keep the audit columns when no rerun is needed, including on cache restarts.
  replacements <- adjusted[0L]
  persistent <- adjusted[0]

  if (nrow(original_flagged) > 0L) {
    pass1 <- run_hmc_rerun_pass(
      tasks = selected_tasks,
      flagged = original_flagged,
      pass_dir = hmc_first_dir,
      settings = HMC_RERUN_FIRST,
      pass_label = "HMC diagnostic rerun pass 1",
      tasks_filename = "rerun_tasks.csv",
      input_filename = "flagged_original_results.csv",
      results_filename = "rerun_results.csv",
      still_filename = "still_flagged_after_rerun.csv"
    )

    pass1_unresolved <- hmc_unresolved_rows(pass1$results)
    fwrite(pass1_unresolved, file.path(hmc_first_dir, "csv", "unresolved_after_rerun.csv"))

    pass2 <- run_hmc_rerun_pass(
      tasks = selected_tasks,
      flagged = pass1_unresolved,
      pass_dir = hmc_second_dir,
      settings = HMC_RERUN_SECOND,
      pass_label = "HMC diagnostic rerun pass 2",
      tasks_filename = "second_pass_tasks.csv",
      input_filename = "first_pass_unresolved.csv",
      results_filename = "second_pass_results.csv",
      still_filename = "still_flagged_after_second_pass.csv"
    )

    pass2_unresolved <- hmc_unresolved_rows(pass2$results)
    fwrite(pass2_unresolved, file.path(hmc_second_dir, "csv", "unresolved_after_second_pass.csv"))

    passed1 <- pass1$results[ok == TRUE & !(task_id %in% pass1_unresolved$task_id)]
    if (nrow(passed1) > 0L) passed1[, hmc_rerun_pass := 1L]

    passed2 <- if (nrow(pass2$results) > 0L) {
      pass2$results[ok == TRUE & !(task_id %in% pass2_unresolved$task_id)]
    } else {
      pass2$results
    }
    if (nrow(passed2) > 0L) passed2[, hmc_rerun_pass := 2L]

    replacements <- rbindlist(list(passed1, passed2), fill = TRUE)
    if (nrow(replacements) > 0L) {
      setorder(replacements, task_id, hmc_rerun_pass)
      replacements <- replacements[, .SD[.N], by = task_id]
    }

    adjusted <- replace_adjusted_rows(adjusted, replacements)
    adjusted <- mark_persistent_hmc_failures(adjusted, pass2_unresolved)
    persistent <- adjusted[task_id %in% pass2_unresolved$task_id]
  }

  ans <- list(
    adjusted = adjusted,
    adjusted_tasks = build_hmc_adjusted_task_grid(selected_tasks, adjusted),
    summary = NULL,
    original_flagged = original_flagged,
    replacements = replacements,
    persistent = persistent,
    remaining = hmc_flagged_rows(adjusted)
  )
  if (isTRUE(write_outputs)) ans <- write_hmc_adjusted_outputs(ans)
  ans
}

# Write the selected HMC-adjusted summaries and diagnostics. The audit
# includes persistent failures among all attempted fits and the selected fits.
write_hmc_adjusted_outputs <- function(adjustment) {
  adjustment$summary <- summarise_results(adjustment$adjusted)
  adjustment$persistent_selected <- adjustment$persistent[
    task_id %in% adjustment$adjusted$task_id
  ]
  saveRDS(adjustment$adjusted, file.path(RUN_DIR, "all_fit_summaries_hmc_adjusted.rds"))
  fwrite(adjustment$adjusted, file.path(CSV_DIR, "all_fit_summaries_hmc_adjusted.csv"))
  fwrite(adjustment$adjusted_tasks, file.path(CSV_DIR, "method_fit_tasks_hmc_adjusted.csv"))
  saveRDS(adjustment$summary, file.path(RUN_DIR, "summary_by_design_method_hmc_adjusted.rds"))
  fwrite(adjustment$summary, file.path(CSV_DIR, "summary_by_design_method_hmc_adjusted.csv"))
  fwrite(adjustment$original_flagged, file.path(CSV_DIR, "original_hmc_flagged_rows.csv"))
  fwrite(adjustment$replacements, file.path(CSV_DIR, "rerun_replacements_used.csv"))
  fwrite(adjustment$persistent, file.path(CSV_DIR, "persistent_hmc_failures.csv"))
  fwrite(adjustment$persistent_selected, file.path(CSV_DIR, "persistent_hmc_failures_selected.csv"))
  fwrite(adjustment$remaining, file.path(CSV_DIR, "remaining_hmc_flagged_ok_rows.csv"))
  adjustment
}
