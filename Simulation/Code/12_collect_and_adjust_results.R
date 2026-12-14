# ----------------------------- COLLECT RESULTS -------------------------------
# Select the analysis paths after any HMC reruns and replacements.

if (USE_TOPUP) {
  # Select the first N_REP eligible paths per design cell by generation index.
  vr <- valid_replicates(RESULTS_FOR_SELECTION)
  setorder(vr, theta_id, scenario_id, n, rep)
  vr[, sel_rank := seq_len(.N), by = CELL_KEYS]
  sel_map <- vr[sel_rank <= N_REP, .(theta_id, scenario_id, n, rep, new_rep = sel_rank)]
} else {
  sel_map <- unique(ALL_TASKS[, ..REP_KEYS])
  sel_map[, new_rep := rep]
}

# The selected base and HMC-adjusted summaries share paths and ranks.
# rep_orig is the generation index, and rep is the analysis rank within a cell.
# task_id and data_id link back to the original fits and paths.
apply_selection <- function(dt) {
  if (nrow(dt) == 0L && !all(REP_KEYS %in% names(dt))) return(copy(dt))
  out <- merge(dt, sel_map, by = REP_KEYS)
  out[, rep_orig := as.integer(rep)]
  out[, rep := as.integer(new_rep)][, new_rep := NULL]
  setorder(out, theta_id, scenario_id, n, rep, method_order)
  out[]
}
RESULTS <- apply_selection(RESULTS_RAW)
SELECTED_TASKS <- apply_selection(ALL_TASKS)

short_cells <- merge(all_cells, sel_map[, .(n_sel = .N), by = CELL_KEYS],
                     by = CELL_KEYS, all.x = TRUE)
short_cells[is.na(n_sel), n_sel := 0L]
short_cells <- short_cells[n_sel < N_REP]

# Raw files retain all attempted paths, including failures and rejected extras.
saveRDS(RESULTS_RAW, file.path(RUN_DIR, "all_fit_summaries_raw.rds"))
fwrite(RESULTS_RAW, file.path(CSV_DIR, "all_fit_summaries_raw.csv"))
fwrite(ALL_TASKS, file.path(CSV_DIR, "method_fit_tasks_all.csv"))
fwrite(ALL_DESIGN, file.path(CSV_DIR, "dataset_design_all.csv"))

# Write the selected fits from the base run and record their training paths.
saveRDS(RESULTS, file.path(RUN_DIR, "all_fit_summaries.rds"))
fwrite(RESULTS, file.path(CSV_DIR, "all_fit_summaries.csv"))
fwrite(SELECTED_TASKS, file.path(CSV_DIR, "method_fit_tasks.csv"))
selection_cols <- c("theta_id", "scenario_id", "n", "rep", "rep_orig", "data_id", "data_seed", "data_file")
fwrite(unique(SELECTED_TASKS[, ..selection_cols]), file.path(CSV_DIR, "dataset_selection.csv"))

# Audit one row per attempted path. Persistent diagnostic failures remain in
# this audit even when their replacements fill the final target successfully.
persistent_ids <- if (!is.null(HMC_ADJUSTMENT_ALL)) HMC_ADJUSTMENT_ALL$persistent$task_id else character()
REPLICATE_STATUS <- RESULTS_FOR_SELECTION[, .(
  data_id = data_id[1],
  n_methods = .N,
  n_ok = sum(ok %in% TRUE),
  n_failed = sum(!ok %in% TRUE),
  n_persistent_hmc_failed = sum(task_id %in% persistent_ids),
  fully_valid = .N == N_METHODS && uniqueN(method_id) == N_METHODS && all(ok %in% TRUE)
), by = REP_KEYS]
base_failures <- RESULTS_RAW[, .(n_base_fit_failed = sum(!ok %in% TRUE)), by = REP_KEYS]
REPLICATE_STATUS <- merge(REPLICATE_STATUS, base_failures, by = REP_KEYS, all.x = TRUE)
REPLICATE_STATUS <- merge(REPLICATE_STATUS, sel_map, by = REP_KEYS, all.x = TRUE)
REPLICATE_STATUS[, `:=`(selected = !is.na(new_rep), is_topup = rep > N_REP)]
setnames(REPLICATE_STATUS, c("rep", "new_rep"), c("rep_orig", "rep_selected"))
setorder(REPLICATE_STATUS, theta_id, scenario_id, n, rep_orig)
fwrite(REPLICATE_STATUS, file.path(CSV_DIR, "topup_replicate_status.csv"))

HMC_ADJUSTMENT <- NULL
if (HMC_DIAGNOSTICS_ACTIVE) {
  # Save the HMC-adjusted results for all attempted fits before selecting paths.
  saveRDS(HMC_ADJUSTMENT_ALL$adjusted, file.path(RUN_DIR, "all_fit_summaries_hmc_adjusted_raw.rds"))
  fwrite(HMC_ADJUSTMENT_ALL$adjusted, file.path(CSV_DIR, "all_fit_summaries_hmc_adjusted_raw.csv"))
  HMC_ADJUSTMENT <- HMC_ADJUSTMENT_ALL
  HMC_ADJUSTMENT$adjusted <- apply_selection(HMC_ADJUSTMENT_ALL$adjusted)
  HMC_ADJUSTMENT$adjusted_tasks <- build_hmc_adjusted_task_grid(SELECTED_TASKS, HMC_ADJUSTMENT$adjusted)
  HMC_ADJUSTMENT$replacements <- apply_selection(HMC_ADJUSTMENT_ALL$replacements)
  HMC_ADJUSTMENT$remaining <- hmc_flagged_rows(HMC_ADJUSTMENT$adjusted)
  # Record persistent failures both across all attempts and among selected fits.
  HMC_ADJUSTMENT <- write_hmc_adjusted_outputs(HMC_ADJUSTMENT)
} else if (RUN_HMC_DIAGNOSTIC_RERUN) {
  message("HMC diagnostic rerun skipped because no Bayesian/Stan methods were selected.")
} else {
  message("HMC diagnostic rerun skipped. Set options(run_hmc_diagnostic_rerun = TRUE) to enable it.")
}

SIM_MANIFEST$expected_n_tasks <- nrow(SELECTED_TASKS)
SIM_MANIFEST$expected_n_datasets <- nrow(sel_map)
SIM_MANIFEST$n_attempted_datasets <- nrow(ALL_DESIGN)
SIM_MANIFEST$n_extra_datasets <- sum(ALL_DESIGN$rep > N_REP)
SIM_MANIFEST$n_rejected_datasets <- sum(!REPLICATE_STATUS$fully_valid)
SIM_MANIFEST$use_topup <- USE_TOPUP
SIM_MANIFEST$topup_after_hmc_diagnostics <- USE_TOPUP && HMC_DIAGNOSTICS_ACTIVE
SIM_MANIFEST$max_extra_per_cell <- MAX_EXTRA_PER_CELL
SIM_MANIFEST$top_up_rounds <- round_i
SIM_MANIFEST$topup_selection_policy <- if (USE_TOPUP) {
  "First N_REP paths per cell on which all selected Bayesian methods pass fitting and enabled HMC checks."
} else {
  "Original N_REP paths; failures retained."
}
SIM_MANIFEST$hmc_diagnostic_rerun <- list(enabled = HMC_DIAGNOSTICS_ACTIVE)
if (!is.null(HMC_ADJUSTMENT)) {
  SIM_MANIFEST$hmc_diagnostic_rerun <- list(
    enabled = TRUE,
    thresholds = list(max_rhat = HMC_DIAG_RHAT_MAX, min_ess = HMC_DIAG_MIN_ESS,
                      max_divergent = HMC_DIAG_MAX_DIVERGENT),
    first_pass = HMC_RERUN_FIRST,
    second_pass = HMC_RERUN_SECOND,
    expected_n_tasks = nrow(HMC_ADJUSTMENT$adjusted_tasks),
    n_original_flagged = nrow(HMC_ADJUSTMENT$original_flagged),
    n_replacements_used = nrow(HMC_ADJUSTMENT$replacements),
    n_persistent_failures = nrow(HMC_ADJUSTMENT$persistent),
    n_persistent_failures_selected = nrow(HMC_ADJUSTMENT$persistent_selected),
    n_remaining_flagged_ok = nrow(HMC_ADJUSTMENT$remaining),
    outputs = list(
      adjusted_results_rds = file.path(RUN_DIR, "all_fit_summaries_hmc_adjusted.rds"),
      adjusted_results_csv = file.path(CSV_DIR, "all_fit_summaries_hmc_adjusted.csv"),
      adjusted_tasks_csv = file.path(CSV_DIR, "method_fit_tasks_hmc_adjusted.csv"),
      adjusted_summary_rds = file.path(RUN_DIR, "summary_by_design_method_hmc_adjusted.rds"),
      adjusted_summary_csv = file.path(CSV_DIR, "summary_by_design_method_hmc_adjusted.csv"),
      adjusted_raw_rds = file.path(RUN_DIR, "all_fit_summaries_hmc_adjusted_raw.rds")
    )
  )
}
# Tell the downstream reader which file contains the selected analysis fits.
SIM_MANIFEST$analysis_result_stem <- if (HMC_DIAGNOSTICS_ACTIVE) {
  "all_fit_summaries_hmc_adjusted"
} else {
  "all_fit_summaries"
}
saveRDS(SIM_MANIFEST, file.path(RUN_DIR, "simulation_manifest.rds"))

message("Done running simulations.")
if (USE_TOPUP && round_i > 0L) {
  message("Replacement paths were generated/reused in ", round_i, " round(s) after fit/HMC checks.")
}
short_file <- file.path(CSV_DIR, "cells_below_target_nrep.csv")
# Always refresh this file so an old shortfall is not left over after recovery.
fwrite(short_cells, short_file)
if (USE_TOPUP && nrow(short_cells) > 0L) {
  warning(
    "WARNING: ", nrow(short_cells), " cell(s) could not reach N_REP=", N_REP,
    " valid replicates within MAX_EXTRA_PER_CELL=", MAX_EXTRA_PER_CELL,
    " extra draws. Only valid paths were selected; the final count is below target. ",
    "Check this before post-processing. See: ",
    normalizePath(short_file, mustWork = FALSE),
    call. = FALSE, immediate. = TRUE
  )
} else if (USE_TOPUP) {
  message("Every design cell has N_REP=", N_REP, " paired valid replicates after fitting and enabled HMC checks.")
} else {
  failed_n <- sum(!RESULTS_FOR_SELECTION$ok %in% TRUE)
  message("Every design-method cell keeps the original N_REP=", N_REP, " paths.")
  message("Failed rows retained after fitting/enabled HMC checks: ", failed_n)
}
message("Raw results (all attempted paths, including failures/extras):")
message("  ", normalizePath(file.path(RUN_DIR, "all_fit_summaries_raw.rds"), mustWork = FALSE))
message("Canonical base results (same selected paths as the adjusted files):")
message("  ", normalizePath(file.path(RUN_DIR, "all_fit_summaries.rds"), mustWork = FALSE))
if (!is.null(HMC_ADJUSTMENT)) {
  message("Final HMC-adjusted analysis results:")
  message("  ", normalizePath(file.path(RUN_DIR, "all_fit_summaries_hmc_adjusted.rds"), mustWork = FALSE))
  message("  ", normalizePath(file.path(CSV_DIR, "summary_by_design_method_hmc_adjusted.csv"), mustWork = FALSE))
  message(
    "  initially flagged (all attempted paths)=", nrow(HMC_ADJUSTMENT$original_flagged),
    "; successful reruns used in final set=", nrow(HMC_ADJUSTMENT$replacements),
    "; persistent failures encountered=", nrow(HMC_ADJUSTMENT$persistent),
    "; persistent failures in final set=", nrow(HMC_ADJUSTMENT$persistent_selected),
    "; remaining ok flagged=", nrow(HMC_ADJUSTMENT$remaining)
  )
}
message("Simulation pipeline finished.")
