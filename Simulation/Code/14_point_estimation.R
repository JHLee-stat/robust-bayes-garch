# ---------------------------- SECTIONS 3.1-3.3 -------------------------------
# Reuse the selected fits for Tables 1-5 and Figures 1-2. The figures include
# additional gamma values for the clean and 1% contamination settings.
run_point_estimation <- function(saved) {
  table_fits <- select_saved_fits(saved, PAPER_CELLS, PAPER_N, TABLE_METHODS, "Tables 1-5")
  curve_cells <- PAPER_CELLS[scenario_id %in% c("normal_clean", "normal_contam01")]
  curve_fits <- select_saved_fits(saved, curve_cells, PAPER_N, CURVE_METHODS, "Figures 1-2")
  fits <- unique(rbindlist(list(table_fits, curve_fits)), by = "task_id")
  est_columns <- paste0("est_", PARAMETERS)
  truth_columns <- paste0(PARAMETERS, "_true")
  require_result_columns(fits, est_columns, "Point estimates")
  # Summarize successful estimates within each cell and record the number
  # of failed fits for the table.
  summary <- fits[, {
    truth <- unlist(.SD[1L, truth_columns, with = FALSE], use.names = FALSE)
    estimates <- as.matrix(.SD[ok == TRUE, est_columns, with = FALSE])
    if (any(!is.finite(estimates))) stop("Non-finite values on a successful fit.", call. = FALSE)
    n_ok <- nrow(estimates)
    est_mean <- setNames(vapply(seq_along(PARAMETERS), function(j) safe_mean(estimates[, j]), numeric(1)),
                         paste0("mean_", PARAMETERS))
    est_mcse <- setNames(vapply(seq_along(PARAMETERS), function(j) mcse_mean(estimates[, j]), numeric(1)),
                         paste0("mcse_mean_", PARAMETERS))
    c(list(n_selected = .N, n_ok = n_ok, n_failed = .N - n_ok),
      as.list(est_mean), as.list(est_mcse),
      list(tsRMSE = if (n_ok) calc_total_srmse(estimates, truth) else NA_real_,
           tsRMSE_MCSE = calc_mcse_total_srmse(estimates, truth)))
  }, by = .(theta_id, scenario_id, n, method_id)]
  fwrite(summary, file.path(CSV_DIR, "point_estimation_summary.csv"))
  write_point_tables(summary)
  write_tsrmse_figures(summary)
  message("Sections 3.1-3.3: ", nrow(summary), " point-estimation summaries.")
  invisible(summary)
}
