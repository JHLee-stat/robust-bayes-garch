# ------------------------------- RUN FITS ------------------------------------
# Fit the original paths, check the HMC diagnostics and add replacement
# paths for design cells that fall short of their target number of replications.

# Keys identifying a design cell and a single replicate within a cell.
CELL_KEYS <- c("theta_id", "scenario_id", "n")
REP_KEYS  <- c(CELL_KEYS, "rep")
N_METHODS <- nrow(METHODS)
TOPUP_METHOD_IDS <- METHODS[method_id != "Yohai_BM", method_id]
N_TOPUP_METHODS <- length(TOPUP_METHOD_IDS)

# Read fit caches and verify their task IDs before collecting results.
load_results <- function(tasks) {
  files <- tasks$result_file[file.exists(tasks$result_file)]
  if (length(files) == 0L) return(data.table())
  out <- rbindlist(lapply(files, readRDS), fill = TRUE)
  if (anyDuplicated(out$task_id) || any(!out$task_id %in% tasks$task_id)) {
    stop("Duplicated or unexpected task_id in result caches.")
  }
  out[]
}

# Select paths on which every requested Bayesian method succeeded. Use the
# diagnostic-adjusted rows when available. MY-BM failures stay in the results
# as benchmark outcomes.
valid_replicates <- function(results) {
  if (nrow(results) == 0L) return(results[0, ..REP_KEYS])

  # If Yohai BM is the only selected method, top-up has nothing to enforce.
  if (N_TOPUP_METHODS == 0L) return(unique(results[, ..REP_KEYS]))

  z <- results[method_id %in% TOPUP_METHOD_IDS]
  agg <- z[, .(
    n_ok = sum(ok %in% TRUE), n_tot = .N,
    n_methods = uniqueN(method_id)
  ), by = REP_KEYS]
  agg[
    n_ok == N_TOPUP_METHODS &
      n_tot == N_TOPUP_METHODS &
      n_methods == N_TOPUP_METHODS,
    ..REP_KEYS
  ]
}

# Create or reuse the training paths before fitting methods to them.
message("Generating/reusing datasets ...")
generate_datasets(DESIGN)

# Fit reps 1 through N_REP, reusing existing caches.
run_all_fits(TASKS, label = "base fits")
ALL_DESIGN <- copy(DESIGN)
ALL_TASKS  <- copy(TASKS)
all_cells  <- unique(DESIGN[, ..CELL_KEYS])
HMC_DIAGNOSTICS_ACTIVE <- RUN_HMC_DIAGNOSTIC_RERUN && any(METHODS$method_id != "Yohai_BM")
HMC_ADJUSTMENT_ALL <- NULL
round_i <- 0L

repeat {
  RESULTS_RAW <- load_results(ALL_TASKS)
  if (nrow(RESULTS_RAW) != nrow(ALL_TASKS) || !setequal(RESULTS_RAW$task_id, ALL_TASKS$task_id)) {
    stop("Not all method-fit caches are available. Resume the simulation before collecting results.")
  }

  # Rerun flagged fits on the same path first. Mark unresolved fits as failed
  # before calculating how many replacement paths are needed.
  RESULTS_FOR_SELECTION <- copy(RESULTS_RAW)
  if (HMC_DIAGNOSTICS_ACTIVE) {
    message("Checking HMC diagnostics before top-up/selection ...")
    HMC_ADJUSTMENT_ALL <- build_hmc_adjusted_outputs(
      RESULTS_RAW, ALL_TASKS, write_outputs = FALSE
    )
    RESULTS_FOR_SELECTION <- HMC_ADJUSTMENT_ALL$adjusted
  }

  if (!USE_TOPUP) break

  vr <- valid_replicates(RESULTS_FOR_SELECTION)
  vcount <- vr[, .(n_valid = .N), by = CELL_KEYS]
  deficits <- merge(all_cells, vcount, by = CELL_KEYS, all.x = TRUE)
  deficits[is.na(n_valid), n_valid := 0L]
  deficits[, deficit := pmax(0L, N_REP - n_valid)]

  # The replacement limit covers both fitting errors and diagnostic failures.
  used <- ALL_DESIGN[rep > N_REP, .(n_extra = uniqueN(rep)), by = CELL_KEYS]
  deficits <- merge(deficits, used, by = CELL_KEYS, all.x = TRUE)
  deficits[is.na(n_extra), n_extra := 0L]
  deficits[, room := pmax(0L, MAX_EXTRA_PER_CELL - n_extra)]
  deficits[, add_n := pmin(deficit, room)]
  need <- deficits[add_n > 0L]
  if (nrow(need) == 0L) break

  round_i <- round_i + 1L
  message(sprintf(
    "Top-up round %d: %d cell(s) short of N_REP=%d valid replicates after fit/HMC checks; drawing/reusing %d replacement path(s).",
    round_i, nrow(need), N_REP, sum(need$add_n)
  ))

  # Assign stable indices to replacement paths so a restart can reuse their
  # data and fit caches.
  new_combos <- need[, .(rep = seq.int(N_REP + n_extra + 1L, length.out = add_n)),
                     by = CELL_KEYS]
  new_design <- design_from_combos(new_combos[, .(theta_id, scenario_id, n, rep)])
  generate_datasets(new_design)
  new_tasks <- build_tasks(new_design, METHODS)

  ALL_DESIGN <- rbind(ALL_DESIGN, new_design)
  ALL_TASKS  <- rbind(ALL_TASKS, new_tasks)
  if (anyDuplicated(ALL_TASKS$task_id)) stop("Duplicated task_id values after top-up.")
  run_all_fits(new_tasks, label = sprintf("top-up round %d", round_i))
  # Each replacement is subject to the same two diagnostic reruns on the next
  # iteration, before it can be counted as a valid replicate.
}

if (!USE_TOPUP) {
  message("Top-up disabled: keeping the original N_REP paths and reporting unresolved failures.")
}
