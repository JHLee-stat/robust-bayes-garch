# ------------------------------- FIT TASKS -----------------------------------
# Run a batch of base fits, diagnostic reruns or replacement fits.
# The task-level caches let interrupted runs resume from completed tasks.
run_all_fits <- function(tasks, workers = FUTURE_WORKERS, label = "fits") {
  sim_start_time <- Sys.time()
  cat(label, " started at: ",
      format(sim_start_time, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  
  if (nrow(tasks) == 0L) {
    cat(label, ": no tasks.\n")
    return(data.table())
  }
  
  todo <- tasks[!file.exists(result_file)]

  # Start larger sample sizes first to reduce the time spent waiting for the
  # longest fits at the end of a batch.
  if (nrow(todo) > 0L && "n" %in% names(todo)) setorder(todo, -n)
  n_todo <- nrow(todo)
  workers_to_use <- min(workers, n_todo)

  if (workers_to_use == 1L) {
    for (i in seq_len(n_todo)) fit_one_task(todo[i])
    cat(label, ": completed ", n_todo, " fit(s).\n", sep = "")
  } else if (workers_to_use > 1L) {
    future::plan(future::multisession, workers = workers_to_use)
    on.exit(future::plan(future::sequential), add = TRUE)
    
    opts <- furrr::furrr_options(
      seed = TRUE,
      packages = c("data.table",
                   if (any(todo$stan_key != "yohai")) c("cmdstanr", "posterior"),
                   if (any(todo$stan_key == "yohai")) c("robustGarch", "xts", "Rsolnp")),
      # Dispatch chunks to workers to keep overhead low.
      scheduling = 1
    )
    
    # Progress is measured by newly created cache files.
    task_result_files <- tasks$result_file
    n_before <- sum(file.exists(task_result_files))
    
    # A lightweight background monitor prints progress while the main R session
    # is blocked inside future_walk().
    monitor <- callr::r_bg(
      func = function(result_files, n_before, n_todo, start_time) {
        repeat {
          Sys.sleep(5)
          n_done <- sum(file.exists(result_files)) - n_before
          n_done <- max(0L, min(n_done, n_todo))
          if (n_todo > 0) {
            pct <- 100 * n_done / n_todo
            elapsed_sec <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
            if (n_done > 0) {
              est_total <- elapsed_sec / n_done * n_todo
              remaining <- max(0, est_total - elapsed_sec)
              eta <- Sys.time() + remaining
              eta_str <- format(eta, "%H:%M:%S")
            } else {
              eta_str <- "--:--:--"
            }
            cat(sprintf(
              "\rProgress: %6.2f%% (%d/%d) | elapsed: %.1f min | ETA: %s   ",
              pct, n_done, n_todo, elapsed_sec / 60, eta_str
            ))
          }
          if (n_done >= n_todo) break
        }
      },
      args = list(
        result_files = task_result_files,
        n_before = n_before,
        n_todo = n_todo,
        start_time = sim_start_time
      ),
      stdout = ""  # Do not pipe monitor output back into the main session.
    )
    on.exit(monitor$kill(), add = TRUE)
    
    # Run all missing fits. Each call writes one task-level RDS cache file.
    furrr::future_walk(
      seq_len(n_todo),
      function(i) fit_one_task(todo[i]),
      .options = opts,
      .progress = FALSE
    )
    
    monitor$kill()
    cat(sprintf(
      "\rProgress: 100.00%% (%d/%d) | elapsed: %.1f min | ETA: done         \n",
      n_todo, n_todo,
      as.numeric(difftime(Sys.time(), sim_start_time, units = "mins"))
    ))
    
  } else {
    cat(label, ": 100.00% | no remaining fits. Reusing existing result files.\n")
  }
  
  sim_end_time <- Sys.time()
  elapsed_total <- difftime(sim_end_time, sim_start_time, units = "mins")
  cat(label, " finished at: ",
      format(sim_end_time, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  cat(label, " elapsed time: ",
      round(as.numeric(elapsed_total), 2), " minutes\n", sep = "")
  
  res_files <- tasks$result_file[file.exists(tasks$result_file)]
  rbindlist(lapply(res_files, readRDS), fill = TRUE)
}
