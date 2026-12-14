# ------------------------------- METHODS -------------------------------------
# Register the Gaussian and standardized Student-t EOPEs, Gaussian EDPEs
# and the Muler-Yohai bounded-M benchmark. method_grid.csv records the
# method IDs and settings used to link estimates and forecasts.

# Each row describes one estimator. method_id links fit tasks, forecast
# scores and cached results. method_order fixes the reporting order and
# method_tex records a TeX label. gamma is the DPD tuning value and nu is
# the Student-t degrees of freedom.
# A tuning field is NA when it does not apply to the estimator.
build_methods <- function(gamma_grid = GAMMA_GRID) {
  # Each positive gamma defines a separate DPD posterior-mean estimator.
  # likelihood selects the corresponding Stan model target.
  edpe <- data.table(
    method_id    = sprintf("EDPE_g%0.2f", gamma_grid),
    method_group = "EDPE ($\\gamma$)",
    method_tex   = sprintf("$%0.2f$", gamma_grid),
    stan_key     = "dpd_t",
    likelihood   = 2L,
    gamma        = gamma_grid,
    nu           = NA_real_,
    method_order = seq_along(gamma_grid) + 10L
  )

  # The ordinary posteriors use Gaussian or unit-variance Student-t
  # innovations. The t methods keep nu fixed at 5 or 7. The MY-BM row
  # routes to the frequentist optimizer through stan_key = 'yohai'.
  all_methods <- rbindlist(list(
    data.table(method_id = "EOPE_N",
               method_group = "EOPE ($f_\\epsilon$)", method_tex = "$N(0,1)$",
               stan_key = "dpd_t",
               likelihood = 1L, gamma = NA_real_, nu = NA_real_, method_order = 1L),
    data.table(method_id = "EOPE_t5",
               method_group = "EOPE ($f_\\epsilon$)", method_tex = "$t(5)$",
               stan_key = "dpd_t",
               likelihood = 3L, gamma = NA_real_, nu = 5.0, method_order = 2L),
    data.table(method_id = "EOPE_t7",
               method_group = "EOPE ($f_\\epsilon$)", method_tex = "$t(7)$",
               stan_key = "dpd_t",
               likelihood = 3L, gamma = NA_real_, nu = 7.0, method_order = 3L),
    data.table(method_id = "Yohai_BM", method_group = "MY-BM", method_tex = "MY-BM",
               stan_key = "yohai", likelihood = NA_integer_, gamma = NA_real_,
               nu = NA_real_, method_order = 4L),
    edpe
  ), fill = TRUE)[order(method_order)]

  methods <- if (identical(ESTIMATION_METHODS, "all")) {
    all_methods
  } else if (identical(ESTIMATION_METHODS, "stan_only")) {
    all_methods[stan_key != "yohai"]
  } else if (identical(ESTIMATION_METHODS, "yohai_only")) {
    all_methods[stan_key == "yohai"]
  } else {
    all_methods[method_id %in% ESTIMATION_METHODS]
  }

  if (nrow(methods) == 0L) {
    stop(
      "No methods selected. Check getOption('estimation_methods'). Available method_id values: ",
      paste(all_methods$method_id, collapse = ", ")
    )
  }

  methods[order(method_order)]
}

METHODS <- build_methods()
# These flags reflect the methods that remain after filtering. They gate
# the MY-BM setup and Stan compilation.
HAS_BM_METHODS <- any(METHODS$stan_key == "yohai")
HAS_STAN_METHODS <- any(METHODS$stan_key != "yohai")
fwrite(METHODS, file.path(CSV_DIR, "method_grid.csv"))
RUN_MANIFEST$METHODS <- METHODS
