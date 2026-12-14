# ------------------------------- METHODS -------------------------------------
# Each row in method_grid.csv defines one estimator. method_id links its
# fit summaries to the published results. method_order sets the fit-grid order.
build_methods <- function(gamma_grid = GAMMA_GRID) {
  # Positive gamma values use the Gaussian density-power divergence target.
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
  
  # The Muler-Yohai bounded-M benchmark routes to the optimizer through
  # stan_key = 'yohai' and contributes point estimates.
  yohai <- data.table(
    method_id    = "Yohai_BM",
    method_group = "Yohai BM",
    method_tex   = "BM",
    stan_key     = "yohai",
    likelihood   = NA_integer_,
    gamma        = NA_real_,
    nu           = NA_real_,
    method_order = 4L
  )
  
  # The ordinary posteriors use Gaussian or unit-variance Student-t
  # innovations. The two Student-t methods fix nu at 5 and 7.
  all_methods <- rbindlist(list(
    data.table(method_id = "EOPE_N",  method_group = "EOPE ($f_\\epsilon$)", method_tex = "$N(0,1)$",
               stan_key = "dpd_t", likelihood = 1L, gamma = NA_real_, nu = NA_real_, method_order = 1L),
    data.table(method_id = "EOPE_t5", method_group = "EOPE ($f_\\epsilon$)", method_tex = "$t(5)$",
               stan_key = "dpd_t", likelihood = 3L, gamma = NA_real_, nu = 5.0, method_order = 2L),
    data.table(method_id = "EOPE_t7", method_group = "EOPE ($f_\\epsilon$)", method_tex = "$t(7)$",
               stan_key = "dpd_t", likelihood = 3L, gamma = NA_real_, nu = 7.0, method_order = 3L),
    yohai,
    edpe
  ), fill = TRUE)[order(method_order)]

  # Select a method group or the requested method IDs before creating tasks.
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
fwrite(METHODS, file.path(CSV_DIR, "method_grid.csv"))
