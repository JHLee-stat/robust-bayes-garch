# ----------------------------- TABLES AND FIGURES ----------------------------
# Export the Section 3 summaries as LaTeX tables and tsRMSE figures.
# Translate internal parameter, scenario and method IDs to manuscript labels.
SCENARIO_LABELS <- c(normal_clean = "$N(0,1)$", normal_contam01 = "Contam. (1\\%)",
                     normal_contam05 = "Contam. (5\\%)", heavy_t5 = "Std. $t(5)$", heavy_t7 = "Std. $t(7)$")
METHOD_LABELS <- c(EOPE_N = "$N(0,1)$", EOPE_t5 = "$t(5)$", EOPE_t7 = "$t(7)$", Yohai_BM = "MY-BM",
                   setNames(sprintf("$%.2f$", PAPER_GAMMAS), sprintf("EDPE_g%.2f", PAPER_GAMMAS)))
PARAMETER_LABELS <- setNames(sprintf("$\\%s$", PARAMETERS), PARAMETERS)

# Display estimates and MCSEs to three decimals, with dashes for missing values.
format_estimate <- function(estimate, mcse) {
  value <- ifelse(is.finite(estimate), sprintf("%.3f", estimate), "--")
  uncertainty <- ifelse(is.finite(mcse), sprintf("[%0.3f]", mcse), "[--]")
  paste0("\\makecell{", value, " \\\\[-1pt] {\\scriptsize ", uncertainty, "}}")
}

latex_row <- function(cells) paste0(paste(cells, collapse = " & "), " \\\\")

# Write one numbered LaTeX table fragment with a common layout.
write_simulation_table <- function(number, caption, headings, rows, note = NULL, colsep = 4L,
                                   group_heading = NULL) {
  label <- paste0("tab:simulation_", number)
  lines <- c("\\begin{table}[!t]", "\\centering", "\\footnotesize",
             sprintf("\\setlength{\\tabcolsep}{%dpt}", colsep),
             paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
             paste0("\\begin{tabular}{l", strrep("c", length(headings) - 1L), "}"),
             "\\toprule", group_heading, latex_row(headings), "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
  if (length(note)) lines <- c(lines, "\\par\\smallskip", note)
  file <- file.path(LATEX_DIR, sprintf("table_%02d.tex", number))
  writeLines(c(lines, "\\end{table}"), file)
}

# Match the requested column order. Display failure counts for methods with
# failed fits in the corresponding design cell.
point_cells <- function(summary, methods, metric) {
  rows <- summary[match(methods, summary$method_id)]
  mcse <- if (metric == "tsRMSE") "tsRMSE_MCSE" else paste0("mcse_", metric)
  cells <- format_estimate(rows[[metric]], rows[[mcse]])
  failed <- !is.na(rows$n_failed) & rows$n_failed > 0L
  cells[failed] <- sprintf("Fail: %d/%d", rows$n_failed[failed], rows$n_selected[failed])
  cells
}

# Tables 1-3 show parameter means and tsRMSEs. Tables 4-5 compare tsRMSEs
# across innovation scenarios.
write_point_tables <- function(summary) {
  small_gamma_methods <- grep("^EDPE_", TABLE_METHODS, value = TRUE)
  clean_methods <- c("EOPE_N", small_gamma_methods)
  metrics <- c(paste0("mean_", PARAMETERS), "tsRMSE")
  row_labels <- c(PARAMETER_LABELS, "tsRMSE")
  clean <- summary[scenario_id == "normal_clean"]
  contamination <- summary[scenario_id == "normal_contam01"]
  theta_labels <- setNames(sprintf("$\\theta_%d$", seq_along(PAPER_THETAS)), names(PAPER_THETAS))

  rows <- unlist(lapply(PAPER_N, function(sample_size) {
    left <- clean[theta_id == "theta1" & n == sample_size]
    right <- clean[theta_id == "theta2" & n == sample_size]
    vapply(seq_along(metrics), function(j) {
      latex_row(c(if (j == 1L) sample_size else "", row_labels[j],
                  point_cells(left, clean_methods, metrics[j]), point_cells(right, clean_methods, metrics[j])))
    }, character(1L))
  }), use.names = FALSE)
  theta_header <- paste("& & \\multicolumn{6}{c}{$\\theta_1$} &",
                        "\\multicolumn{6}{c}{$\\theta_2$} \\\\")
  write_simulation_table(1L, "Gaussian innovations. Sample means and tsRMSEs with MCSEs in brackets.",
                         c("$n$", "", rep(METHOD_LABELS[clean_methods], 2L)), rows,
                         colsep = 2L, group_heading = theta_header)

  for (i in seq_along(PAPER_THETAS)) {
    setting <- names(PAPER_THETAS)[i]
    rows <- unlist(lapply(PAPER_N, function(sample_size) {
      cell <- contamination[theta_id == setting & n == sample_size]
      vapply(seq_along(metrics), function(j) {
        latex_row(c(if (j == 1L) sample_size else "", row_labels[j],
                    point_cells(cell, TABLE_METHODS, metrics[j])))
      }, character(1L))
    }), use.names = FALSE)
    write_simulation_table(i + 1L,
                           sprintf("Sample means and tsRMSEs under 1\\%% contamination for %s.", theta_labels[setting]),
                           c("$n$", "", METHOD_LABELS[TABLE_METHODS]), rows)

    scenarios <- PAPER_CELLS[theta_id == setting, scenario_id]
    rows <- unlist(lapply(PAPER_N, function(sample_size) {
      vapply(seq_along(scenarios), function(j) {
        scenario <- scenarios[j]
        cell <- summary[theta_id == setting & scenario_id == scenario & n == sample_size]
        latex_row(c(if (j == 1L) sample_size else "", SCENARIO_LABELS[scenario],
                    point_cells(cell, TABLE_METHODS, "tsRMSE")))
      }, character(1L))
    }), use.names = FALSE)
    write_simulation_table(i + 3L, sprintf("tsRMSEs across innovation distributions for %s.", theta_labels[setting]),
                           c("$n$", "Innovation", METHOD_LABELS[TABLE_METHODS]), rows)
  }
}

# Table 7 places the mean interval length under the corresponding coverage.
write_coverage_table <- function(summary) {
  methods <- c(COVERAGE_METHODS, "Adjusted_DPD")
  scenarios <- c("normal_clean", "normal_contam01", "normal_contam05")
  contamination <- setNames(c("0\\%", "1\\%", "5\\%"), scenarios)
  cells <- PAPER_CELLS[scenario_id %in% scenarios]
  rows <- unlist(lapply(seq_len(nrow(cells)), function(i) {
    setting <- cells$theta_id[i]
    scenario <- cells$scenario_id[i]
    vapply(PARAMETERS, function(par) {
      cell <- summary[theta_id == setting & scenario_id == scenario & parameter == par]
      cell <- cell[match(methods, cell$method_id)]
      intervals <- sprintf("\\makecell{%.3f [%.3f] \\\\[-1pt] (%.3f [%.3f])}",
                           cell$coverage, cell$coverage_MCSE, cell$mean_length, cell$length_MCSE)
      show_cell <- par == PARAMETERS[1L]
      latex_row(c(if (show_cell) sprintf("$\\theta_%d$", match(setting, names(PAPER_THETAS))) else "",
                  if (show_cell) contamination[scenario] else "", PARAMETER_LABELS[par], intervals))
    }, character(1L))
  }), use.names = FALSE)
  write_simulation_table(7L,
                         "Empirical coverages and mean interval lengths in parentheses at $n=2000$ and $\\gamma=0.20$.",
                         c("$\\theta_0$", "Contam.", "", "Gaussian", "DPD", "$t(5)$", "$t(7)$", "Adjusted DPD"), rows,
                         note = "MCSEs are in brackets.")
}

# Table 6 reports covariance diagonals and limiting coverages.
write_population_table <- function(summary) {
  rows <- vapply(seq_len(nrow(summary)), function(i) {
    r <- summary[i]
    theta_index <- match(r$theta_id, names(PAPER_THETAS))
    latex_row(c(if (r$parameter == PARAMETERS[1L]) sprintf("$\\theta_%d$", theta_index) else "",
                PARAMETER_LABELS[r$parameter], sprintf("%.3f", c(r$Vp_jj, r$Vf_jj, r$sqrt_ratio, r$coverage))))
  }, character(1L))
  write_simulation_table(6L, "Gaussian population covariances and limiting DPD coverages at $\\gamma=0.20$.",
                         c("$\\theta_0$", "", "$(V_{P,\\gamma})_{jj}$", "$(V_{F,\\gamma})_{jj}$",
                           "$\\sqrt{(V_{P,\\gamma})_{jj}/(V_{F,\\gamma})_{jj}}$", "Limiting coverage"), rows)
}

# Tables 8-9 show one group of forecast measures per scenario. Display QLIKE
# and its MCSE on the paper's 100-fold scale.
write_forecast_tables <- function(summary) {
  for (i in seq_along(PAPER_THETAS)) {
    setting <- names(PAPER_THETAS)[i]
    rows <- unlist(lapply(PAPER_CELLS[theta_id == setting, scenario_id], function(scenario) {
      cell <- summary[theta_id == setting & scenario_id == scenario]
      cell <- cell[match(TABLE_METHODS, cell$method_id)]
      vapply(c("MAE", "RMSE", "QLIKE"), function(metric) {
        multiplier <- if (metric == "QLIKE") 100 else 1
        values <- format_estimate(multiplier * cell[[metric]], multiplier * cell[[paste0(metric, "_MCSE")]])
        failed <- cell$n_failed > 0L
        values[failed] <- sprintf("Fail: %d/%d", cell$n_failed[failed], cell$R_selected[failed])
        latex_row(c(if (metric == "MAE") SCENARIO_LABELS[scenario] else "", metric, values))
      }, character(1L))
    }), use.names = FALSE)
    write_simulation_table(i + 7L,
                           sprintf("One-step-ahead conditional variance forecasting errors for $\\theta_%d$.", i),
                           c("Innovation", "Measure", METHOD_LABELS[TABLE_METHODS]), rows,
                           note = "QLIKE values and their MCSEs are multiplied by 100.")
  }
}

# Figures 1-2 plot one curve per sample size. The point at gamma = 0 is the
# Gaussian EOPE, and positive gamma values give the EDPEs.
draw_tsrmse_figure <- function(summary, scenario, y_tick_step) {
  layout(matrix(c(1, 2, 3, 3), ncol = 2L, byrow = TRUE), heights = c(2.60, 0.45))
  # Match the manuscript styles in increasing sample-size order.
  colors <- c("#1F77B4", "#D55E00", "#009E73", "#9467BD")
  symbols <- c(16, 15, 17, 18)
  line_types <- c("dotted", "dotted", "dotted", "solid")
  x_ticks <- c(0, 0.1, 0.3, 0.5, 0.75, 1)
  gamma <- c(0, PAPER_GAMMAS)
  for (i in seq_along(PAPER_THETAS)) {
    setting <- names(PAPER_THETAS)[i]
    rows <- summary[theta_id == setting & scenario_id == scenario & method_id %in% CURVE_METHODS]
    theta <- paste(PAPER_THETAS[[i]], collapse = ",")

    # The TeX panels pad the range of their coordinates by 8% on each end.
    y_range <- range(round(rows$tsRMSE, 3L), finite = TRUE)
    y_limits <- y_range + c(-0.08, 0.08) * diff(y_range)
    step <- y_tick_step[i]
    y_ticks <- seq.int(floor(y_limits[1L] / step), ceiling(y_limits[2L] / step)) * step
    y_ticks <- y_ticks[y_ticks >= y_limits[1L] & y_ticks <= y_limits[2L]]

    par(mai = c(0.43, 0.47, 0.36, 0.12), mgp = c(1.65, 0.35, 0), family = "sans", cex = 1)
    plot(NA_real_, NA_real_, xlim = c(-0.03, 1.03), ylim = y_limits,
         xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
    abline(v = x_ticks, h = y_ticks, col = "gray90", lwd = 0.4)
    axis(1L, at = x_ticks, labels = c("0", "0.1", "0.3", "0.5", "0.75", "1.0"),
         tick = FALSE, cex.axis = 0.65)
    axis(2L, at = y_ticks, labels = sprintf("%.1f", y_ticks), tick = FALSE, las = 1L, cex.axis = 0.75)
    box(lwd = 0.67)
    title(main = bquote(theta[.(i)] == .(paste0("(", theta, ")"))), font.main = 1L, cex.main = 0.9)
    title(xlab = expression(gamma), cex.lab = 0.9)
    title(ylab = "tsRMSE", family = "serif", cex.lab = 0.9)
    for (j in seq_along(PAPER_N)) {
      group <- rows[n == PAPER_N[j]]
      y <- group$tsRMSE[match(CURVE_METHODS, group$method_id)]
      points(0, y[1L], pch = symbols[j], col = colors[j], cex = 0.55)
      lines(gamma[-1L], y[-1L], type = "o", pch = symbols[j], col = colors[j],
            lty = line_types[j], lwd = 1.05, cex = 0.55)
    }
  }
  par(mar = rep(0, 4L), family = "sans", cex = 1)
  plot.new()
  labels <- as.expression(lapply(PAPER_N, function(size) bquote(n == .(size))))
  legend("center", legend = labels, col = colors, pch = symbols, lty = line_types,
         lwd = 1.05, pt.cex = 0.55, cex = 0.9, horiz = TRUE, bty = "n")
}

# Draw the same two panels on a vector PDF and a 300 dpi PNG.
write_tsrmse_figure <- function(summary, scenario, stem, y_tick_step) {
  width <- 6.7
  height <- 3.05
  pdf_path <- file.path(FIGURE_DIR, paste0(stem, ".pdf"))
  png_path <- file.path(FIGURE_DIR, paste0(stem, ".png"))
  use_cairo <- capabilities("cairo")

  if (use_cairo) {
    grDevices::cairo_pdf(pdf_path, width = width, height = height, pointsize = 10)
  } else {
    grDevices::pdf(pdf_path, width = width, height = height, pointsize = 10, useDingbats = FALSE)
  }
  tryCatch(draw_tsrmse_figure(summary, scenario, y_tick_step), finally = grDevices::dev.off())

  png_type <- if (use_cairo) "cairo" else getOption("bitmapType")
  grDevices::png(png_path, width = width, height = height, units = "in", res = 300,
                 pointsize = 10, type = png_type)
  tryCatch(draw_tsrmse_figure(summary, scenario, y_tick_step), finally = grDevices::dev.off())
}

write_tsrmse_figures <- function(summary) {
  write_tsrmse_figure(summary, "normal_clean", "figure_1_tsrmse_clean", y_tick_step = c(0.2, 0.4))
  write_tsrmse_figure(summary, "normal_contam01", "figure_2_tsrmse_contam01", y_tick_step = c(0.3, 0.4))
}
