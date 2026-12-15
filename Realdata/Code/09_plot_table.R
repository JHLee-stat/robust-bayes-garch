# ------------------------------- TABLES --------------------------------------
# Create the BTC-USD figures and summary tables for Section 4.
# realdata_summary.csv contains all four metrics used in Table 10.
# The LaTeX exports report RMSE, MAE, QLIKE and VaR violation rates.

# Translate stored IDs to the method names used in the manuscript.
method_display_labels <- function(tab) {
  labels <- ifelse(tab$method_id == "EOPE_N", "EOPE", tab$method_id)
  labels <- ifelse(tab$method_id == "Yohai_BM", "MY-BM", labels)
  labels <- ifelse(tab$method_id == "EOPE_t5", "EOPE-t(5)", labels)
  labels <- ifelse(tab$method_id == "EOPE_t7", "EOPE-t(7)", labels)
  labels <- ifelse(
    grepl("^EDPE_g", tab$method_id),
    paste0("EDPE(", sprintf("%.2f", tab$gamma), ")"),
    labels
  )
  labels
}

# Map reporting-grid values to fitted rows. Zero denotes the Gaussian
# EOPE, and positive values select EDPE fits at those gamma values.
summary_for_gammas <- function(gammas) {
  rows <- rbindlist(lapply(gammas, function(g) {
    if (same_gamma(g, 0)) {
      REALDATA_SUMMARY[method_id == "EOPE_N"][1]
    } else {
      REALDATA_SUMMARY[grepl("^EDPE_g", method_id) & same_gamma(gamma, g)][1]
    }
  }), fill = TRUE)
  rows[!is.na(method_id)]
}

# Export the table's selected gamma grid, including QLIKE.
TABLE_SUMMARY <- summary_for_gammas(TABLE_GAMMA_GRID)
fwrite(TABLE_SUMMARY, file.path(CSV_DIR, "realdata_table_values.csv"))

make_realdata_latex_table <- function(tab) {
  if (nrow(tab) == 0L) return(character())

  gamma_labels <- ifelse(tab$method_id == "EOPE_N", "EOPE", sprintf("%.2f", tab$gamma))
  # edpe_cols are the gamma labels spanned by the shared EDPE header.
  edpe_cols <- gamma_labels[tab$method_id != "EOPE_N"]
  align_spec <- paste0("{", paste(rep("c", nrow(tab) + 1L), collapse = ""), "}")

  row_values <- function(var) paste(fmt3(tab[[var]]), collapse = " & ")

  c(
    paste0("\\begin{tabular}", align_spec),
    "\\hline",
    paste0(" & ", gamma_labels[1], " & \\multicolumn{", length(edpe_cols), "}{c}{EDPE, by $\\gamma$} \\\\"),
    paste0(" &  & ", paste(edpe_cols, collapse = " & "), " \\\\"),
    "\\hline",
    paste0("$\\hat\\omega$ & ", row_values("omega"), " \\\\"),
    paste0("$\\hat\\alpha$ & ", row_values("alpha"), " \\\\"),
    paste0("$\\hat\\beta$ & ", row_values("beta"), " \\\\"),
    "\\hline",
    paste0("RMSE & ", row_values("rmse"), " \\\\"),
    paste0("MAE & ", row_values("mae"), " \\\\"),
    paste0("QLIKE & ", row_values("qlike"), " \\\\"),
    "\\hline",
    paste0("VaR violation rate & ", row_values("violation_rate"), " \\\\"),
    "\\hline",
    "\\end{tabular}"
  )
}

writeLines(
  make_realdata_latex_table(TABLE_SUMMARY),
  con = file.path(LATEX_DIR, "realdata_btc_table.tex"),
  useBytes = TRUE
)

# Compare the Gaussian and Student-t EOPEs, MY-BM, and the EDPE at
# SELECTED_GAMMA. Each method contributes the training-sample coefficients
# and the scores from the test-period forecasts.
COMPARISON_SUMMARY <- rbindlist(
  list(
    REALDATA_SUMMARY[method_id == "EOPE_N"][1],
    REALDATA_SUMMARY[method_id %in% c("EOPE_t5", "EOPE_t7")][order(nu)],
    REALDATA_SUMMARY[method_id == "Yohai_BM"],
    REALDATA_SUMMARY[grepl("^EDPE_g", method_id) & same_gamma(gamma, SELECTED_GAMMA)][1]
  ),
  fill = TRUE
)
COMPARISON_SUMMARY <- COMPARISON_SUMMARY[!is.na(method_id)]

make_comparison_latex_table <- function(tab) {
  if (nrow(tab) == 0L) return(character())
  labels <- method_display_labels(tab)
  align_spec <- paste0("{", paste(rep("c", nrow(tab) + 1L), collapse = ""), "}")
  row_values <- function(var) paste(fmt3(tab[[var]]), collapse = " & ")
  c(
    paste0("\\begin{tabular}", align_spec),
    "\\hline",
    paste0(" & ", paste(labels, collapse = " & "), " \\\\"),
    "\\hline",
    paste0("$\\hat\\omega$ & ", row_values("omega"), " \\\\"),
    paste0("$\\hat\\alpha$ & ", row_values("alpha"), " \\\\"),
    paste0("$\\hat\\beta$ & ", row_values("beta"), " \\\\"),
    "\\hline",
    paste0("RMSE & ", row_values("rmse"), " \\\\"),
    paste0("MAE & ", row_values("mae"), " \\\\"),
    paste0("QLIKE & ", row_values("qlike"), " \\\\"),
    paste0("VaR violation rate & ", row_values("violation_rate"), " \\\\"),
    "\\hline",
    "\\end{tabular}"
  )
}

fwrite(COMPARISON_SUMMARY, file.path(CSV_DIR, "realdata_method_comparison.csv"))
writeLines(make_comparison_latex_table(COMPARISON_SUMMARY),
  file.path(LATEX_DIR, "realdata_method_comparison.tex"), useBytes = TRUE)

# ------------------------------- FIGURES -------------------------------------

# Figure 3 (Data.pdf) shows prices and log returns across both periods.
# The dashed line marks the first test date.
data_fig <- file.path(FIGURE_DIR, "Data.png")
data_fig_pdf <- file.path(FIGURE_DIR, "Data.pdf")
outlier_label <- "Extreme returns"
# Plot the returns flagged by the training-based robust z-scores.
outlier_points <- REALDATA_ALL[return_outlier == TRUE]

data_theme <- ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_line(color = "gray88", linewidth = 0.3),
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    legend.position = c(0.98, 0.06),
    legend.justification = c(1, 0),
    legend.background = ggplot2::element_rect(fill = "white", color = "gray80")
  )

price_plot <- ggplot2::ggplot(REALDATA_ALL, ggplot2::aes(x = Date, y = Price)) +
  ggplot2::geom_line(linewidth = 0.85, color = "black") +
  ggplot2::geom_vline(xintercept = TEST_START, linetype = "dashed", color = "gray50") +
  ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  ggplot2::scale_y_continuous(
    labels = function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
  ) +
  ggplot2::labs(x = NULL, y = "Closing price") +
  data_theme +
  ggplot2::theme(legend.position = "none")

return_plot <- ggplot2::ggplot(REALDATA_ALL, ggplot2::aes(x = Date, y = Log_return)) +
  ggplot2::geom_line(linewidth = 0.80, color = "gray35") +
  ggplot2::geom_vline(xintercept = TEST_START, linetype = "dashed", color = "gray50") +
  ggplot2::geom_point(
    data = outlier_points,
    ggplot2::aes(color = outlier_label),
    size = 1.8
  ) +
  ggplot2::scale_color_manual(values = stats::setNames("red", outlier_label), name = NULL) +
  ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  ggplot2::labs(x = NULL, y = "Log return (%)") +
  data_theme

draw_data_figure <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(
      nrow = 1, ncol = 2,
      widths = grid::unit(c(1, 1), "null")
    )
  ))
  print(price_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(return_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid::popViewport()
}

png(filename = data_fig, width = 1800, height = 600, res = 150)
draw_data_figure()
dev.off()
grDevices::pdf(file = data_fig_pdf, width = 9.0, height = 3.5, useDingbats = FALSE)
draw_data_figure()
dev.off()

# Figure 4 (MSE_MAE_p.pdf) shows RMSE, MAE, QLIKE and VaR violation rates
# for the Gaussian EOPE and the EDPE grid.
metric_fig <- file.path(FIGURE_DIR, "MSE_MAE_p.png")
metric_fig_pdf <- file.path(FIGURE_DIR, "MSE_MAE_p.pdf")
plot_summary_all <- summary_for_gammas(PLOT_GAMMA_GRID)
# plot_gamma puts the Gaussian EOPE at zero in Figure 4. The stored
# gamma column holds the DPD tuning values.
plot_summary_all[, plot_gamma := ifelse(method_id == "EOPE_N", 0, gamma)]
# Use rows with finite RMSE, MAE and violation rates. Each panel checks
# finite values for its own metric, including QLIKE.
plot_summary <- plot_summary_all[
  is.finite(mae) & is.finite(rmse) & is.finite(violation_rate)
][order(plot_gamma)]
missing_plot_summary <- plot_summary_all[
  !is.finite(mae) | !is.finite(rmse) | !is.finite(violation_rate)
]
if (nrow(missing_plot_summary) > 0L) {
  warning("Omitting incomplete method(s) from MSE_MAE_p.png: ",
          paste(missing_plot_summary$method_id, collapse = ", "))
}

if (nrow(plot_summary) > 0L) {
  x_lim <- range(plot_summary$plot_gamma, finite = TRUE)
  if (diff(x_lim) == 0) x_lim <- x_lim + c(-0.025, 0.025)
  gamma_breaks <- if (min(x_lim) <= 0 && max(x_lim) >= 1) {
    c(0, 0.1, 0.3, 0.5, 0.7, 1.0)
  } else {
    sort(unique(plot_summary$plot_gamma))
  }

  expand_metric_limits <- function(x, frac = 0.08) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NULL)
    rng <- range(x)
    span <- diff(rng)
    if (span <= 0) span <- max(1, abs(rng[1])) * frac
    rng + c(-1, 1) * span * frac
  }

  metric_theme <- ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "gray88", linewidth = 0.3),
      axis.ticks = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )

  make_metric_plot <- function(y, y_label, y_lim = NULL, y_breaks = NULL,
                               add_nominal = FALSE, fixed_digits = NULL) {
    dat <- data.table(plot_gamma = plot_summary$plot_gamma, value = y)
    dat <- dat[is.finite(value)]
    edpe_dat <- dat[plot_gamma > 0]
    p <- ggplot2::ggplot(dat, ggplot2::aes(x = plot_gamma, y = value))
    # Connect the positive-gamma EDPE results. The point at zero marks the
    # Gaussian EOPE benchmark.
    if (nrow(edpe_dat) >= 2L) {
      p <- p + ggplot2::geom_line(data = edpe_dat, linewidth = 0.65,
                                  linetype = "dotted", color = "black")
    }
    p <- p + ggplot2::geom_point(size = 1.9, color = "black") +
      ggplot2::scale_x_continuous(
        limits = x_lim, breaks = gamma_breaks,
        labels = function(x) vapply(x, function(v) format(v, trim = TRUE,
                                                        scientific = FALSE), "")
      ) +
      ggplot2::labs(x = expression(gamma), y = y_label) + metric_theme
    if (!is.null(fixed_digits)) {
      p <- p + ggplot2::scale_y_continuous(
        breaks = if (is.null(y_breaks)) ggplot2::waiver() else y_breaks,
        labels = function(x) sprintf(paste0("%.", fixed_digits, "f"), x)
      )
    } else if (!is.null(y_breaks)) {
      p <- p + ggplot2::scale_y_continuous(breaks = y_breaks)
    }
    if (!is.null(y_lim)) p <- p + ggplot2::coord_cartesian(ylim = y_lim)
    # The dashed line marks the nominal VaR violation probability.
    if (isTRUE(add_nominal)) {
      p <- p + ggplot2::geom_hline(yintercept = VAR_PROB, linetype = "dashed",
                                   linewidth = 0.45, color = "gray50")
    }
    if (!nrow(dat)) p <- p + ggplot2::annotate("text", x = mean(x_lim), y = 0,
                                              label = "No finite values")
    p
  }

  violation_upper <- max(c(VAR_PROB, plot_summary$violation_rate), na.rm = TRUE) +
    1 / max(1L, nrow(TEST_DATA))
  violation_upper <- max(0.085, ceiling(violation_upper / 0.02) * 0.02)
  violation_breaks <- seq(0, violation_upper, by = 0.02)
  rmse_plot <- make_metric_plot(plot_summary$rmse, "RMSE",
    y_lim = expand_metric_limits(plot_summary$rmse))
  mae_plot <- make_metric_plot(plot_summary$mae, "MAE",
    y_lim = expand_metric_limits(plot_summary$mae))
  qlike_plot <- make_metric_plot(plot_summary$qlike, "QLIKE",
    y_lim = expand_metric_limits(plot_summary$qlike), fixed_digits = 2L)
  violation_plot <- make_metric_plot(plot_summary$violation_rate, "VaR violation rate",
    y_lim = c(0, violation_upper), y_breaks = violation_breaks,
    add_nominal = TRUE, fixed_digits = 2L)

  draw_metric_figure <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
    print(rmse_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(mae_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
    print(qlike_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
    print(violation_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
    grid::popViewport()
  }

  png(filename = metric_fig, width = 1800, height = 1250, res = 180)
  draw_metric_figure()
  dev.off()
  grDevices::cairo_pdf(file = metric_fig_pdf, width = 9, height = 6.25)
  draw_metric_figure()
  dev.off()
} else if (nrow(plot_summary_all) > 0L) {
  warning("Skipping MSE_MAE_p.png because no completed forecast metrics are available.")
}

# Figure 5 (result_realdata.pdf) overlays test returns and 95% VaR forecasts
# from the Gaussian and t(7) EOPEs, MY-BM and the EDPE at SELECTED_GAMMA.
var_plot_paths <- FORECAST_PATHS[
  method_id %in% c("EOPE_N", "EOPE_t7", "Yohai_BM") |
    (grepl("^EDPE_g", method_id) & same_gamma(gamma, SELECTED_GAMMA))
]

if (nrow(var_plot_paths) > 0L) {
  result_fig <- file.path(FIGURE_DIR, "result_realdata.png")
  result_fig_pdf <- file.path(FIGURE_DIR, "result_realdata.pdf")
  selected_edpe_label <- paste0("EDPE(", sprintf("%.2f", SELECTED_GAMMA), ")")
  var_plot_paths <- copy(var_plot_paths)
  var_plot_paths[, date := as.Date(date)]
  var_plot_paths[, method_label := fifelse(
    method_id == "EOPE_N", "Gaussian",
    fifelse(method_id == "EOPE_t7", "t(7)",
      fifelse(method_id == "Yohai_BM", "MY-BM", selected_edpe_label))
  )]
  method_levels <- c("Gaussian", "t(7)", selected_edpe_label, "MY-BM")
  var_plot_paths[, method_label := factor(method_label, levels = method_levels)]

  if (!any(grepl("^EDPE_g", var_plot_paths$method_id) &
           same_gamma(var_plot_paths$gamma, SELECTED_GAMMA))) {
    warning("Skipping EDPE VaR curve because selected_gamma is not available in FORECAST_PATHS.")
  }

  # Overlay the realized test returns on the same return scale as the VaR.
  return_plot <- data.table(date = as.Date(TEST_DATA$Date),
                            realized_return = as.numeric(TEST_DATA$Log_return))
  y_range <- range(c(return_plot$realized_return, var_plot_paths$var_05), na.rm = TRUE)
  y_span <- diff(y_range)
  if (!is.finite(y_span) || y_span <= 0) y_span <- max(1, abs(y_range[1]))
  y_range <- y_range + c(-0.04, 0.04) * y_span
  result_colors <- c("Log return" = "gray35", "Gaussian" = "#D55E00",
                     "t(7)" = "#009E73")
  result_colors <- c(result_colors, stats::setNames("#1F77B4", selected_edpe_label),
                    "MY-BM" = "#9467BD")
  legend_order <- c("Log return", method_levels)
  legend_order <- legend_order[legend_order %in%
    c("Log return", as.character(unique(var_plot_paths$method_label)))]

  result_plot <- ggplot2::ggplot() +
    ggplot2::geom_line(data = var_plot_paths,
      ggplot2::aes(x = date, y = var_05, color = method_label),
      linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_line(data = return_plot,
      ggplot2::aes(x = date, y = realized_return, color = "Log return"),
      linewidth = 0.55) +
    ggplot2::geom_point(data = return_plot,
      ggplot2::aes(x = date, y = realized_return, color = "Log return"), size = 0.6) +
    ggplot2::scale_color_manual(values = result_colors, breaks = legend_order, name = NULL) +
    ggplot2::scale_x_date(date_breaks = "1 month",
      labels = function(x) month.abb[as.integer(format(x, "%m"))]) +
    ggplot2::coord_cartesian(ylim = y_range) +
    ggplot2::labs(x = NULL, y = "Log return (%)") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1, byrow = TRUE)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "gray88", linewidth = 0.3),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "bottom", legend.justification = "center",
      legend.background = ggplot2::element_blank(),
      legend.key.width = grid::unit(1.2, "lines"),
      legend.spacing.x = grid::unit(0.15, "cm"),
      plot.margin = ggplot2::margin(8, 10, 3, 8)
    )

  png(filename = result_fig, width = 1800, height = 850, res = 180)
  print(result_plot)
  dev.off()
  grDevices::pdf(file = result_fig_pdf, width = 9, height = 4.25, useDingbats = FALSE)
  print(result_plot)
  dev.off()
}

message("Real-data summary written to: ", file.path(CSV_DIR, "realdata_summary.csv"))
message("Real-data figures written to: ", FIGURE_DIR)
