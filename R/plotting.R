plot_tto_curve <- function(data,
                           group_col,
                           output_file = NULL,
                           legend_title = "TTO median (IQR)",
                           palette = NULL) {
  ensure_packages(c("survival", "survminer", "ggplot2"))
  require_columns(data, c("TTO", group_col), "data")

  data <- data[!is.na(data$TTO) & !is.na(data[[group_col]]), , drop = FALSE]
  data$Status <- 1
  data[[group_col]] <- factor(data[[group_col]])

  fit <- survival::survfit(stats::as.formula(paste0("survival::Surv(TTO, Status) ~ ", group_col)), data = data)

  if (is.null(palette)) {
    palette <- grDevices::colorRampPalette(c("#B30D0D", "#1F4E79", "#DF9F12"))(
      length(levels(data[[group_col]]))
    )
  }

  summary_table <- summarize_tto(data, group_col)
  legend_labs <- paste0(
    summary_table$group,
    " ",
    round(summary_table$median, 1),
    " [",
    round(summary_table$q1, 1),
    "-",
    round(summary_table$q3, 1),
    "]"
  )

  p <- survminer::ggsurvplot(
    fit,
    conf.int = FALSE,
    risk.table = TRUE,
    risk.table.col = "strata",
    palette = palette,
    fun = "event",
    legend.title = legend_title,
    legend.labs = legend_labs,
    risk.table.y.text.col = TRUE,
    risk.table.y.text = FALSE,
    ggtheme = ggplot2::theme_bw(base_size = 14),
    censor.shape = 124,
    linetype = rep("solid", length(levels(data[[group_col]]))),
    size = 1.05
  )

  p$plot <- p$plot +
    ggplot2::labs(x = "Time (days)", y = "Cumulative incidence") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.28),
      panel.grid.minor = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.8)
    )

  if (!is.null(output_file)) {
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    grDevices::pdf(output_file, width = 7.2, height = 6.2)
    print(p)
    grDevices::dev.off()
  }

  p
}

