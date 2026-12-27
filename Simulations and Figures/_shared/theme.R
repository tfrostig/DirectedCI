## Canonical paper theme. Sourced from per-figure scripts.

theme_paper <- function(base_size = 14) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(size = 17, face = "bold",
                                                margin = ggplot2::margin(b = 6)),
      plot.subtitle    = ggplot2::element_text(size = 12,
                                                margin = ggplot2::margin(b = 8)),
      plot.margin      = ggplot2::margin(t = 12, r = 18, b = 8, l = 12),
      axis.title       = ggplot2::element_text(size = 14),
      axis.title.x     = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y     = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      axis.text        = ggplot2::element_text(size = 12),
      strip.text       = ggplot2::element_text(size = 12, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey95", color = NA),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "bottom",
      legend.box       = "horizontal",
      legend.title     = ggplot2::element_text(size = 12),
      legend.text      = ggplot2::element_text(size = 12),
      legend.margin    = ggplot2::margin(t = 4)
    )
}

label_panels <- function(plot) {
  table <- ggplot2::ggplotGrob(plot)
  panels <- table$layout[grepl("^panel-", table$layout$name), ]
  panels <- panels[order(panels$t, panels$l), ]
  stopifnot(nrow(panels) > 1, nrow(panels) <= length(LETTERS))
  for (row in rev(unique(panels$t))) {
    table <- gtable::gtable_add_rows(table, grid::unit(13, "pt"), pos = row - 1L)
    for (i in which(panels$t == row)) {
      label <- grid::textGrob(LETTERS[i], x = 0, just = "left",
                              gp = grid::gpar(fontface = "bold", fontsize = 11))
      table <- gtable::gtable_add_grob(table, label, t = row, l = panels$l[i])
    }
  }
  table
}
