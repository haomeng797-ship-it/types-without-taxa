# fig_style.R -- the style shared by the three figures (sourced by 07_figures.R and 08_positive_control.R).
# Black and white: groups are told apart by filled and open markers (a filled triangle for a third group), the
# reference range of the twins is a light gray band, a thin black frame replaces the grid, and the only color is one
# red: the line for the data's median count in Figure 1, the points above the band in Figure 2, and the line at .55
# in Figure S1. Text uses the terms of the article and the outcome labels that
# matchednull prints.
FONT <- Sys.getenv("FIG_FONT", "Helvetica"); DPI <- as.integer(Sys.getenv("FIG_DPI", "300"))
ggplot2::update_geom_defaults("text", list(family = FONT))
RED <- "#B2182B"; BAND <- "#DADADA"; BAND_LIGHT <- "#EBEBEB"   # the lighter gray for large areas
th <- ggplot2::theme_bw(base_size = 12, base_family = FONT) +
  ggplot2::theme(panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(colour = "black", linewidth = .35, fill = NA),
        axis.ticks = ggplot2::element_line(colour = "black", linewidth = .3), axis.text = ggplot2::element_text(colour = "black"),
        strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"),
        legend.position = "top", legend.key = ggplot2::element_blank(), legend.margin = ggplot2::margin(0, 0, 0, 0))
lab_up <- "departure from the reference model"
lab_in <- "no detected excess"
outcome <- function(real, lo, hi) {
  if (any(real < lo)) stop("a count below the reference range; add its label before plotting")
  ifelse(real > hi, lab_up, lab_in)
}
