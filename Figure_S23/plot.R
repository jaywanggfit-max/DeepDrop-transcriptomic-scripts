# Regenerate the editable S23 volcano plots from the classified source tables.
# Run from any directory with Rscript plot.R. Optional: --preview for a PNG.
library(ggplot2)
library(patchwork)
library(grid)

file_arg <- grep("^--file=", commandArgs(), value = TRUE)
base_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
source(file.path(base_dir, "position_labels.R"))
out_dir <- file.path(base_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_data <- function(name, directory = "data") {
  read.csv(file.path(base_dir, directory, name), check.names = FALSE,
           fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
}

points <- read_data("volcano_points.csv")
labels <- read_data("selected_labels.csv")
modules <- read_data("module_assignments.csv")
reference_points <- read_data("volcano_statistics.csv", "inputs")
reference_anchors <- read_data("selected_label_positions.csv", "inputs")

panel_ids <- c(D55_vs_B55 = "a", D55_vs_D0 = "b", B55_vs_B0 = "c")
comparisons <- c(D55_vs_B55 = "55 MPa droplet vs 55 MPa bulk",
                 D55_vs_D0 = "55 MPa droplet vs 0.1 MPa droplet",
                 B55_vs_B0 = "55 MPa bulk vs 0.1 MPa bulk")
strains <- c("Halomonas", "Psychrobacter", "Aequorivita", "Sphingopyxis")
fills <- c("Proteostasis" = "#CF5659", "Membrane maintenance" = "#D1A64D",
           "ROS removal" = "#4CA9A2", "Flagellar assembly" = "#9165A6",
           "Osmoregulation" = "#763D14", "Aerobic respiration" = "#377EB8",
           "Other" = "#BFBFBF")
inks <- c("Proteostasis" = "#963B3D", "Membrane maintenance" = "#80601F",
          "ROS removal" = "#246C68", "Flagellar assembly" = "#634276",
          "Osmoregulation" = "#63310E", "Aerobic respiration" = "#205B8B")

point_key <- function(x) paste(x$strain, x$contrast, x$orthofinder_orthogroup, sep = "|", recycle0 = TRUE)
check <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}
rows <- match(point_key(labels), point_key(points))
original_rows <- match(point_key(points), point_key(reference_points))
check(!anyDuplicated(point_key(points)) && !anyDuplicated(point_key(labels)) &&
        !anyDuplicated(point_key(reference_points)), "Duplicate OG record in a strain and contrast.")
check(!anyNA(rows) && !anyNA(original_rows), "A label or plotted OG has no matching source record.")
check(nrow(points) == nrow(reference_points), "The figure must include every source OG record.")
check(all(points$strain %in% strains) && all(points$contrast %in% names(panel_ids)),
      "Unknown strain or contrast in the plot data.")
check(all(points$panel == panel_ids[points$contrast]) && all(labels$panel == panel_ids[labels$contrast]),
      "Panel letter conflicts with the contrast.")
check(all(points$module_for_plot %in% names(fills)) && all(labels$module_for_plot == points$module_for_plot[rows]),
      "An OG was assigned an unsupported display category or its label has a different category.")
check(all(labels$module_for_plot %in% names(inks)), "Only the six coloured modules may carry text labels.")
check(all(points$FDR > 0 & points$FDR <= 1) &&
        all(is.finite(points$logFC)) && all(is.finite(points$minus_log10_FDR)),
      "Plotted OGs require finite coordinates and FDR values in (0, 1].")
by_og <- match(points$orthofinder_orthogroup, modules$orthofinder_orthogroup)
check(!anyDuplicated(modules$orthofinder_orthogroup) && !anyNA(by_og),
      "Each plotted OG requires one functional assignment.")
is_de <- points$FDR < .05 & abs(points$logFC) > 1
expected_module <- ifelse(is_de, modules$s23_functional_category[by_og], "Other")
check(all(points$module_for_plot == expected_module),
      "A plotted colour differs from the functional assignment and differential-expression thresholds.")
check(all(points$logFC == reference_points$logFC[original_rows]) &&
        all(points$FDR == reference_points$FDR[original_rows]) &&
        all(labels$logFC == points$logFC[rows]) && all(labels$FDR == points$FDR[rows]),
      "Plotted statistics differ from the original values.")
check(isTRUE(all.equal(as.numeric(points$minus_log10_FDR), -log10(as.numeric(points$FDR)), tolerance = 1e-12)),
      "The vertical coordinates differ from -log10(FDR).")
check(!anyNA(labels$label) && all(nzchar(labels$label)) &&
        all(is.finite(labels$label_x)) && all(is.finite(labels$label_y)), "Incomplete label or anchor.")

# Measure the labels inside the actual panel viewport, in physical units.
# Each leader ends at the edge of its text with a small transparent gap.
makeContent.s23_leaders <- function(x) {
  d <- x$labels
  x_range <- x$limits$xlim
  y_range <- x$limits$ylim
  panel_w <- convertWidth(unit(1, "npc"), "bigpts", valueOnly = TRUE)
  panel_h <- convertHeight(unit(1, "npc"), "bigpts", valueOnly = TRUE)
  sx <- (d$logFC - x_range[1]) / diff(x_range) * panel_w
  sy <- (d$minus_log10_FDR - y_range[1]) / diff(y_range) * panel_h
  tx <- (d$label_x - x_range[1]) / diff(x_range) * panel_w
  ty <- (d$label_y - y_range[1]) / diff(y_range) * panel_h

  font_size <- 2.05 * 72.27 / 25.4
  font <- gpar(fontfamily = "Helvetica", fontsize = font_size, lineheight = .92)
  cap_height <- convertHeight(grobHeight(textGrob("M", gp = font)), "bigpts", valueOnly = TRUE)
  dims <- vapply(d$label, function(label) {
    word <- textGrob(label, gp = font)
    c(convertWidth(grobWidth(word), "bigpts", valueOnly = TRUE),
      convertHeight(grobHeight(word), "bigpts", valueOnly = TRUE))
  }, numeric(2))
  dx <- sx - tx
  dy <- sy - ty
  # A centred grid label uses the capital height to set its baseline.
  # Allow room for both the ascenders and descenders in these gene names.
  above <- .80 * font_size - cap_height / 2
  below <- .23 * font_size + cap_height / 2
  vertical_edge <- ifelse(dy > 0, above, below) + (dims[2, ] - cap_height) / 2
  fraction <- pmin(1, (dims[1, ] / 2 + .8) / abs(dx),
                      (vertical_edge + .8) / abs(dy))
  lines <- segmentsGrob(unit(sx, "bigpts"), unit(sy, "bigpts"),
                        unit(tx + fraction * dx, "bigpts"), unit(ty + fraction * dy, "bigpts"),
                        gp = gpar(col = scales::alpha(inks[d$module_for_plot], .85),
                                  lwd = .20 * 72.27 / 25.4, lineend = "butt"))
  setChildren(x, gList(lines))
}

make_panel <- function(contrast_id, strain_id) {
  d <- points[points$contrast == contrast_id & points$strain == strain_id, ]
  l <- labels[labels$contrast == contrast_id & labels$strain == strain_id, ]
  # Full source statistics and original label positions determine the axes only.
  # Draw all points, with transferred labels restricted to the coloured modules.
  ref <- reference_points[reference_points$contrast == contrast_id & reference_points$strain == strain_id, ]
  anchors <- reference_anchors[reference_anchors$contrast == contrast_id & reference_anchors$strain == strain_id, ]
  check(nrow(ref) > 0L, paste("Missing axis reference for", contrast_id, strain_id))
  limits <- s23_axis_limits(ref, anchors)
  ymax <- limits$ymax
  xlim <- limits$xlim
  ggplot(d, aes(logFC, minus_log10_FDR)) +
    geom_point(data = d[d$module_for_plot == "Other", ], shape = 21, fill = fills["Other"],
               colour = "grey68", size = .46, stroke = .08, alpha = .68) +
    geom_point(data = d[d$module_for_plot != "Other", ], aes(fill = module_for_plot),
               shape = 21, colour = "grey52", stroke = .08, size = .92, alpha = .84) +
    geom_vline(xintercept = c(-1, 1), colour = "grey54", linewidth = .18, linetype = "dashed") +
    geom_hline(yintercept = -log10(.05), colour = "grey54", linewidth = .18, linetype = "dashed") +
    annotation_custom(gTree(labels = l, limits = limits, cl = "s23_leaders")) +
    geom_point(data = l, aes(fill = module_for_plot), shape = 21, size = 1.23,
               stroke = .20, colour = "grey34") +
    geom_text(data = l, aes(label_x, label_y, label = label, colour = module_for_plot),
              family = "Helvetica", size = 2.05, lineheight = .92) +
    scale_fill_manual(values = fills, limits = names(fills)) +
    scale_colour_manual(values = inks, limits = names(inks)) +
    scale_x_continuous(limits = xlim, expand = c(0, 0), n.breaks = 4) +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(.015, 0)), n.breaks = 4) +
    labs(x = expression(log[2]*"FC"), y = expression(-log[10]*"(FDR)"), title = strain_id) +
    theme_classic(base_size = 6.7, base_family = "Helvetica") +
    theme(legend.position = "none", plot.title = element_text(face = "italic", hjust = .5, size = 7.1,
                                                               margin = margin(b = 1.6)),
          axis.line = element_line(colour = "grey32", linewidth = .22),
          axis.ticks = element_line(colour = "grey36", linewidth = .20),
          axis.ticks.length = unit(1.0, "mm"), axis.text = element_text(colour = "grey20", size = 6),
          axis.title = element_text(size = 6.4, colour = "grey15"),
          axis.title.x = element_text(margin = margin(t = 1.2)),
          axis.title.y = element_text(margin = margin(r = 1.3)),
          plot.margin = margin(0, 3.5, 1.0, 1.5))
}

plot_rows <- lapply(names(panel_ids), function(con) {
  panels <- lapply(strains, function(st) make_panel(con, st))
  wrap_plots(panels, nrow = 1)
})

draw_legend <- function() {
  lab <- names(fills)[names(fills) %in% points$module_for_plot]
  if (!length(lab)) return(invisible(NULL))
  gp <- gpar(fontfamily = "Helvetica", fontsize = 6, col = "grey15")
  widths <- vapply(lab, function(s) {
    convertWidth(grobWidth(textGrob(s, gp = gp)), "mm", valueOnly = TRUE)
  }, numeric(1))
  gap <- 4
  marker_to_text <- 2.1
  used <- sum(widths + marker_to_text) + gap * (length(lab) - 1)
  x <- (convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE) - used) / 2
  for (i in seq_along(lab)) {
    grid.points(unit(x, "mm"), unit(.50, "npc"), pch = 21, size = unit(1.35, "mm"),
                gp = gpar(fill = fills[lab[i]], col = "grey45", lwd = .4))
    grid.text(lab[i], x = unit(x + marker_to_text, "mm"), y = .50, just = "left", gp = gp)
    x <- x + marker_to_text + widths[i] + gap
  }
}

draw_figure <- function() {
  grid.newpage()
  heights <- unit.c(unit(7, "mm"), rep(unit.c(unit(5.2, "mm"), unit(1, "null")), 3))
  pushViewport(viewport(layout = grid.layout(7, 1, heights = heights)))
  pushViewport(viewport(layout.pos.row = 1))
  draw_legend()
  popViewport()
  for (i in seq_along(plot_rows)) {
    con <- names(panel_ids)[i]
    pushViewport(viewport(layout.pos.row = i * 2))
    grid.text(panel_ids[con], x = unit(1.5, "mm"), just = "left",
              gp = gpar(fontfamily = "Helvetica", fontface = "bold", fontsize = 9))
    grid.text(comparisons[con], x = unit(5.5, "mm"), just = "left",
              gp = gpar(fontfamily = "Helvetica", fontsize = 7, col = "grey15"))
    popViewport()
    pushViewport(viewport(layout.pos.row = i * 2 + 1))
    grid.draw(patchworkGrob(plot_rows[[i]]))
    popViewport()
  }
  popViewport()
}

width_mm <- 183
height_mm <- 161
save_svg <- function() {
  if (!any(tolower(systemfonts::system_fonts()$family) == "helvetica")) {
    stop("Install the Helvetica font family before plotting.", call. = FALSE)
  }
  svglite::svglite(file.path(out_dir, "Figure_S23.svg"),
                   width = width_mm / 25.4, height = height_mm / 25.4,
                   bg = "white", fix_text_size = FALSE,
                   system_fonts = list(sans = "Helvetica", symbol = "Helvetica"))
  tryCatch(draw_figure(), finally = grDevices::dev.off())
}
invisible(save_svg())

if ("--preview" %in% commandArgs(trailingOnly = TRUE)) {
  ragg::agg_png(file.path(out_dir, "Figure_S23-preview.png"),
                width = width_mm, height = height_mm, units = "mm", res = 210,
                background = "white")
  tryCatch(draw_figure(), finally = grDevices::dev.off())
}
