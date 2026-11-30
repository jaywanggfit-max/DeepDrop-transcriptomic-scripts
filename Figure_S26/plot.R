# Reproduce Supplementary Figure S26 from its source matrix.
library(grid)
required <- c("scales", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

file_arg <- grep("^--file=", commandArgs(), value = TRUE)
base_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
out_dir <- file.path(base_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dat <- read.delim(file.path(base_dir, "data", "source_data.tsv"), quote = "",
                  comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
strains <- c("Halomonas", "Psychrobacter", "Sphingopyxis", "Aequorivita")

dat$fc <- dat$log2_fold_change
dat$nl <- dat$neg_log10_P_value
status_map <- c(DEG = "DEG", present_not_significant = "Present_not_DEG",
                absent_no_member_gene = "Absent")
dat$status <- unname(status_map[dat$point_status])

# There must be exactly one observation per orthogroup and strain. An unknown
# status, a missing cell or conflicting column labels should stop the export.
stopifnot(all(dat$contrast == "D55_vs_D0"), all(dat$strain %in% strains),
          !anyNA(dat$orthogroup_id), all(nzchar(dat$orthogroup_id)),
          !anyDuplicated(dat[c("orthogroup_id", "strain")]),
          all(dat$status %in% c("DEG", "Present_not_DEG", "Absent")),
          all((dat$status == "Absent") == (dat$member_gene_count_in_strain == 0)))
og <- unique(dat[c("orthogroup_id", "display_gene_label", "x")])
og <- og[order(og$x), ]
stopifnot(!anyNA(og), !anyDuplicated(og$orthogroup_id), !anyDuplicated(og$x),
          nrow(dat) == nrow(og) * length(strains))
de <- dat$status == "DEG"
ns <- dat$status == "Present_not_DEG"
absent <- dat$status == "Absent"
stopifnot(all(is.finite(dat$fc[de])), all(is.finite(dat$nl[de]) & dat$nl[de] >= 0),
          all(dat$FDR[de] < .05 & abs(dat$fc[de]) > 1),
          all(abs(dat$nl[de] + log10(dat$P_value[de])) < 1e-9))
de_strains <- table(factor(dat$orthogroup_id[de], levels = og$orthogroup_id))
stopifnot(all(de_strains >= 1))

# Layout coordinates refer to the page. Symbol radii are in millimetres, so
# circles retain their shape at the specified figure width and height.
columns <- seq(.194, .735, length.out = nrow(og))
rows <- seq(.704, .230, length.out = length(strains))
point_x <- columns[match(dat$orthogroup_id, og$orthogroup_id)]
point_y <- rows[match(dat$strain, strains)]
fc_limit <- 5
size_limit <- max(10, ceiling(max(dat$nl, na.rm = TRUE) / 2) * 2)
fill_scale <- scales::col_numeric(c("#2F6DA3", "#F2F0ED", "#C34E61"),
                                  domain = c(-fc_limit, fc_limit))
fold_colour <- function(value) fill_scale(scales::squish(value, c(-fc_limit, fc_limit)))
radius <- function(value) 2.35 * sqrt(pmin(value, size_limit) / size_limit)
ring_radius <- 1.75
cross_radius <- 1.22

circles <- function(x, y, r, fill = NA, border = "#80898E", lty = 1, lwd = .45) {
  grid.circle(x, y, r = unit(r, "mm"), gp = gpar(fill = fill, col = border, lty = lty, lwd = lwd))
}
crosses <- function(x, y, r) {
  x <- unit(x, "npc")
  y <- unit(y, "npc")
  r <- unit(r, "mm")
  pen <- gpar(col = "#8A9297", lwd = .8)
  grid.segments(x - r, y - r, x + r, y + r, gp = pen)
  grid.segments(x - r, y + r, x + r, y - r, gp = pen)
}
label <- function(value, x, y, size, face = "plain", rot = 0, just = "centre") {
  grid.text(value, x, y, just = just, rot = rot,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = "#252525"))
}
colour_bar <- function(x0, x1, y0, y1) {
  colours <- fold_colour(seq(-fc_limit, fc_limit, length.out = 65))
  fill <- linearGradient(colours, x1 = 0, x2 = 1, y1 = .5, y2 = .5)
  grid.rect((x0 + x1) / 2, (y0 + y1) / 2, width = x1 - x0, height = y1 - y0,
            gp = gpar(fill = fill, col = "#4E4E4E", lwd = .5))
}
draw_cells <- function() {
  if (any(de)) circles(point_x[de], point_y[de], radius(dat$nl[de]), fill = fold_colour(dat$fc[de]))
  if (any(ns)) circles(point_x[ns], point_y[ns], ring_radius, border = "#A7AFB4", lty = "22", lwd = .6)
  if (any(absent)) crosses(point_x[absent], point_y[absent], cross_radius)
}

draw <- function() {
  grid.newpage()
  grid.rect(.393, .92, width = .726, height = .084, gp = gpar(fill = "#F7FAF8", col = "#CAD8D2", lwd = .5))
  label("Flagellar structural Orthogroups (55 MPa Droplet vs 0.1 MPa Droplet)", .393, .92, 8.8)
  grid.segments(columns, .18, columns, .82, gp = gpar(col = "#E8ECEA", lwd = .55))
  label(strains, .172, rows, 9.2, face = "italic", just = "right")
  label(og$display_gene_label, columns, .195, 6.8, face = "italic", rot = 65, just = "right")
  draw_cells()

  label(expression(log[2]*"(fold change)"), .872, .815, 9.5)
  colour_bar(.802, .985, .68, .735)
  breaks <- c(-fc_limit, 0, fc_limit)
  label(ifelse(breaks > 0, paste0("+", breaks), breaks), scales::rescale(breaks, to = c(.802, .985)), .651, 8.3)
  label(expression(-log[10]*"(P value)"), .872, .55, 9.1)
  sizes <- c(2, 6, 10)
  keys <- c(.81, .89, .98)
  circles(keys, .46, radius(sizes), fill = "#D7D7D7", border = "#777777")
  label(sizes, keys, .355, 8.1)
  circles(.826, .265, ring_radius, border = "#A7AFB4", lty = "22")
  crosses(.935, .265, 1.7)
  label(c("n.s.", "absent"), c(.826, .935), .177, 9)
}

stem <- file.path(out_dir, "Figure_S26")
width_mm <- 183
height_mm <- 89.1
render <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off())
  draw()
}
render(function() svglite::svglite(paste0(stem, ".svg"), width_mm / 25.4, height_mm / 25.4, bg = "white"))
render(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width_mm / 25.4, height_mm / 25.4, family = "Arial"))
render(function() ragg::agg_png(paste0(stem, ".png"), width_mm, height_mm, units = "mm", res = 450, background = "white"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
write.csv(as.data.frame(table(strain = dat$strain, status = dat$status)),
          file.path(out_dir, "cell_status_counts.csv"), row.names = FALSE)
write.csv(dat, file.path(out_dir, "plotted_values.csv"), row.names = FALSE)
