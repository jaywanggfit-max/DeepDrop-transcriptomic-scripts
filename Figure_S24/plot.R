# Reproduce Supplementary Figure S24 from its source matrix.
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

dat$fc <- dat$logFC
dat$nl <- dat$neg_log10_p
dat$status <- dat$point_class

# There must be exactly one observation per orthogroup and strain. An unknown
# status, a missing cell or conflicting column labels should stop the export.
stopifnot(all(dat$contrast == "D55_vs_D0"), all(dat$strain %in% strains),
          !anyNA(dat$orthogroup_id), all(nzchar(dat$orthogroup_id)),
          !anyDuplicated(dat[c("orthogroup_id", "strain")]),
          all(dat$status %in% c("DEG", "Present_not_DEG", "Absent")),
          all((dat$status == "Absent") == (dat$member_gene_count_in_strain == 0)))
og <- unique(dat[c("orthogroup_id", "display_gene_label", "x", "module")])
og <- og[order(og$x), ]
stopifnot(!anyNA(og), !anyDuplicated(og$orthogroup_id), !anyDuplicated(og$x),
          nrow(dat) == nrow(og) * length(strains))
de <- dat$status == "DEG"
ns <- dat$status == "Present_not_DEG"
absent <- dat$status == "Absent"
stopifnot(all(is.finite(dat$fc[de])), all(is.finite(dat$nl[de]) & dat$nl[de] >= 0),
          all(dat$FDR[de] < .05 & abs(dat$fc[de]) > 1),
          all(abs(dat$nl[de] + log10(dat$pvalue[de])) < 1e-9))
de_strains <- table(factor(dat$orthogroup_id[de], levels = og$orthogroup_id))
stopifnot(all(de_strains >= 2))

# Layout coordinates refer to the page. Symbol radii are in millimetres, so
# circles retain their shape at the specified figure width and height.
columns <- scales::rescale(og$x, to = c(.118, .958))
rows <- seq(.817, .478, length.out = length(strains))
point_x <- columns[match(dat$orthogroup_id, og$orthogroup_id)]
point_y <- rows[match(dat$strain, strains)]
fc_limit <- 6
size_limit <- 20
fill_scale <- scales::col_numeric(c("#3F6692", "#F2F0ED", "#B84E58"),
                                  domain = c(-fc_limit, fc_limit))
fold_colour <- function(value) fill_scale(scales::squish(value, c(-fc_limit, fc_limit)))
radius <- function(value) .98 * sqrt(pmin(value, size_limit) / size_limit)
ring_radius <- .62
cross_radius <- .63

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
  grid.rect(.537, .648, width = .882, height = .436, gp = gpar(fill = NA, col = "#454545", lwd = .55))
  module_names <- c("membrane maintenance" = "Membrane\nmaintenance", "ROS removal" = "ROS removal",
                    "Flagellar assembly" = "Flagellar", "proteostasis" = "Proteostasis",
                    "osmoregulation" = "Osmoregulation")
  blocks <- rle(og$module)
  stopifnot(!anyDuplicated(blocks$values), all(blocks$values %in% names(module_names)))
  centers <- tapply(columns, factor(og$module, levels = blocks$values), mean)
  label(unname(module_names[blocks$values]), as.numeric(centers), .932, 6.5)
  label(strains, .094, rows, 6.8, face = "italic", just = "right")
  label(og$display_gene_label, columns, .419, 6.15, face = "italic", rot = 90, just = "right")
  edges <- head(cumsum(blocks$lengths), -1)
  dividers <- (columns[edges] + columns[edges + 1]) / 2
  grid.segments(dividers, .43, dividers, .866, gp = gpar(col = "#C5C5C5", lty = 2, lwd = .9))
  label("Orthogroups", .094, .37, 6.5, just = "right")
  draw_cells()

  colour_bar(.609, .732, .19, .23)
  breaks <- seq(-fc_limit, fc_limit, length.out = 5)
  keys <- scales::rescale(breaks, to = c(.609, .732))
  grid.segments(keys, .178, keys, .19, gp = gpar(col = "#555555", lwd = .4))
  label(ifelse(breaks > 0, paste0("+", breaks), breaks), keys, .152, 6.4)
  label(expression(Log[2]*"(Fold change)"), .6705, .093, 7)
  sizes <- c(2, 5, 10, 15, 20)
  keys <- seq(.775, .879, length.out = length(sizes))
  circles(keys, .21, radius(sizes), fill = "#9D9D9D", border = NA)
  label(sizes, keys, .142, 6)
  circles(.909, .21, ring_radius, border = "#A7AFB4", lty = "22")
  crosses(.956, .21, cross_radius)
  label(c("ns", "Absent"), c(.909, .956), .142, 6)
}

stem <- file.path(out_dir, "Figure_S24")
width_mm <- 183
height_mm <- 47.7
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
