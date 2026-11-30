library(grid)

script_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}

root <- script_dir()
out <- file.path(root, "output")
dir.create(out, showWarnings = FALSE)
read_input <- function(name) {
  read.csv(file.path(root, "data", name), check.names = FALSE,
           fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
}

expression <- read_input("heatmap_matrix.csv")
og_order <- read_input("og_display_order.csv")
samples <- read_input("sample_annotation.csv")
leaf_order <- read_input("sample_display_order.csv")
strain_names <- c("Aequorivita", "Psychrobacter", "Sphingopyxis", "Halomonas")
cluster_runs <- rle(og_order$cluster)
blocks <- cluster_runs$lengths
ids <- expression$orthofinder_orthogroup
z <- as.matrix(expression[, setdiff(names(expression), "orthofinder_orthogroup")])
rownames(z) <- ids
if ("--from-counts" %in% commandArgs(trailingOnly = TRUE)) {
  source(file.path(root, "rebuild_matrix.R"), local = TRUE)
  rebuilt <- rebuild_heatmap_matrix(package_dir = root)
  z <- rebuilt[ids, colnames(z), drop = FALSE]
}
stopifnot(all(is.finite(z)), identical(cluster_runs$values, seq_along(blocks)),
          !anyDuplicated(ids), !anyDuplicated(colnames(z)),
          nrow(og_order) == nrow(z), !anyDuplicated(og_order$orthofinder_orthogroup),
          setequal(og_order$orthofinder_orthogroup, ids),
          identical(og_order$position_in_cluster, sequence(blocks)),
          nrow(samples) == ncol(z), !anyDuplicated(samples$sample),
          setequal(samples$sample, colnames(z)), nrow(leaf_order) == ncol(z),
          !anyDuplicated(leaf_order$sample), setequal(leaf_order$sample, samples$sample),
          max(abs(rowMeans(z))) < 1e-8, max(abs(apply(z, 1, sd) - 1)) < 1e-8)
samples <- samples[match(colnames(z), samples$sample), ]
names_by_strain <- split(samples$sample, factor(samples$strain, levels = strain_names))
sample_trees <- lapply(names_by_strain, function(names) {
  m <- t(z[, names, drop = FALSE])
  tree <- as.dendrogram(hclust(dist(m, method = "euclidean"), method = "complete"))
  rev(reorder(tree, -rowMeans(m), agglo.FUN = mean))
})
rows <- unlist(lapply(sample_trees, labels), use.names = FALSE)
annot <- samples[match(rows, samples$sample), ]
stopifnot(identical(rows, leaf_order$sample), identical(annot$strain, leaf_order$strain),
          identical(annot$condition, leaf_order$condition))
ordered_z <- t(z[og_order$orthofinder_orthogroup, rows, drop = FALSE])
heat_colour <- circlize::colorRamp2(c(-4, 0, 4), c("#313695", "#FFFFFF", "#D73027"))
cell_colours <- matrix(heat_colour(as.vector(ordered_z)), nrow = nrow(ordered_z))
condition_colours <- c(D55 = "#CB9596", D0 = "#A489A8", B55 = "#B3C6DE", B0 = "#B5B5B4")
condition_borders <- c(D55 = "#B95459", D0 = "#82448E", B55 = "#8FAFD9", B0 = "#727372")
stopifnot(all(annot$condition %in% names(condition_colours)))

# Page coordinates measured on the manuscript panel. Data are drawn from the matrix.
page_w <- 2029
page_h <- 1592
panel_left <- c(176, 777, 1172, 1525)
panel_right <- c(769.5, 1165, 1517.5, 2014.5)
panel_top <- c(9, 361.5, 735.5, 1111)
panel_bottom <- c(343, 717.5, 1092.5, 1422.5)
stopifnot(length(blocks) == length(panel_left), length(strain_names) == length(panel_top))
xn <- function(x) x / page_w
yn <- function(y) 1 - y / page_h
box <- function(x0, x1, y0, y1, fill = NA, border = NA, lwd = 0.5) {
  grid.rect(xn(x0), yn(y0), xn(x1 - x0), (y1 - y0) / page_h,
            just = c("left", "top"), gp = gpar(fill = fill, col = border, lwd = lwd))
}
raster_box <- function(values, x0, x1, y0, y1, interpolate = FALSE) {
  grid.raster(as.raster(values), xn(x0), yn(y0), xn(x1 - x0), (y1 - y0) / page_h,
              just = c("left", "top"), interpolate = interpolate)
}
segment <- function(x0, y0, x1, y1) {
  grid.segments(xn(x0), yn(y0), xn(x1), yn(y1), gp = gpar(col = "#333333", lwd = 0.42))
}
label <- function(text, x, y, size = 7.1, face = "plain", just = "left", rot = 0) {
  grid.text(text, xn(x), yn(y), just = just, rot = rot,
            gp = gpar(fontfamily = "sans", fontface = face, fontsize = size))
}

tree_h <- max(vapply(sample_trees, attr, numeric(1), which = "height"))
draw_tree <- function(node, leaf_y) {
  if (is.leaf(node)) return(c(143, unname(leaf_y[as.character(attr(node, "label"))])))
  a <- draw_tree(node[[1]], leaf_y)
  b <- draw_tree(node[[2]], leaf_y)
  x <- 143 - 94 * attr(node, "height") / tree_h
  segment(x, a[2], a[1], a[2])
  segment(x, b[2], b[1], b[2])
  segment(x, a[2], x, b[2])
  c(x, mean(c(a[2], b[2])))
}
draw_legend <- function() {
  label("Condition", 15, 1465, face = "bold")
  keys <- c("D55", "B55", "D0", "B0")
  names <- c("DeepDrop 55 MPa", "Bulk 55 MPa", "Droplet 0.1 MPa", "Bulk 0.1 MPa")
  x <- c(34, 324, 34, 324)
  y <- c(1510, 1510, 1563, 1563)
  for (i in seq_along(keys)) {
    key <- keys[i]
    box(x[i], x[i] + 26, y[i] - 13, y[i] + 13, condition_colours[key], condition_borders[key])
    label(names[i], x[i] + 34, y[i])
  }
  x0 <- 1653
  x1 <- 2011
  label("Row Z-score", x0 + 3, 1465, face = "bold")
  raster_box(matrix(heat_colour(seq(-4, 4, length.out = 512)), nrow = 1),
             x0, x1, 1497, 1544, interpolate = TRUE)
  box(x0, x1, 1497, 1544, border = "#333333", lwd = 0.4)
  ticks <- seq(-4, 4, 2)
  for (i in seq_along(ticks)) {
    x <- x0 + 2 + (x1 - x0 - 4) * (ticks[i] + 4) / 8
    grid.segments(xn(x), yn(c(1498, 1533)), xn(x), yn(c(1506, 1543)),
                  gp = gpar(col = "white", lwd = 0.5))
    label(ticks[i], x, 1570, size = 7.1, just = "center")
  }
}
draw_panel <- function() {
  grid.newpage()
  for (s in seq_along(strain_names)) {
    which_rows <- which(annot$strain == strain_names[s])
    y <- seq(panel_top[s], panel_bottom[s], length.out = length(which_rows) + 1)
    centres <- (head(y, -1) + tail(y, -1)) / 2
    draw_tree(sample_trees[[s]], setNames(centres, rows[which_rows]))
    for (i in seq_along(which_rows)) {
      cond <- annot$condition[which_rows[i]]
      box(144.5, 171.5, y[i], y[i + 1], condition_colours[cond], condition_borders[cond],
          lwd = 0.30)
    }
    label(strain_names[s], 24.5, mean(range(y)), face = "bold.italic", just = "center", rot = 90)
    for (g in seq_along(blocks)) {
      cells <- cell_colours[which_rows, og_order$cluster == g, drop = FALSE]
      raster_box(cells, panel_left[g], panel_right[g], panel_top[s], panel_bottom[s])
      box(panel_left[g], panel_right[g], panel_top[s], panel_bottom[s], border = "black", lwd = 0.58)
    }
  }
  draw_legend()
}

width_in <- 183 / 25.4
height_in <- width_in * page_h / page_w
pdf(file.path(out, "Figure_S19.pdf"), width = width_in, height = height_in, useDingbats = FALSE)
draw_panel()
invisible(dev.off())
svglite::svglite(file.path(out, "Figure_S19.svg"), width = width_in, height = height_in)
draw_panel()
invisible(dev.off())
ragg::agg_png(file.path(out, "Figure_S19_preview.png"), width = 2 * page_w,
              height = 2 * page_h, units = "px", res = 2 * page_w / width_in)
draw_panel()
invisible(dev.off())

write.csv(og_order, file.path(out, "column_display_order.csv"), row.names = FALSE)
write.csv(leaf_order, file.path(out, "sample_display_order.csv"), row.names = FALSE)
versions <- data.frame(package = c("R", "circlize", "svglite", "ragg"),
                       version = c(as.character(getRversion()),
                                   vapply(c("circlize", "svglite", "ragg"), function(p)
                                     as.character(packageVersion(p)), character(1))))
write.csv(versions, file.path(out, "plot_versions.csv"), row.names = FALSE)
