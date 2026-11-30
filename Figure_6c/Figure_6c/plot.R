# Figure 6c: direction-specific DE counts, exclusive intersections and a four-set Venn diagram.
required <- c("ggplot2", "dplyr", "tidyr", "patchwork", "VennDiagram", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})
figure_directory <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
root <- figure_directory()
output <- file.path(root, "output")
dir.create(output, showWarnings = FALSE)
data <- read.delim(file.path(root, "data", "deg_results.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
strains <- c("Halomonas", "Psychrobacter", "Sphingopyxis", "Aequorivita")
cols <- c(Halomonas = "#E8AD72", Psychrobacter = "#79B4D1", Sphingopyxis = "#CA9DC3", Aequorivita = "#63AE97")
deg <- data %>%
  filter(contrast == "D55_vs_B55", FDR < 0.05, abs(logFC) > 1) %>%
  mutate(direction = ifelse(logFC > 0, "up", "down"))
stopifnot(!anyDuplicated(deg[, c("strain", "orthofinder_orthogroup")]), all(deg$strain %in% strains))
counts <- deg %>%
  count(strain, direction) %>%
  pivot_wider(names_from = direction, values_from = n, values_fill = 0) %>%
  mutate(total = up + down)
membership <- deg %>%
  transmute(orthofinder_orthogroup, strain, present = TRUE) %>%
  pivot_wider(names_from = strain, values_from = present, values_fill = FALSE)
membership$pattern <- apply(as.data.frame(membership[, strains]), 1, function(v) paste(strains[as.logical(v)],
  collapse = "&"))
intersections <- membership %>%
  count(pattern, name = "count") %>%
  arrange(desc(count), pattern) %>%
  mutate(position = row_number())
write.csv(counts, file.path(output, "strain_counts.csv"), row.names = FALSE)
write.csv(membership, file.path(output, "orthogroup_membership.csv"), row.names = FALSE)
write.csv(intersections, file.path(output, "exclusive_intersections.csv"), row.names = FALSE)
sets <- lapply(strains, function(st) membership$orthofinder_orthogroup[membership[[st]]])
names(sets) <- strains
venn_order <- c("Halomonas", "Sphingopyxis", "Psychrobacter", "Aequorivita")
vset <- sets[venn_order]
inclusive <- function(ids) length(Reduce(intersect, vset[ids]))
# The VennDiagram API takes inclusive overlaps; the bars use exclusive intersections.
combinations <- unlist(lapply(2:4, function(k) combn(seq_along(vset), k, simplify = FALSE)), recursive = FALSE)
overlaps <- setNames(lapply(combinations, inclusive), vapply(combinations, function(ids) paste0("n",
  paste(ids, collapse = "")), character(1)))
areas <- setNames(as.list(unname(lengths(vset))), paste0("area", seq_along(vset)))
vargs <- c(areas, overlaps)
abbrev <- c(Halomonas = "Halo.", Psychrobacter = "Psyc.", Sphingopyxis = "Sphi.", Aequorivita = "Aequ.")
vg <- do.call(VennDiagram::draw.quad.venn, c(vargs, list(category = paste0(abbrev[venn_order], "\n(",
  lengths(vset), ")"), fill = unname(cols[venn_order]), col = unname(cols[venn_order]), alpha = 0.3,
  lwd = 0.8, cex = 0.65, fontfamily = "Arial", cat.fontfamily = "Arial", cat.cex = 0.65, cat.fontface = "italic",
  cat.dist = c(0.28, 0.28, 0.17, 0.17), margin = 0.02, ind = FALSE)))
venn <- grid::gTree(children = vg)
venn_only <- wrap_elements(full = venn)

theme_set(theme_classic(base_size = 7.5, base_family = "Arial") + theme(axis.title = element_text(face = "bold"),
  axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), plot.margin = margin(1,
    1, 1, 1, "mm")))
cl <- counts %>%
  pivot_longer(c(down, up), names_to = "direction", values_to = "n") %>%
  mutate(strain = factor(strain, levels = rev(strains)), signed_n = ifelse(direction == "down", -n,
    n))
strain_ticks <- pretty(c(0, max(cl$n)), n = 2)
strain_extent <- max(strain_ticks)
signed_ticks <- sort(unique(c(-strain_ticks, strain_ticks)))
# Allow space for the printed counts at both ends of the diverging bars.
strain_limits <- c(-1.0625, 1.10) * strain_extent
pc <- ggplot(cl, aes(signed_n, strain, fill = direction)) + geom_col(width = 0.65, colour = "grey35",
  linewidth = 0.3) + geom_text(aes(label = n, hjust = ifelse(direction == "down", 1.12, -0.12)), size = 2.35) +
  scale_fill_manual(values = c(down = "#8DAABD", up = "#B77882"), breaks = c("down", "up"), labels = c("Down",
    "Up")) + scale_y_discrete(labels = abbrev, expand = expansion(add = 0.5)) +
  scale_x_continuous(breaks = signed_ticks, labels = abs, limits = strain_limits) + labs(x = "DE orthogroups per strain",
  y = NULL, fill = NULL) + theme(legend.position = "top", legend.key.size = grid::unit(2.5, "mm"),
  legend.spacing.x = grid::unit(1, "mm"), axis.text.y = element_text(face = "italic"), legend.margin = margin(0,
    0, 0, 0))
largest_intersection <- max(intersections$count)
target_step <- largest_intersection / 3
magnitude <- 10^floor(log10(target_step))
nice_steps <- c(1, 1.5, 2, 2.5, 5, 10) * magnitude
step <- max(1, min(nice_steps[nice_steps >= target_step]))
top <- (floor(largest_intersection / step) + 1) * step
pb <- ggplot(intersections, aes(position, count)) + geom_col(width = 0.62, fill = "grey82", colour = "grey35",
  linewidth = 0.3) + geom_text(aes(label = count), size = 2.3, vjust = -0.45) + scale_x_continuous(limits = c(0.4,
  nrow(intersections) + 0.6), breaks = intersections$position, labels = NULL, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, top), breaks = seq(0, top - step, by = step),
                     expand = expansion(mult = c(0, 0.02))) + labs(x = NULL, y = "DE orthogroups per intersection")
pb <- pb + inset_element(venn_only, left = 0.31, bottom = 0.34, right = 0.99, top = 0.99, align_to = "panel",
  on_top = TRUE)
mm <- expand.grid(position = intersections$position, strain = strains)
mm$present <- mapply(function(i, s) s %in% strsplit(intersections$pattern[intersections$position == i],
  "&", fixed = TRUE)[[1]], mm$position, mm$strain)
mm$strain <- factor(mm$strain, levels = rev(strains))
mm$y <- as.numeric(mm$strain)
ss <- mm %>%
  filter(present) %>%
  group_by(position) %>%
  summarise(ymin = min(y), ymax = max(y), .groups = "drop")
pm <- ggplot(mm, aes(position, y)) + geom_segment(data = ss, aes(x = position, xend = position, y = ymin,
  yend = ymax), inherit.aes = FALSE, colour = "grey35", linewidth = 0.4) + geom_point(size = 1.6, colour = "grey86") +
  geom_point(data = filter(mm, present), aes(fill = strain), size = 1.8, shape = 21, stroke = 0.3) +
  scale_fill_manual(values = cols, guide = "none") + scale_x_continuous(limits = c(0.4, nrow(intersections) +
  0.6), breaks = intersections$position, labels = NULL, expand = c(0, 0)) + scale_y_continuous(breaks = 1:4,
  labels = NULL, limits = c(0.5, 4.5), expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme(axis.ticks = element_blank(),
  axis.line = element_blank())
# The set-size bars and membership rows share the lower row of the layout.
p <- plot_spacer() + pb + pc + pm + plot_layout(ncol = 2, widths = c(1, 2.65), heights = c(2.8, 1.25)) +
  plot_annotation(title = "DeepDrop 55 MPa vs Bulk 55 MPa", theme = theme(plot.title = element_text(size = 9,
    face = "bold", hjust = 0.5), plot.margin = margin(2, 2, 2, 2, "mm")))
for (ext in c("pdf", "svg", "png", "tiff")) {
  dev <- switch(ext, pdf = cairo_pdf, svg = svglite::svglite, png = ragg::agg_png, tiff = function(filename,
    width, height, bg) ragg::agg_tiff(filename, width = width, height = height, units = "in", res = 600,
    background = bg, compression = "lzw"))
  ggsave(file.path(output, paste0("Figure_6c.", ext)), p, width = 183, height = 118, units = "mm",
    device = dev, dpi = 600, bg = "white")
}
ggsave(file.path(output, "Figure_6c_Venn.svg"), venn_only, width = 90, height = 75, units = "mm", device = svglite::svglite,
  bg = "white")
checks <- data.frame(check = c("DE strain-OG records", "Unique DE orthogroups", "All-four intersection",
  "Sum of exclusive intersections"), value = c(nrow(deg), nrow(membership), inclusive(1:4), sum(intersections$count)))
stopifnot(sum(counts$total) == nrow(deg), sum(lengths(vset)) == nrow(deg), sum(intersections$count) ==
  nrow(membership), inclusive(seq_along(vset)) == sum(rowSums(as.matrix(membership[, strains])) ==
  length(strains)))
write.csv(checks, file.path(output, "validation.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
print(checks)
cat("Figure 6c complete.\n")
