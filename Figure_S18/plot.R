required_packages <- c("edgeR", "ggplot2", "dplyr", "tidyr", "patchwork", "svglite", "ragg")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

get_base_dir <- function() {
  for(frame in rev(sys.frames())) if(!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile, winslash="/")))
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if(length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash="/")))
  normalizePath(getwd(), winslash="/")
}
base_dir <- get_base_dir()

data_dir <- file.path(base_dir, "data")
out_dir <- file.path(base_dir, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_csv <- function(path) read.csv(path, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)

sample_info <- read_csv(file.path(data_dir, "sample_info.csv")) %>%
  mutate(condition_label = factor(condition_label, levels = c("55B", "0B", "55D", "0D")))
counts_long <- read_csv(file.path(data_dir, "counts_long_for_pca.csv"))

strains <- c("Halomonas", "Sphingopyxis", "Aequorivita", "Psychrobacter")
condition_labels <- c(
  "55B" = "Bulk 55 MPa",
  "0B" = "Bulk 0.1 MPa",
  "55D" = "DeepDrop 55 MPa",
  "0D" = "Droplet 0.1 MPa"
)
condition_cols <- c("55B" = "#C9D7EA", "0B" = "#D8D8D8", "55D" = "#D79A9A", "0D" = "#A78BB7")
ref <- read_csv(file.path(data_dir, "pca_scores_reference.csv"))
stopifnot(!anyDuplicated(ref[c("strain", "sample")]))

normalise_dge <- function(y) {
  if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    edgeR::normLibSizes(y)
  } else {
    edgeR::calcNormFactors(y)
  }
}

compute_one_strain <- function(st) {
  dd <- counts_long %>% filter(strain == st)
  mat <- dd %>%
    select(orthofinder_orthogroup, sample, raw_count) %>%
    pivot_wider(names_from = sample, values_from = raw_count, values_fill = 0)
  orthogroups <- mat$orthofinder_orthogroup
  mat <- as.data.frame(mat[, -1, drop = FALSE])
  rownames(mat) <- orthogroups

  si <- sample_info %>% filter(strain == st, sample %in% colnames(mat))
  mat <- round(as.matrix(mat[, si$sample, drop = FALSE]))

  y <- DGEList(mat)
  keep <- filterByExpr(y, group = factor(si$condition))
  y <- normalise_dge(y[keep, , keep.lib.sizes = FALSE])
  expr <- log2(cpm(y, log = FALSE) + 1)

  pca <- prcomp(t(expr), center = TRUE, scale. = TRUE)
  ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  # PCA axis signs are arbitrary. Use the published sample orientation
  # after computing the PCA from counts, leaving all distances unchanged.
  reference <- ref[ref$strain == st, ]
  sample_index <- match(rownames(pca$x), reference$sample)
  stopifnot(!anyNA(sample_index), length(sample_index) == nrow(reference))
  components <- c("PC1_for_plot", "PC2_for_plot")
  for (i in seq_along(components)) {
    orientation <- sign(cor(pca$x[, i], reference[[components[i]]][sample_index]))
    stopifnot(is.finite(orientation), orientation != 0)
    pca$x[, i] <- pca$x[, i] * orientation
  }
  scores <- data.frame(
    strain = st,
    sample = rownames(pca$x),
    condition = si$condition[match(rownames(pca$x), si$sample)],
    condition_label = si$condition_label[match(rownames(pca$x), si$sample)],
    PC1_for_plot = pca$x[, 1],
    PC2_for_plot = pca$x[, 2],
    PC1_percent = ve[1],
    PC2_percent = ve[2],
    n_orthogroups_used = nrow(expr),
    stringsAsFactors = FALSE
  )

  axis <- data.frame(
    strain = st,
    n_samples = ncol(expr),
    n_orthogroups_used = nrow(expr),
    PC1_percent = ve[1],
    PC2_percent = ve[2],
    normalization = "filterByExpr, TMM normalization, log2(CPM + 1)",
    centering = "features centered and scaled for PCA",
    stringsAsFactors = FALSE
  )

  list(scores = scores, axis = axis)
}

pca_result <- lapply(strains, compute_one_strain)
scores <- bind_rows(lapply(pca_result, `[[`, "scores")) %>%
  mutate(
    strain = factor(strain, levels = strains),
    condition_label = factor(condition_label, levels = c("55B", "0B", "55D", "0D"))
  )
axis_percent <- bind_rows(lapply(pca_result, `[[`, "axis"))

write.csv(scores, file.path(out_dir, "pca_scores.csv"), row.names = FALSE)
write.csv(axis_percent, file.path(out_dir, "pca_axis_percent.csv"), row.names = FALSE)

theme_set(
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.25, colour = "black"),
      axis.ticks = element_line(linewidth = 0.25, colour = "black"),
      axis.title = element_text(size = 7),
      axis.text = element_text(size = 6),
      legend.title = element_blank(),
      legend.text = element_text(size = 6),
      plot.title = element_text(size = 7, face = "italic", hjust = 0.5),
      panel.border = element_rect(fill = NA, linewidth = 0.3, colour = "black")
    )
)

make_panel <- function(st) {
  dd <- scores %>% filter(strain == st)
  ax <- axis_percent %>% filter(strain == st)
  ggplot(dd, aes(PC1_for_plot, PC2_for_plot, colour = condition_label)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey86", linetype = "dotted") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey86", linetype = "dotted") +
    geom_point(size = 1.8, alpha = 0.82) +
    scale_colour_manual(values = condition_cols, labels = condition_labels, drop = FALSE) +
    labs(
      title = st,
      x = paste0("PC1 (", sprintf("%.1f", ax$PC1_percent), "%)"),
      y = paste0("PC2 (", sprintf("%.1f", ax$PC2_percent), "%)")
    )
}

p <- (make_panel("Halomonas") + make_panel("Sphingopyxis")) /
  (make_panel("Aequorivita") + make_panel("Psychrobacter")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

save_figure <- function(plot, stem, width_mm, height_mm, dpi = 450) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svg_file <- file.path(out_dir, paste0(stem, ".svg"))
  png_file <- file.path(out_dir, paste0(stem, ".png"))
  svglite::svglite(svg_file, width = w, height = h)
  print(plot)
  dev.off()
  grDevices::cairo_pdf(file.path(out_dir,paste0(stem,".pdf")), width=w, height=h, family="Arial")
  print(plot)
  dev.off()
  ragg::agg_png(png_file, width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()
  message("Exported: ", file.path("output", basename(svg_file)))
  message("Exported: ", file.path("output", basename(png_file)))
}

save_figure(p, "Figure_S18", width_mm = 145, height_mm = 135)

# Validate recomputed coordinates against the reference score table.
ix <- match(paste(ref$strain,ref$sample), paste(scores$strain,scores$sample))
stopifnot(!anyNA(ix))
score_error <- max(abs(as.matrix(scores[ix,c("PC1_for_plot","PC2_for_plot")]) - as.matrix(ref[,c("PC1_for_plot","PC2_for_plot")])))
axis_ref <- read_csv(file.path(data_dir,"pca_axis_percent_reference.csv"))
axis_ix <- match(axis_ref$strain, axis_percent$strain)
axis_error <- max(abs(as.matrix(axis_percent[axis_ix,c("PC1_percent","PC2_percent")]) - as.matrix(axis_ref[,c("PC1_percent","PC2_percent")])))
qa <- data.frame(check=c("samples","score_max_abs_error","axis_percent_max_abs_error"),value=c(nrow(scores),score_error,axis_error))
write.csv(qa,file.path(out_dir,"validation.csv"),row.names=FALSE)
stopifnot(score_error < 1e-6, axis_error < 1e-6)

capture.output(sessionInfo(), file=file.path(out_dir,"sessionInfo.txt"))
write.csv(data.frame(file=basename(list.files(data_dir,full.names=TRUE)),md5=unname(tools::md5sum(list.files(data_dir,full.names=TRUE)))),file.path(out_dir,"input_checksums.csv"),row.names=FALSE)
