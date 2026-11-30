# GO biological process enrichment in two droplet comparisons.
required <- c("ggplot2", "patchwork", "scales", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

script_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
base_dir <- script_dir()
out_dir <- file.path(base_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dat <- read.csv(file.path(base_dir, "data", "go_enrichment.csv"),
                fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)

contrasts <- c("D55_vs_B55", "D55_vs_D0")
stopifnot(setequal(dat$contrast, contrasts),
          !anyDuplicated(dat[c("contrast", "term_id")]),
          all(is.finite(dat$GeneRatio)), all(dat$p.adjust > 0 & dat$p.adjust <= 1),
          max(abs(dat$neg_log10_p_adjust + log10(dat$p.adjust))) < 1e-10)

# The membership and background columns are available in the study GO workbook.
# Older plotting tables contain only the summary columns used by the figure.
if (all(c("geneID", "term_size", "input_OG_number", "universe_OG_number", "pvalue") %in% names(dat))) {
  members <- strsplit(dat$geneID, "/", fixed = TRUE)
  unique_counts <- vapply(members, function(ids) length(unique(ids)), integer(1))
  raw_p <- with(dat, phyper(Count - 1L, term_size, universe_OG_number - term_size,
                            input_OG_number, lower.tail = FALSE))
  stopifnot(all(lengths(members) == unique_counts), all(unique_counts == dat$Count),
            max(abs(dat$GeneRatio - dat$Count / dat$input_OG_number)) < 1e-10,
            max(abs(raw_p - dat$pvalue)) < 1e-12)
}

# Equal ratios are sorted first by adjusted P value, then by GO identifier.
dat <- dat[order(match(dat$contrast, contrasts), -dat$GeneRatio, dat$p.adjust, dat$term_id), ]
dat$display_rank <- ave(seq_len(nrow(dat)), dat$contrast, FUN = seq_along)
make_panel <- function(d, breaks_x, limits_x, count_breaks) {
  labels <- gsub(" / ", "\n", d$term_wrapped, fixed = TRUE)
  missing_labels <- is.na(labels) | labels == ""
  labels[missing_labels] <- d$term_name[missing_labels]
  d$display_label <- factor(labels, levels = rev(labels))

  ggplot(d, aes(GeneRatio, display_label)) +
    geom_point(aes(size = Count, fill = neg_log10_p_adjust), shape = 21,
               colour = "#353535", stroke = 0.28, alpha = 0.90) +
    scale_fill_gradientn(colours = c("#174799", "#B80D80", "#E51E19"),
                         name = expression(-log[10](P.adjust))) +
    scale_size_area(name = "Count", max_size = 3.6, breaks = count_breaks) +
    scale_x_continuous(limits = limits_x, breaks = breaks_x, expand = c(0, 0)) +
    guides(
      fill = guide_colourbar(order = 1, theme = theme(
        legend.key.height = grid::unit(13.5, "mm"), legend.key.width = grid::unit(2, "mm"))),
      size = guide_legend(order = 2, override.aes = list(fill = "grey75", alpha = 1))
    ) +
    labs(x = "GeneRatio", y = "Biological process", title = unique(d$comparison_label)) +
    theme_classic(base_size = 6.8, base_family = "Arial") +
    theme(panel.border = element_rect(fill = NA, linewidth = 0.3),
          axis.line = element_blank(), axis.text = element_text(colour = "black", size = 6.2),
          axis.title.y = element_text(face = "bold"),
          plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
          legend.position = "inside", legend.position.inside = c(0.79, 0.22),
          legend.background = element_rect(fill = NA, colour = NA),
          legend.title = element_text(size = 5.7), legend.text = element_text(size = 5.8),
          legend.key.height = grid::unit(2.1, "mm"), legend.key.width = grid::unit(2.5, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.spacing.y = grid::unit(1, "mm"), legend.box.spacing = grid::unit(0, "mm"),
          plot.margin = margin(2, 2, 2, 2))
}
p_a <- make_panel(dat[dat$contrast == contrasts[1], ], c(.05, .10, .15), c(.008, .187), c(20, 40, 60))
p_b <- make_panel(dat[dat$contrast == contrasts[2], ], c(.1, .2, .3), c(.02, .302), c(50, 100))
fig <- (p_a | p_b) + plot_layout(widths = c(1.05, 1)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.margin = margin(2, 24, 2, 15))) &
  theme(plot.tag = element_text(size = 8))

# Match the width-to-height ratio of the manuscript panel.
stem <- file.path(out_dir, "Figure_S22")
width_mm <- 183
height_mm <- width_mm * 996 / 2068
ggsave(paste0(stem, ".svg"), fig, device = svglite::svglite, width = width_mm, height = height_mm,
       units = "mm", bg = "white")
ggsave(paste0(stem, ".pdf"), fig, device = grDevices::cairo_pdf, family = "Arial",
       width = width_mm, height = height_mm, units = "mm", bg = "white")
ggsave(paste0(stem, ".png"), fig, device = ragg::agg_png, dpi = 450,
       width = width_mm, height = height_mm, units = "mm", bg = "white")
write.csv(dat, file.path(out_dir, "plotted_values.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
