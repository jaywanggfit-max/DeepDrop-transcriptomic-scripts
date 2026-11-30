# Figure 6e. KEGG enrichment for Sphingopyxis (55 MPa droplet versus bulk).
required <- c("ggplot2", "scales", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages(library(ggplot2))

script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(script)) dirname(normalizePath(sub("^--file=", "", script[1]))) else getwd()
output <- file.path(root, "output")
dir.create(output, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(output, name), row.names = FALSE)
pathways <- read.csv(file.path(root, "data", "enrichment_results.csv"), check.names = FALSE)
stopifnot(nrow(pathways) >= 7, !anyDuplicated(pathways$term_id),
          all(pathways$strain == "Sphingopyxis"), all(pathways$contrast == "D55_vs_B55"),
          all(is.finite(pathways$GeneRatio)), all(pathways$p.adjust > 0 & pathways$p.adjust <= 1))

# Each hit is a distinct OG. Use the supplied full-analysis adjusted P values.
hit_lists <- strsplit(pathways$geneID, "/", fixed = TRUE)
checks <- with(pathways, data.frame(
  term_id, GeneRatio_error = GeneRatio - Count / input_OG_number,
  pvalue_error = pvalue - phyper(Count - 1, term_size, universe_OG_number - term_size,
                                 input_OG_number, lower.tail = FALSE),
  gene_count_matches = lengths(lapply(hit_lists, unique)) == Count
))
stopifnot(max(abs(checks$GeneRatio_error)) < 1e-12, max(abs(checks$pvalue_error)) < 1e-12,
          all(checks$gene_count_matches))
save_table(checks, "arithmetic_validation.csv")

# Resolve ties by raw P, then KEGG ID; keep the unrounded values for ranking and plotting.
pathways$GeneRatio_tie_group <- round(pathways$GeneRatio, 12)
ranked <- pathways[with(pathways, order(-GeneRatio, pvalue, term_id, method = "radix")), ]
ranked$selection_rank <- seq_len(nrow(ranked))
ranked$selected_for_plot <- ranked$selection_rank <= 7L
ranked$GeneRatio_tied <- with(ranked, duplicated(GeneRatio_tie_group) |
                                        duplicated(GeneRatio_tie_group, fromLast = TRUE))
selected <- ranked[ranked$selected_for_plot, ]
save_table(ranked, "all_terms_ranked.csv")
save_table(ranked[ranked$GeneRatio_tied, ], "GeneRatio_tie_resolution.csv")
save_table(selected, "selected_top_seven.csv")

selected$term_name <- factor(selected$term_name, levels = rev(selected$term_name))
wrap_label <- function(labels) {
  # Short manuscript labels; result tables retain the full KEGG names and IDs.
  short_names <- c("Cationic antimicrobial peptide (CAMP) resistance" = "CAMP resistance",
                   "Ubiquinone and other terpenoid-quinone biosynthesis" = "Terpenoid-quinone biosynthesis")
  use_short <- labels %in% names(short_names)
  labels[use_short] <- unname(short_names[labels[use_short]])
  vapply(labels, function(label) paste(strwrap(label, width = 27), collapse = "\n"), character(1))
}
ratio_breaks <- function(limits) {
  ticks <- scales::breaks_extended(n = 4)(limits)
  ticks[ticks > 0]
}
# Span all supplied pathway scores using integer endpoints for the colour key.
score_max <- max(1, ceiling(max(-log10(pathways$p.adjust))))
score_limits <- c(0, score_max)
tick_step <- max(1, ceiling(score_max / 10))
labelled_scores <- c(0, ceiling(score_max / 2), score_max)
score_breaks <- sort(unique(c(seq(0, score_max, by = tick_step), labelled_scores)))
score_labels <- ifelse(score_breaks %in% labelled_scores, as.character(score_breaks), "")

count_breaks <- function(limits) {
  ticks <- pretty(limits, n = 4)
  ticks[ticks > 0 & ticks <= max(limits)]
}
figure <- ggplot(selected, aes(GeneRatio, term_name)) +
  geom_point(aes(size = Count, fill = -log10(p.adjust)), shape = 21,
             colour = "#2F2F2F", stroke = .32, alpha = .92) +
  scale_y_discrete(labels = wrap_label, expand = expansion(add = .55)) +
  scale_size_area(max_size = 2.75, limits = c(0, max(selected$Count)), breaks = count_breaks) +
  scale_fill_gradient(low = "blue", high = "red", limits = score_limits,
                      breaks = score_breaks, labels = score_labels) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .12)), breaks = ratio_breaks,
                     labels = scales::label_number(accuracy = .01)) +
  labs(title = unique(selected$strain), x = "GeneRatio", y = NULL, size = "Count",
       fill = expression(-log[10](adj.~italic(P)))) +
  guides(
    fill = guide_colourbar(
      order = 1, direction = "horizontal", reverse = TRUE, alpha = .92,
      display = "gradient", nbin = 256,
      theme = theme(
        legend.title = element_text(margin = margin(r = 9)),
        legend.key.width = grid::unit(23, "mm"), legend.key.height = grid::unit(1.72, "mm"),
        legend.frame = element_rect(fill = NA, colour = "#333333", linewidth = 0.31),
        legend.ticks = element_line(colour = "#333333", linewidth = 0.23),
        legend.ticks.length = grid::unit(c(0, -0.62), "mm"), legend.text.position = "top",
        legend.text = element_text(colour = "#252525", size = 7.1, margin = margin(b = 2.8))
      )
    ),
    size = guide_legend(order = 2, nrow = 1, direction = "horizontal",
      override.aes = list(fill = "#C1C1C1", alpha = 1),
      theme = theme(legend.text.position = "top", legend.key.width = grid::unit(3.75, "mm"),
                    legend.key.height = grid::unit(2.9, "mm")))
  ) +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(
    panel.widths = grid::unit(33.5, "mm"), panel.heights = grid::unit(39.6, "mm"),
    panel.border = element_rect(fill = NA, colour = "#383838", linewidth = .28),
    panel.grid.major.x = element_line(colour = "#DADADA", linewidth = .17),
    axis.line = element_blank(), axis.ticks = element_line(linewidth = .25),
    axis.ticks.length = grid::unit(.8, "mm"),
    axis.text = element_text(colour = "#292929", size = 8.15),
    axis.text.y = element_text(lineheight = .82, margin = margin(r = 1.5)),
    axis.title.x = element_text(size = 8.45, face = "bold", margin = margin(t = 1)),
    plot.title = element_text(face = "italic", size = 9.15, hjust = .5, margin = margin(b = 1)),
    legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal",
    legend.location = "plot", legend.justification.top = "right", legend.title.position = "left",
    legend.title = element_text(size = 7.2, margin = margin(r = 3)),
    legend.text = element_text(size = 6.7, margin = margin(b = .4)),
    legend.key.spacing.x = grid::unit(.25, "mm"), legend.spacing.x = grid::unit(4.7, "mm"),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.8, "mm"),
    plot.margin = margin(1.2, 1.5, 1.2, 1.4, "mm")
  )


write_tiff <- function(filename, width, height, bg) {
  ragg::agg_tiff(filename, width = width, height = height, units = "in", res = 600,
                 background = bg, compression = "lzw")
}
devices <- list(pdf = grDevices::cairo_pdf, svg = svglite::svglite, png = ragg::agg_png, tiff = write_tiff)
for (ext in names(devices)) {
  ggsave(file.path(output, paste0("Figure_6e.", ext)), figure, width = 82, height = 64,
         units = "mm", device = devices[[ext]], dpi = 600, bg = "white")
}

# Compare the independent, completed selection to the reference panel.
reference <- read.csv(file.path(root, "data", "manuscript_terms.csv"))
ids <- sort(union(reference$term_id, selected$term_id))
comparison <- data.frame(term_id = ids, in_manuscript = ids %in% reference$term_id,
                         in_selected_top7 = ids %in% selected$term_id)
save_table(comparison, "manuscript_selection_comparison.csv")
summary <- with(comparison, data.frame(n_supplied = nrow(pathways), n_selected = nrow(selected),
  n_shared = sum(in_manuscript & in_selected_top7), n_added = sum(!in_manuscript & in_selected_top7),
  n_removed = sum(in_manuscript & !in_selected_top7), selected_FDR_below_0p05 = sum(selected$p.adjust < .05)))
save_table(summary, "selection_summary.csv")
capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
