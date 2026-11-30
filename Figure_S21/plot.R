required_packages <- c("ggplot2", "dplyr", "patchwork", "scales", "svglite", "ragg")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(scales)
})

get_base_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
base_dir <- get_base_dir()

data_dir <- file.path(base_dir, "data")
out_dir <- file.path(base_dir, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw_file <- file.path(data_dir, "kegg_dotplot_latest_raw.tsv")
plot_file <- file.path(out_dir, "kegg_dotplot.csv")
qa_file <- file.path(out_dir, "kegg_dotplot_update_QA.tsv")

if (!file.exists(raw_file)) {
  stop("Cannot find raw data file: ", raw_file)
}

# The supplied TSV has one header per comparison and blank separator rows.
lines <- readLines(raw_file, warn = FALSE, encoding = "UTF-8")
lines <- lines[nzchar(trimws(lines))]
raw <- read.delim(text = paste(lines[c(TRUE, lines[-1] != lines[1])], collapse = "\n"),
                  check.names = FALSE, stringsAsFactors = FALSE, quote = "")
names(raw)[names(raw) == "-lg(p.adjust)"] <- "neg_log10_p_adjust"

label_map <- c(
  "D55_vs_B55" = "KEGG enrichment: 55D vs 55B",
  "D55_vs_D0" = "KEGG enrichment: 55D vs 0D"
)
contrast_order <- names(label_map)
stopifnot(setequal(raw$contrast, contrast_order))

plot_data <- raw %>%
  mutate(
    input_order = row_number(),
    GeneRatio = as.numeric(GeneRatio),
    Count = as.integer(Count),
    pvalue = as.numeric(pvalue),
    p.adjust = as.numeric(p.adjust),
    neg_log10_p_adjust = as.numeric(neg_log10_p_adjust),
    comparison_label = unname(label_map[contrast])
  ) %>%
  group_by(contrast) %>%
  arrange(desc(GeneRatio), input_order, .by_group = TRUE) %>%
  mutate(plot_rank = row_number()) %>%
  ungroup() %>%
  mutate(contrast = factor(contrast, levels = contrast_order)) %>%
  arrange(contrast, plot_rank) %>%
  mutate(contrast = as.character(contrast)) %>%
  select(
    contrast, comparison_label, plot_rank, term_id, term_name,
    GeneRatio, Count, pvalue, p.adjust, neg_log10_p_adjust, geneID
  )

stopifnot(!anyDuplicated(plot_data[c("contrast", "term_id")]),
          all(is.finite(plot_data$GeneRatio) & plot_data$GeneRatio >= 0 & plot_data$GeneRatio <= 1),
          all(plot_data$p.adjust > 0 & plot_data$p.adjust <= 1))
log_p_error <- max(abs(-log10(plot_data$p.adjust) - plot_data$neg_log10_p_adjust))
if (!is.finite(log_p_error) || log_p_error > 1e-4) {
  stop("Provided -log10(p.adjust) values do not match p.adjust within tolerance.")
}

members <- strsplit(plot_data$geneID, "/", fixed = TRUE)
unique_counts <- vapply(members, function(ids) length(unique(ids)), integer(1))
counts_match <- all(unique_counts == plot_data$Count)
stopifnot(counts_match, all(lengths(members) == unique_counts))

write.csv(plot_data, plot_file, row.names = FALSE, quote = TRUE)

qa <- plot_data %>%
  group_by(contrast, comparison_label) %>%
  summarise(
    rows = n(),
    min_GeneRatio = min(GeneRatio),
    max_GeneRatio = max(GeneRatio),
    min_p_adjust = min(p.adjust),
    max_p_adjust = max(p.adjust),
    .groups = "drop"
  )
write.table(qa, qa_file, sep = "\t", quote = FALSE, row.names = FALSE)

figure_theme <-
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      axis.title = element_text(size = 7, face = "bold"),
      axis.text = element_text(size = 6.2, colour = "black"),
      legend.title = element_text(size = 5.8, face = "bold"),
      legend.text = element_text(size = 6.0, colour = "black"),
      plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
      panel.border = element_rect(fill = NA, linewidth = 0.35, colour = "black"),
      panel.grid = element_blank()
    )

x_label <- function(x) ifelse(abs(x) < 1e-9, "0", sprintf("%.2f", x))

make_panel <- function(panel_df) {
  panel_df <- panel_df %>%
    arrange(desc(GeneRatio), plot_rank) %>%
    mutate(term_name = factor(term_name, levels = rev(term_name)))

  fill_range <- range(panel_df$neg_log10_p_adjust)
  fill_breaks <- scales::breaks_width(1)(fill_range)
  fill_breaks <- fill_breaks[fill_breaks >= fill_range[1] & fill_breaks <= fill_range[2]]
  if (!length(fill_breaks)) fill_breaks <- mean(fill_range)
  ggplot(panel_df, aes(GeneRatio, term_name)) +
    figure_theme +
    geom_point(
      aes(size = Count, fill = neg_log10_p_adjust),
      shape = 21,
      colour = "black",
      stroke = 0.28,
      alpha = 0.90
    ) +
    scale_x_continuous(
      limits = c(0, 0.10),
      breaks = seq(0, 0.10, by = 0.02),
      labels = x_label,
      expand = expansion(mult = c(0.02, 0.04))
    ) +
    scale_fill_gradientn(
      colours = c("#174799", "#B80D80", "#E51E19"),
      limits = fill_range,
      breaks = fill_breaks,
      labels = sprintf("%.1f", fill_breaks),
      name = expression("-log"[10] * "(P.adjust)")
    ) +
    scale_size_continuous(
      range = c(1.4, 4.0),
      limits = c(0, 50),
      breaks = c(10, 20, 30, 40),
      name = "Count"
    ) +
    guides(
      fill = guide_colourbar(
        order = 1,
        title.position = "top",
        title.hjust = 0.5,
        barwidth = unit(0.13, "in"),
        barheight = unit(2.7 * max(1, diff(fill_range)), "mm"),
        ticks = TRUE,
        frame.colour = "black"
      ),
      size = guide_legend(
        order = 2,
        title.position = "top",
        keywidth = unit(0.38, "cm"),
        keyheight = unit(0.28, "cm"),
        override.aes = list(fill = "#B8B8B8", colour = "#666666", alpha = 1)
      )
    ) +
    scale_y_discrete(labels = scales::label_wrap(32)) +
    labs(x = "GeneRatio", y = "KEGG pathway", title = unique(panel_df$comparison_label)) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.65, 0.025),
      legend.justification = c(0, 0),
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = unit(1.2, "mm"),
      legend.key.height = unit(0.28, "cm"),
      legend.key.width = unit(0.38, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      axis.text.y = element_text(size = 6.3),
      plot.margin = margin(3, 7, 3, 4)
    )
}

p_a <- make_panel(filter(plot_data, contrast == contrast_order[1]))
p_b <- make_panel(filter(plot_data, contrast == contrast_order[2]))

p <- (p_a | p_b) +
  plot_layout(widths = c(1.13, 1)) +
  plot_annotation(tag_levels = "a", theme = figure_theme + theme(plot.margin = margin(3, 25, 4, 17))) &
  theme(
    plot.tag = element_text(size = 9, face = "plain", colour = "black"),
    plot.tag.position = c(0.01, 0.99)
  )

save_figure <- function(plot, stem, width_mm, height_mm, dpi = 450) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4

  svg_file <- file.path(out_dir, paste0(stem, ".svg"))
  pdf_file <- file.path(out_dir, paste0(stem, ".pdf"))
  png_file <- file.path(out_dir, paste0(stem, ".png"))

  svglite::svglite(svg_file, width = w, height = h)
  print(plot)
  dev.off()

  grDevices::cairo_pdf(pdf_file, width = w, height = h, family = "Arial")
  print(plot)
  dev.off()

  ragg::agg_png(png_file, width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()

  message("Saved processed data: ", plot_file)
  message("Saved QA summary: ", qa_file)
  message("Exported figure: ", png_file)
  message("Exported figure: ", svg_file)
  message("Exported figure: ", pdf_file)
}

save_figure(p, "Figure_S21", width_mm = 183, height_mm = 183 * 990 / 2068)

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
input_files <- list.files(data_dir, full.names = TRUE)
checksums <- data.frame(file = basename(input_files), md5 = unname(tools::md5sum(input_files)))
write.csv(checksums, file.path(out_dir, "input_checksums.csv"), row.names = FALSE)
validation <- data.frame(check = c("rows", "max_log_p_error", "gene_counts_match"),
                         value = c(nrow(plot_data), log_p_error, counts_match))
write.csv(validation, file.path(out_dir, "validation.csv"), row.names = FALSE)
