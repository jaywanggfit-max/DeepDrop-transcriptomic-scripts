.s19_rebuild_dir <- local({
  paths <- vapply(sys.frames(), function(x) {
    if (is.null(x$ofile)) "" else as.character(x$ofile)[1]
  }, character(1))
  paths <- paths[basename(paths) == "rebuild_matrix.R"]
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(paths)) {
    dirname(normalizePath(tail(paths, 1), mustWork = TRUE))
  } else if (length(args) && basename(sub("^--file=", "", args[1])) == "rebuild_matrix.R") {
    dirname(normalizePath(sub("^--file=", "", args[1]), mustWork = TRUE))
  } else {
    stop("Run or source rebuild_matrix.R by its file path.")
  }
})

rebuild_heatmap_matrix <- function(package_dir = .s19_rebuild_dir,
                                   write_output = TRUE, tolerance = 1e-10) {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("Install edgeR with BiocManager::install('edgeR').")
  input <- file.path(package_dir, "data")
  read_csv <- function(name) read.csv(file.path(input, name), check.names = FALSE,
                                     stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  sample_info <- read_csv("sample_annotation.csv")
  display <- read_csv("og_display_order.csv")
  mapping <- read_csv("counts/orthogroup_gene_members.csv")
  reference <- read_csv("heatmap_matrix.csv")
  stopifnot(all(c("sample", "strain", "condition") %in% names(sample_info)),
            all(c("cluster", "position_in_cluster", "orthofinder_orthogroup") %in% names(display)),
            all(c("strain", "gene_id", "orthofinder_orthogroup") %in% names(mapping)),
            names(reference)[1] == "orthofinder_orthogroup",
            !anyDuplicated(sample_info$sample), !anyDuplicated(display$orthofinder_orthogroup),
            !anyDuplicated(reference[[1]]),
            !anyDuplicated(paste(mapping$strain, mapping$gene_id, sep = ":")),
            !anyNA(mapping), !anyNA(sample_info[, c("sample", "strain", "condition")]))
  display <- display[order(as.numeric(display$cluster), as.numeric(display$position_in_cluster)), ]
  og_ids <- as.character(display$orthofinder_orthogroup)
  stopifnot(setequal(og_ids, reference[[1]]),
            setequal(sample_info$sample, names(reference)[-1]),
            setequal(unique(sample_info$strain), unique(mapping$strain)))
  target <- as.matrix(reference[match(og_ids, reference[[1]]), sample_info$sample, drop = FALSE])
  storage.mode(target) <- "double"
  rownames(target) <- og_ids
  stopifnot(all(is.finite(target)))
  expression <- matrix(0, length(og_ids), nrow(sample_info),
                       dimnames = list(og_ids, sample_info$sample))
  filters <- normalisation <- missing <- list()
  for (strain in unique(sample_info$strain)) {
    si <- sample_info[sample_info$strain == strain, , drop = FALSE]
    map <- mapping[mapping$strain == strain, , drop = FALSE]
    raw <- read.delim(file.path(input, "counts", paste0(strain, "_gene_counts.tsv")),
                      check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
    stopifnot("Gene" %in% names(raw), !anyDuplicated(raw$Gene), all(si$sample %in% names(raw)))
    missing[[strain]] <- map[!map$gene_id %in% raw$Gene, , drop = FALSE]
    map <- map[map$gene_id %in% raw$Gene, , drop = FALSE]
    gene_counts <- as.matrix(raw[match(map$gene_id, raw$Gene), si$sample, drop = FALSE])
    storage.mode(gene_counts) <- "double"
    stopifnot(all(is.finite(gene_counts)), all(gene_counts >= 0))
    counts <- round(rowsum(gene_counts, group = map$orthofinder_orthogroup, reorder = FALSE))
    y <- edgeR::DGEList(counts)
    keep <- edgeR::filterByExpr(y, group = factor(si$condition))
    present <- rownames(y)
    retained <- present[keep]
    low <- present[!keep]
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- edgeR::calcNormFactors(y, method = "TMM")
    available <- intersect(og_ids, retained)
    expression[available, si$sample] <- log2(edgeR::cpm(y, log = FALSE)[available, , drop = FALSE] + 1)
    filters[[strain]] <- data.frame(
      strain = strain, samples = nrow(si), count_OGs = nrow(counts), retained_OGs = length(retained),
      filtered_OGs = length(low), heatmap_retained_OGs = length(available),
      heatmap_absent_OGs = sum(!og_ids %in% present),
      heatmap_filtered_OGs = sum(og_ids %in% low),
      absent_zero_fill_cells = sum(!og_ids %in% present) * nrow(si),
      filtered_zero_fill_cells = sum(og_ids %in% low) * nrow(si))
    normalisation[[strain]] <- data.frame(strain = strain, sample = si$sample,
      library_size = y$samples$lib.size, TMM_factor = y$samples$norm.factors)
  }
  row_sd <- apply(expression, 1, stats::sd)
  stopifnot(all(is.finite(row_sd)), all(row_sd > 0))
  rebuilt <- sweep(sweep(expression, 1, rowMeans(expression), "-"), 1, row_sd, "/")
  difference <- rebuilt - target
  maximum_error <- max(abs(difference))
  if (!is.finite(maximum_error) || maximum_error > tolerance) {
    stop(sprintf("Rebuilt matrix differs from the reference: maximum absolute error %.12g (tolerance %.12g).",
                 maximum_error, tolerance))
  }
  if (write_output) {
    output <- file.path(package_dir, "output")
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    write.csv(data.frame(orthofinder_orthogroup = rownames(rebuilt), rebuilt, check.names = FALSE),
              file.path(output, "rebuilt_heatmap_matrix.csv"), row.names = FALSE)
    write.csv(do.call(rbind, filters), file.path(output, "count_filtering_summary.csv"), row.names = FALSE)
    write.csv(do.call(rbind, normalisation), file.path(output, "count_normalisation_factors.csv"), row.names = FALSE)
    write.csv(do.call(rbind, missing), file.path(output, "unmeasured_member_genes.csv"), row.names = FALSE)
    write.csv(data.frame(orthogroups = nrow(rebuilt), samples = ncol(rebuilt), cells = length(rebuilt),
                         maximum_absolute_error = maximum_error,
                         RMSE = sqrt(mean(difference^2)), tolerance = tolerance,
                         all_cells_match = maximum_error <= tolerance,
                         edgeR_version = as.character(utils::packageVersion("edgeR"))),
              file.path(output, "matrix_rebuild_validation.csv"), row.names = FALSE)
  }
  message(sprintf("Rebuilt %d orthogroups x %d samples; maximum absolute error %.3g.",
                  nrow(rebuilt), ncol(rebuilt), maximum_error))
  rebuilt
}

if (sys.nframe() == 0L) invisible(rebuild_heatmap_matrix())
