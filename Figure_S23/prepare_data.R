# Rebuild both S23 plot tables and classify every OG from the bundled inputs.
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else getwd()
source(file.path(root, "classify.R"), local = TRUE)

read_strings <- function(path) {
  read.csv(file.path(root, path), check.names = FALSE, stringsAsFactors = FALSE,
           colClasses = "character", na.strings = character(0), fileEncoding = "UTF-8")
}

write_csv <- function(frame, path) {
  write.table(frame, file = file.path(root, path), sep = ",", row.names = FALSE,
              col.names = TRUE, quote = TRUE, qmethod = "double", na = "",
              fileEncoding = "UTF-8", eol = "\n")
}

point_key <- function(frame) {
  paste(frame$strain, frame$contrast, frame$orthofinder_orthogroup, sep = "|")
}

stats <- read_strings("inputs/volcano_statistics.csv")
positions <- read_strings("inputs/selected_label_positions.csv")
assignments <- classify_s23_orthogroups(file.path(root, "data", "orthogroup_annotations.tsv"))
by_og <- match(stats$orthofinder_orthogroup, assignments$orthofinder_orthogroup)
panels <- c(D55_vs_B55 = "a", D55_vs_D0 = "b", B55_vs_B0 = "c")
strains <- c("Halomonas", "Psychrobacter", "Aequorivita", "Sphingopyxis")
stopifnot(!anyNA(by_og), !anyDuplicated(assignments$orthofinder_orthogroup),
          all(stats$contrast %in% names(panels)), all(stats$strain %in% strains),
          !anyDuplicated(point_key(stats)), !anyDuplicated(point_key(positions)),
          setequal(unique(stats$orthofinder_orthogroup), assignments$orthofinder_orthogroup))
# Keep the source strings for all statistical outputs. Numeric conversion is for validation only.
is_de <- tolower(stats$is_deg_by_threshold) == "true"
stopifnot(all(is_de == (as.numeric(stats$FDR) < 0.05 & abs(as.numeric(stats$logFC)) > 1)))
stats$panel <- unname(panels[stats$contrast])
stats$module_for_plot <- ifelse(is_de, assignments$s23_functional_category[by_og], "Other")
fields <- c("panel", "comparison_label", "strain", "contrast", "orthofinder_orthogroup",
            "OG_gene_symbol", "logFC", "FDR", "minus_log10_FDR", "is_deg_by_threshold",
            "DEG_direction", "module_for_plot", "label_for_plot")
stats <- stats[order(stats$panel, match(stats$strain, strains), stats$orthofinder_orthogroup), fields]

# Take one representative per nonempty strain/contrast/module group. The first
# two rank keys are numeric, so negative fold changes compete by magnitude too.
module_order <- c("Proteostasis", "Membrane maintenance", "ROS removal",
                  "Flagellar assembly", "Osmoregulation", "Aerobic respiration")
eligible <- stats[stats$module_for_plot %in% module_order, , drop = FALSE]
# Highlight the stated module directions only in the 55 MPa droplet vs bulk
# comparison. In b/c both signs remain eligible. This filter affects labels only.
panel_a_sign <- c("Membrane maintenance" = 1L, "ROS removal" = 1L,
                  "Proteostasis" = 1L, "Osmoregulation" = 1L,
                  "Flagellar assembly" = -1L, "Aerobic respiration" = -1L)
has_target_sign <- sign(as.numeric(eligible$logFC)) == unname(panel_a_sign[eligible$module_for_plot])
stopifnot(!anyNA(has_target_sign))
eligible <- eligible[eligible$panel != "a" | has_target_sign, , drop = FALSE]
ranked <- eligible[order(eligible$panel, match(eligible$strain, strains),
                         match(eligible$module_for_plot, module_order),
                         -abs(as.numeric(eligible$logFC)), as.numeric(eligible$FDR),
                         eligible$orthofinder_orthogroup), , drop = FALSE]
labels <- ranked[!duplicated(ranked[c("contrast", "strain", "module_for_plot")]), , drop = FALSE]
labels$label <- labels$label_for_plot
use_symbol <- !nzchar(labels$label)
labels$label[use_symbol] <- labels$OG_gene_symbol[use_symbol]
use_og <- !nzchar(labels$label)
labels$label[use_og] <- labels$orthofinder_orthogroup[use_og]
# Resolve a species-specific symbol ambiguity without changing selection or modules.
overrides <- read_strings("inputs/display_name_overrides.csv")
label_key <- paste(labels$strain, labels$orthofinder_orthogroup)
override_key <- paste(overrides$strain, overrides$orthofinder_orthogroup)
stopifnot(!anyDuplicated(override_key))
override_index <- match(label_key, override_key)
use_override <- !is.na(override_index)
labels$label[use_override] <- overrides$label[override_index[use_override]]
# Archived anchors for the previous figure are used only to maintain the
# original axis ranges. The selected genes and new text anchors come from
# the current plotted data, including groups with a downregulated winner.
source(file.path(root, "position_labels.R"), local = TRUE)
positioned <- position_s23_labels(labels, stats, read_strings("inputs/volcano_statistics.csv"), positions)
ix <- match(point_key(labels), point_key(positioned))
stopifnot(length(ix) == nrow(positioned), !anyNA(ix), !anyDuplicated(ix))
labels$label_x <- positioned$label_x[ix]
labels$label_y <- positioned$label_y[ix]
stopifnot(all(is.finite(as.numeric(labels$label_x))), all(is.finite(as.numeric(labels$label_y))),
          identical(as.integer(table(stats$panel)), c(6096L, 6096L, 6096L)),
          all(c("a","b","c") %in% labels$panel),
          nrow(labels) == nrow(unique(eligible[c("contrast","strain","module_for_plot")])))

write_csv(assignments, "data/module_assignments.csv")
write_csv(stats, "data/volcano_points.csv")
write_csv(labels, "data/selected_labels.csv")
message(sprintf("Rebuilt %s orthogroup assignments, %s plot records and %s labels.",
                nrow(assignments), nrow(stats), nrow(labels)))
