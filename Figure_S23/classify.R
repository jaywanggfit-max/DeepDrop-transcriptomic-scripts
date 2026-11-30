# Assign one functional category to each orthogroup using the Fig. 6i inclusion,
# exclusion and priority rules. Differential expression is evaluated separately.
classify_s23_orthogroups <- function(annotation_file) {
  if (!requireNamespace("stringr", quietly = TRUE)) {
    stop("Install the R package stringr to run the Fig. 6i classification rules.")
  }
  raw <- utils::read.delim(annotation_file, colClasses = "character",
                           check.names = FALSE, quote = "", na.strings = NULL,
                           comment.char = "", stringsAsFactors = FALSE)
  annotation_fields <- c(
    "OG_gene_symbol", "representative_name", "representative_product",
    "representative_Preferred_name", "ko_terms", "pathway_ids", "pathway_names", "go_terms"
  )
  stopifnot(all(c("orthofinder_orthogroup", annotation_fields) %in% names(raw)),
            !anyDuplicated(raw$orthofinder_orthogroup),
            all(nzchar(raw$orthofinder_orthogroup)))
  clean_chr <- function(x) ifelse(is.na(x), "", as.character(x))
  raw$gene <- tolower(raw$OG_gene_symbol)
  raw$ko_s <- paste0(";", clean_chr(raw$ko_terms), ";")
  raw$pathway_s <- paste0(";", clean_chr(raw$pathway_ids), ";")
  raw$annotation_l <- tolower(do.call(paste, c(lapply(raw[annotation_fields], clean_chr),
                                                list(sep = " | "))))
  str_detect <- stringr::str_detect

  membrane_symbols <- c(
    "bepa", "bama", "bamb", "bamc", "bamd", "bame",
    "pal", "tola", "tolb", "tolq", "tolr",
    "lola", "lolb", "lolc", "lold", "lole", "lolc_e",
    "cfa", "pgpa", "pgpb", "pgpc", "cls", "clsa", "clsb",
    "cdsa", "pssa", "psd", "plsc", "plsb", "plsy", "lgt", "lspa", "lnt"
  )
  membrane_ko <- ";(K01423|K03634|K03640|K03641|K01095|K00574|K17713);"
  membrane_hit <- raw$gene %in% membrane_symbols |
    str_detect(raw$ko_s, membrane_ko) |
    str_detect(
      raw$annotation_l,
      paste(
        "tol-pal",
        "peptidoglycan-associated lipoprotein",
        "outer membrane lipoprotein chaperone",
        "lipoprotein-releasing system",
        "beta-barrel assembly",
        "\\bbam[a-e]\\b",
        "phosphatidylglycerophosphatase",
        "cyclopropane-fatty-acyl-phospholipid synthase",
        sep = "|"
      )
    )
  membrane_exclude <- str_detect(
    raw$annotation_l,
    paste(
      "porin",
      "tonb-dependent",
      "antiporter",
      "efflux",
      "phosphate-selective",
      "outer membrane receptor",
      "nutrient uptake",
      sep = "|"
    )
  )
  membrane_hit <- membrane_hit & !membrane_exclude

  ros_symbols <- c(
    "kate", "katg", "soda", "sodb", "sodc",
    "ahpc", "ahpf", "prx", "bcp", "btue", "gpo",
    "osmc", "ohra", "ohr", "tpx"
  )
  ros_hit <- raw$gene %in% ros_symbols |
    str_detect(
      raw$annotation_l,
      paste(
        "catalase",
        "superoxide dismutase",
        "peroxiredoxin",
        "alkyl hydroperoxide reductase",
        "organic hydroperoxide resistance",
        "glutathione peroxidase",
        "thiol peroxidase",
        sep = "|"
      )
    )
  ros_exclude <- str_detect(
    raw$annotation_l,
    paste(
      "transcriptional regulator",
      "\\bregulator\\b",
      "\\bdps\\b",
      "ferritin",
      "methionine sulfoxide",
      "\\bmsra\\b",
      "\\bmsrb\\b",
      "rubrerythrin",
      "glutaredoxin",
      "thioredoxin reductase",
      "cytochrome c-type biogenesis",
      "\\bccmg\\b",
      "\\btrna\\b",
      "threonylcarbamoyladenosine",
      sep = "|"
    )
  )
  ros_hit <- ros_hit & !ros_exclude

  flagellar_hit <- str_detect(raw$gene, "^(flg[b-l]|fli[cdefghijklmnopqrst]|flh[ab]|mot[ab])$") |
    str_detect(raw$pathway_s, ";map02040;")
  flagellar_hit <- flagellar_hit & !str_detect(raw$gene, "^(che|aer)")

  proteostasis_symbols <- c(
    "groes", "groel", "dnak", "dnaj", "grpe", "htpg",
    "clpa", "clpb", "clpp", "clpx", "lon", "ftsh",
    "hslu", "hslv", "hslo", "htpx", "degp", "mucd",
    "slpa", "fkp", "fkpa", "fkpb", "dsba", "dsbc",
    "ybbn", "hflk", "hflc", "ppia", "ppib", "ppic", "ppid"
  )
  proteostasis_hit <- raw$gene %in% proteostasis_symbols |
    str_detect(
      raw$annotation_l,
      paste(
        "co-chaperone groes",
        "chaperonin groel",
        "molecular chaperone",
        "atp-dependent.*protease",
        "lon protease",
        "clp protease",
        "hsluv",
        "heat shock.*protease",
        "serine protease do",
        "peptidyl-prolyl.*isomerase",
        "thiol:disulfide interchange",
        "protein disulfide isomerase",
        sep = "|"
      )
    )
  proteostasis_exclude <- str_detect(
    raw$annotation_l,
    "dj-1/pfpi|\\bhcha\\b|generic peptidase|metalloprotease$"
  )
  proteostasis_hit <- proteostasis_hit & !proteostasis_exclude

  osmo_symbols <- c(
    "ecta", "ectb", "ectc", "ectd", "beta", "betb", "bett", "betl",
    "proi", "prop", "prov", "prow", "prox", "opua", "opub", "opuc", "opud",
    "mscl", "msck", "mscs", "yggb"
  )
  osmo_hit <- raw$gene %in% osmo_symbols |
    str_detect(
      raw$annotation_l,
      paste(
        "ectoine",
        "hydroxyectoine",
        "glycine betaine",
        "choline dehydrogenase",
        "betaine aldehyde dehydrogenase",
        "osmoprotectant",
        "compatible solute",
        "mechanosensitive channel",
        sep = "|"
      )
    )
  osmo_exclude <- str_detect(
    raw$annotation_l,
    "transcriptional regulator|\\bbeti\\b|antiporter|\\bnha\\b|\\bpha[a-z]\\b|\\bmnh[a-z]\\b|\\bcvra\\b"
  )
  osmo_hit <- osmo_hit & !osmo_exclude

  resp_ko <- paste0(
    ";(K0033[0-9]|K00340|K0034[67]|K00239|K0024[0-2]|",
    "K0040[4-7]|K0041[1-3]|K0042[56]|K0227[4-6]|K0229[7-9]|",
    "K02300|K0210[8-9]|K0211[0-5]);"
  )
  respiration_hit <- str_detect(
    raw$gene,
    "^(cco(no|[nopq])|cox(ac|[abc])|cyd[ab]|cyo[ad]|pet[abc]|sdh[abcd]|nuo[hijk]|nqr[ab]|atp[a-h])$"
  ) | str_detect(raw$ko_s, resp_ko)

  translation_hit <- (
    str_detect(raw$gene, "^(rps|rpl|rpm)[a-z0-9]+$") |
      raw$gene %in% c(
        "infa", "infb", "infc", "fusa", "tuf", "tufa", "tufb", "tsf",
        "efp", "prfa", "prfb", "prfc", "frr", "lepa", "fmt"
      ) |
      str_detect(
        raw$annotation_l,
        paste(
          "map03010",
          "ribosomal protein",
          "translation initiation factor",
          "translation elongation factor",
          "elongation factor p",
          "ribosome recycling factor",
          "peptide chain release factor",
          sep = "|"
        )
      )
  ) & !str_detect(
    raw$annotation_l,
    "transcription elongation|grea/greb|release factor.*methyltransferase"
  )

  # Column order is the Fig. 6i priority order. The first matching rule wins.
  hits <- cbind(
    "Membrane maintenance" = membrane_hit,
    "ROS removal" = ros_hit,
    "Flagellar assembly" = flagellar_hit,
    "Proteostasis" = proteostasis_hit,
    "Osmoregulation" = osmo_hit,
    "Aerobic respiration" = respiration_hit,
    "Translation / ribosome" = translation_hit
  )
  stopifnot(!anyNA(hits))
  strict_module <- rep("Other", nrow(raw))
  matched <- rowSums(hits) > 0
  strict_module[matched] <- colnames(hits)[max.col(hits[matched, , drop = FALSE],
                                                   ties.method = "first")]
  display_modules <- c("Membrane maintenance", "ROS removal", "Flagellar assembly",
                       "Proteostasis", "Osmoregulation", "Aerobic respiration")
  data.frame(orthofinder_orthogroup = raw$orthofinder_orthogroup,
             OG_gene_symbol = raw$OG_gene_symbol,
             strict_module = strict_module,
             s23_functional_category = ifelse(strict_module %in% display_modules,
                                              strict_module, "Other"),
             stringsAsFactors = FALSE)
}

# Running this file independently refreshes the auditable mapping delivered with
# the figure. Sourcing it from the plotting script only defines the function.
if (sys.nframe() == 0L) {
  path_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", path_argument[[1L]])))
  data_dir <- file.path(script_dir, "data")
  result <- classify_s23_orthogroups(file.path(data_dir, "orthogroup_annotations.tsv"))
  utils::write.csv(result, file.path(data_dir, "module_assignments.csv"), row.names = FALSE)
}
