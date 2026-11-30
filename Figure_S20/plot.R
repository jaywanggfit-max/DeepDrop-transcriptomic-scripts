# Supplementary Figure 20. Differential expression in droplets at 55 vs 0.1 MPa.
library(grid)
required <- c("VennDiagram", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

script_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
root <- script_dir()
output <- file.path(root, "output")
dir.create(output, showWarnings = FALSE)
read_input <- function(name) {
  read.csv(file.path(root, "data", name), fileEncoding = "UTF-8-BOM",
           check.names = FALSE, stringsAsFactors = FALSE)
}
membership <- read_input("og_membership.csv")
intersections <- read_input("total_intersections.csv")
totals <- read_input("strain_totals.csv")
strains <- c("Halomonas", "Psychrobacter", "Aequorivita", "Sphingopyxis")
short_names <- c("Halo.", "Psyc.", "Aequ.", "Sphi.")
stopifnot(!anyDuplicated(membership$orthofinder_orthogroup), !anyDuplicated(totals$strain),
          setequal(totals$strain, strains), !anyDuplicated(intersections$intersection_pattern),
          all(vapply(list(membership, intersections, totals), function(tab)
            identical(unique(tab$contrast), "D55_vs_D0"), logical(1))))
as_flags <- function(tab, suffix) {
  m <- vapply(strains, function(s) {
    x <- tolower(as.character(tab[[paste0(s, suffix)]]))
    stopifnot(all(x %in% c("true", "false")))
    x == "true"
  }, logical(nrow(tab)))
  m
}
region_keys <- function(m) apply(m, 1, function(row) paste(strains[row], collapse = "&"))
present <- as_flags(membership, "_present")
member_keys <- region_keys(present)
observed <- table(factor(member_keys, levels = intersections$intersection_pattern))
totals <- totals[match(strains, totals$strain), ]
# Keep the input order for tied counts, as in the manuscript.
idx <- order(-intersections$exclusive_total_intersection_size, seq_len(nrow(intersections)))
intersections <- intersections[idx, ]
included <- as_flags(intersections, "_included")
sizes <- intersections$exclusive_total_intersection_size
sets <- setNames(lapply(strains, function(s) membership$orthofinder_orthogroup[present[, s]]), strains)
stopifnot(nrow(intersections) == 2^length(strains) - 1L, identical(region_keys(included), intersections$intersection_pattern),
          identical(member_keys, gsub(";", "&", membership$member_strains, fixed = TRUE)),
          setequal(names(observed), intersections$intersection_pattern),
          all(as.integer(observed[intersections$intersection_pattern]) == sizes),
          sum(sizes) == nrow(membership), all(lengths(sets) == totals$total))
for (i in seq_along(strains)) {
  direction <- membership[[paste0(strains[i], "_direction")]]
  stopifnot(all((direction %in% c("up", "down")) == present[, i]),
            sum(direction == "up", na.rm = TRUE) == totals$up[i],
            sum(direction == "down", na.rm = TRUE) == totals$down[i])
}

# The ellipse order in draw.quad.venn is left, right, upper-left, upper-right.
vorder <- c("Halomonas", "Sphingopyxis", "Psychrobacter", "Aequorivita")
vsets <- sets[vorder]
areas <- setNames(as.list(unname(lengths(vsets))), paste0("area", 1:4))
for (k in 2:4) for (j in combn(4, k, simplify = FALSE)) {
  areas[[paste0("n", paste(j, collapse = ""))]] <- length(Reduce(intersect, vsets[j]))
}
venn_fill <- c(Halomonas = "#E79F65", Psychrobacter = "#70BBDC",
               Aequorivita = "#CDA3D7", Sphingopyxis = "#78E69E")
venn_line <- c(Halomonas = "#DBB9A2", Psychrobacter = "#689EC1",
               Aequorivita = "#E19DAD", Sphingopyxis = "#ABA5B0")
opacity <- c(Halomonas = .50, Psychrobacter = .60, Aequorivita = .60, Sphingopyxis = .40)
symbols <- c(Halomonas = "#F6BA7F", Psychrobacter = "#75B9DB",
             Aequorivita = "#D8A2C7", Sphingopyxis = "#51A68B")
make_venn <- function() {
  grDevices::pdf(NULL, width = 6, height = 6)
  on.exit(grDevices::dev.off())
  do.call(VennDiagram::draw.quad.venn, c(areas, list(
    category = unname(as.character(lengths(vsets))), fill = unname(venn_fill[vorder]),
    col = unname(venn_line[vorder]), alpha = 0.55, ind = FALSE, margin = 0.04)))
}
venn <- make_venn()
is_text <- vapply(venn, inherits, logical(1), "text")
polygons <- venn[!is_text]
texts <- venn[is_text]
stopifnot(length(polygons) == 8L, length(texts) == 19L,
          all(vapply(polygons, inherits, logical(1), "polygon")))
drawn_counts <- as.integer(vapply(texts[1:15], function(g) g$label, character(1)))
drawn_totals <- as.integer(vapply(texts[16:19], function(g) g$label, character(1)))
region_sets <- list(3L, c(3,4), 4L, c(1,3), c(1,3,4), 1:4, c(2,3,4), c(2,4),
                    1L, c(1,4), c(1,2,4), 1:3, c(2,3), 2L, c(1,2))
keys <- vapply(region_sets, function(i) paste(strains[strains %in% vorder[i]], collapse = "&"), character(1))
stopifnot(identical(drawn_counts, as.integer(observed[keys])),
          identical(drawn_totals, unname(lengths(vsets))))

# Original panel coordinates. Each VennDiagram ellipse is fitted to its panel
# bounds; labels are checked against the transformed polygons before export.
bounds <- rbind(Halomonas = c(717, 1057, 251, 567), Psychrobacter = c(789, 1128, 200, 516),
                Aequorivita = c(810, 1149, 200, 516), Sphingopyxis = c(881, 1221, 251, 567))
fit <- function(x, lo, hi) lo + (x - min(x)) / diff(range(x)) * (hi - lo)
poly_xy <- lapply(polygons[1:4], function(g) {
  s <- names(venn_fill)[match(toupper(g$gp$fill), toupper(venn_fill))]
  stopifnot(length(s) == 1L, !is.na(s))
  b <- bounds[s, ]
  # An affine transformation matches the tilt and bounds of the manuscript
  # ellipses while retaining the curves generated by draw.quad.venn.
  u <- fit(as.numeric(g$x), -1, 1)
  v <- fit(as.numeric(g$y), 1, -1)
  tilt <- if (s %in% c("Halomonas", "Psychrobacter")) 0.47 else -0.47
  native_tilt <- cor(u, v)
  u <- tilt * v + (u - native_tilt * v) * sqrt((1 - tilt^2) / (1 - native_tilt^2))
  list(strain = s, x = fit(u, b[1], b[2]), y = fit(v, b[3], b[4]))
})
names(poly_xy) <- vapply(poly_xy, function(p) p$strain, character(1))
# Find the intervals inside a polygon along a horizontal line.
crossings <- function(y, p) {
  i <- seq_along(p$x)
  j <- c(i[-1], 1L)
  hit <- (p$y[i] > y) != (p$y[j] > y)
  i <- i[hit]
  j <- j[hit]
  sort(p$x[i] + (y - p$y[i]) * (p$x[j] - p$x[i]) / (p$y[j] - p$y[i]))
}

# Place each count in the widest part of its exclusive intersection.
# The search grid spans the four fitted ellipses in page coordinates.
place_regions <- function(polys, keys) {
  outline <- do.call(rbind, lapply(polys, function(p) cbind(x = p$x, y = p$y)))
  xs <- seq(min(outline[, "x"]), max(outline[, "x"]), length.out = 150)
  ys <- seq(min(outline[, "y"]), max(outline[, "y"]), by = diff(xs)[1])
  candidates <- expand.grid(x = xs, y = ys)
  flags <- vapply(polys, function(p) {
    as.vector(vapply(ys, function(y) findInterval(xs, crossings(y, p)) %% 2L == 1L,
                     logical(length(xs))))
  }, logical(nrow(candidates)))
  region <- region_keys(flags)
  positions <- lapply(keys, function(key) {
    points <- candidates[region == key, , drop = FALSE]
    if (!nrow(points)) stop("No interior point found for ", key)
    clearance <- vapply(seq_len(nrow(points)), function(i) {
      min((outline[, "x"] - points$x[i])^2 + (outline[, "y"] - points$y[i])^2)
    }, numeric(1))
    points[which.max(clearance), , drop = FALSE]
  })
  do.call(rbind, positions)
}
region_positions <- place_regions(poly_xy[strains], keys)

# Use round, integer tick steps and retain the same page area as counts change.
axis_step <- function(peak, intervals) {
  target <- max(1, peak / intervals)
  magnitude <- 10 ^ floor(log10(target))
  candidates <- c(1, 1.5, 2, 2.5, 3, 4, 5, 7.5, 10) * magnitude
  min(candidates[candidates >= target & candidates == round(candidates)])
}

# Positions share a coordinate system so each column of dots aligns with its
# intersection bar and each strain row aligns with its two direction counts.
draw_panel <- function(venn_only, width_mm) {
  scope <- if (venn_only) c(683, 1245, 66, 591) else c(0, 1461, 0, 1167)
  dx <- scope[2] - scope[1]
  dy <- scope[4] - scope[3]
  x <- function(v) (v - scope[1]) / dx
  y <- function(v) (scope[4] - v) / dy
  point_size <- width_mm / 25.4 * 72 / dx
  stroke <- point_size * 96 / 72
  ink <- "#252525"
  line <- function(x0, y0, x1, y1, colour = ink, weight = 1.5, lty = 1) {
    grid.segments(x(x0), y(y0), x(x1), y(y1),
                  gp = gpar(col = colour, lwd = weight * stroke, lty = lty, lineend = "butt"))
  }
  box <- function(x0, y0, x1, y1, fill, border = NA, weight = 1.3) {
    grid.rect(x(x0), y(y0), (x1-x0)/dx, (y1-y0)/dy, just = c("left", "top"),
              gp = gpar(fill = fill, col = border, lwd = weight * stroke))
  }
  label <- function(x0, y0, value, size = 25, just = "centre", face = "plain", rot = 0) {
    grid.text(value, x(x0), y(y0), just = just, rot = rot,
              gp = gpar(col = ink, fontfamily = "Arial", fontface = face,
                        fontsize = size * point_size, lineheight = 1))
  }
  dot <- function(x0, y0, fill, border = NA) {
    grid.circle(x(x0), y(y0), r = unit(9.8/dx, "npc") * dx/min(dx,dy),
                gp = gpar(fill = fill, col = border, lwd = 1.4 * stroke))
  }
  grid.newpage()
  if (!venn_only) {
    label(27, 39, "DeepDrop 55 MPa vs Droplet 0.1 MPa", size = 46, just = "left")
    centres <- seq(430.5, 1243.5, length.out = nrow(intersections))
    row_y <- c(739, 822, 905, 988)
    top_ticks <- (0:3) * axis_step(max(sizes), 3)
    bar_y <- function(n) 674 - n / max(top_ticks) * 540
    line(401, 114, 401, 675)
    line(401, 674, 1273, 674)
    line(389, bar_y(top_ticks), 401, bar_y(top_ticks))
    label(385, bar_y(top_ticks), top_ticks, just = "right")
    label(292, 397, "Shared differentially\nexpressed orthogroups", size = 28, rot = 90)
    box(centres - 21, bar_y(sizes), centres + 21, 674, "#C5C7C7", "#555555")
    label(centres, bar_y(sizes) - 22, sizes)

    for (j in seq_along(centres)) {
      active <- included[j, ]
      span <- range(row_y[active])
      line(centres[j], span[1], centres[j], span[2], "#555555")
      dot(centres[j], row_y, ifelse(active, symbols, "#D9D9D9"),
          ifelse(active, "#242424", NA_character_))
    }
    line(401, 696, 401, 1030)
    line(401, 1030, 1273, 1030)
    origin <- 234
    direction_ticks <- (-2:2) * axis_step(max(totals$up, totals$down), 2)
    bar_x <- function(n) origin + n / max(direction_ticks) * 139.2
    label_threshold <- 0.325 * max(direction_ticks)
    for (n in direction_ticks[direction_ticks != 0]) {
      line(bar_x(n), 705, bar_x(n), 1030, "#EBEBEB", 0.85, lty = 2)
    }
    for (i in seq_along(row_y)) {
      down <- totals$down[i]
      up <- totals$up[i]
      yy <- row_y[i]
      box(bar_x(-down), yy - 24, origin, yy + 24, "#9BB8D0", "#515151")
      box(origin, yy - 24, bar_x(up), yy + 24, "#B97A82", "#515151")
      down_x <- if (down < label_threshold) bar_x(-down) - 8 else bar_x(-down/2)
      up_x <- if (up < label_threshold) bar_x(up) + 6 else bar_x(up/2)
      label(down_x, yy, down, just = if (down < label_threshold) "right" else "centre")
      label(up_x, yy, up, just = if (up < label_threshold) "left" else "centre")
      label(70, yy, short_names[i], just = "right", face = "italic")
    }
    line(origin, 686, origin, 1032, "#575757")
    line(74, 1030, 395, 1030)
    line(bar_x(direction_ticks), 1030, bar_x(direction_ticks), 1037)
    label(bar_x(direction_ticks), 1050, abs(direction_ticks))
    label(201, 697, "Down", size = 21)
    label(275, 697, "Up", size = 21)
    label(238, 1085, "DE orthogroups per strain", size = 28)
  }

  legend_x <- c(770, 770, 1042, 1042)
  legend_y <- c(97, 123, 97, 123)
  legend_fill <- c("#E5BCA2", "#9CC0D6", "#E5D0EA", "#B9F3CD")
  for (i in seq_along(strains)) {
    box(legend_x[i], legend_y[i] - 9, legend_x[i] + 19, legend_y[i] + 9, legend_fill[i])
    label(legend_x[i] + 31, legend_y[i], strains[i], just = "left", face = "italic")
  }
  for (p in poly_xy[strains]) {
    colour <- grDevices::adjustcolor(venn_fill[p$strain], alpha.f = opacity[p$strain])
    grid.polygon(x(p$x), y(p$y), gp = gpar(col = venn_line[p$strain], fill = colour, lwd = 1.7 * stroke))
  }
  label(region_positions$x, region_positions$y, drawn_counts)
  label(c(764, 1181, 874, 1070), c(231, 231, 178, 178), drawn_totals)
}

export <- function(name, width_mm, height_mm, venn_only) {
  stem <- file.path(output, name)
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "Arial")
  draw_panel(venn_only, width_mm)
  invisible(grDevices::dev.off())
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h, bg = "white")
  draw_panel(venn_only, width_mm)
  invisible(grDevices::dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
  draw_panel(venn_only, width_mm)
  invisible(grDevices::dev.off())
}
export("Figure_S20", 123.70, 123.70 * 1167/1461, FALSE)
export("Figure_S20_Venn", 88, 88 * 525/562, TRUE)
write.csv(data.frame(region = paste0("a", 1:15), intersection_pattern = keys,
                     count_from_membership = as.integer(observed[keys]), displayed_count = drawn_counts),
          file.path(output, "venn_region_validation.csv"), row.names = FALSE)
write.csv(data.frame(column = seq_along(sizes), intersection_pattern = intersections$intersection_pattern,
                     exclusive_OGs = sizes), file.path(output, "intersection_display_order.csv"), row.names = FALSE)
write.csv(data.frame(check = c("all_intersections_match_membership", "all_direction_counts_match",
                               "all_VennDiagram_region_counts_match", "all_labels_inside_correct_sets"),
                     passed = TRUE), file.path(output, "validation.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
inputs <- list.files(file.path(root, "data"), full.names = TRUE)
write.csv(data.frame(file = basename(inputs), md5 = unname(tools::md5sum(inputs))),
          file.path(output, "input_checksums.csv"), row.names = FALSE)
