# Deterministic label placement for the fixed 183 x 161 mm S23 layout.
# Complete statistics and historical anchors define only the axes. All new
# labels are positioned from their actual point, text width and neighbours.
s23_text_widths <- function(text) {
  vapply(strsplit(as.character(text), "\n", fixed = TRUE), function(lines) {
    max(systemfonts::string_width(lines, family = "Arial", size = 5.85, res = 72))
  }, numeric(1))
}

s23_axis_limits <- function(points, anchors) {
  px <- as.numeric(points$logFC)
  py <- as.numeric(points$minus_log10_FDR)
  ax <- as.numeric(anchors$label_x)
  ay <- as.numeric(anchors$label_y)
  widths <- s23_text_widths(anchors$label)
  xlim <- range(px, ax)
  for (i in seq_len(5)) {
    padding <- (widths / 2 + 2) / 100 * diff(xlim)
    xlim <- range(min(px) - .27, max(px) + .27, ax - padding, ax + padding)
  }
  ymax <- max(py, ay) * 1.08
  list(xlim = xlim, ymax = ymax, ylim = c(-.015 * ymax, ymax))
}

s23_label_panel <- function(labels, points, limits) {
  # Approximate final panel dimensions in points. Padding covers the small
  # panel-width differences caused by tick labels across individual plots.
  scale_x <- 100 / diff(limits$xlim)
  scale_y <- 92 / diff(limits$ylim)
  point_x <- (as.numeric(points$logFC) - limits$xlim[1]) * scale_x
  point_y <- (as.numeric(points$minus_log10_FDR) - limits$ylim[1]) * scale_y
  target_x <- (as.numeric(labels$logFC) - limits$xlim[1]) * scale_x
  target_y <- (as.numeric(labels$minus_log10_FDR) - limits$ylim[1]) * scale_y
  half_w <- (s23_text_widths(labels$label) + 1.5) / 2
  half_h <- (5.7 * lengths(strsplit(as.character(labels$label), "\n", fixed = TRUE)) + 1.3) / 2
  coloured <- points$module_for_plot != "Other"
  n <- nrow(labels)
  clamp <- function(x, lo, hi) pmin(hi, pmax(lo, x))

  # Score alternative directions and lengths by displayed text extent, point
  # density and distance to the identified point. All candidates stay inside.
  direction <- rep(seq(0, 23) * pi / 12, times = 7)
  gap <- rep(c(3.6, 6, 9, 13, 18, 25, 33), each = 24)
  dx <- cos(direction)
  dy <- sin(direction)
  candidates <- lapply(seq_len(n), function(i) {
    to_edge <- pmin(half_w[i] / pmax(abs(dx), 1e-6), half_h[i] / pmax(abs(dy), 1e-6))
    cx <- clamp(target_x[i] + dx * (to_edge + gap), half_w[i] + 2, 98 - half_w[i])
    cy <- clamp(target_y[i] + dy * (to_edge + gap), half_h[i] + 2, 90 - half_h[i])
    keep <- !duplicated(paste(round(cx * 4), round(cy * 4)))
    cx <- cx[keep]
    cy <- cy[keep]
    vx <- cx - target_x[i]
    vy <- cy - target_y[i]
    length_centre <- pmax(sqrt(vx^2 + vy^2), 1e-6)
    # End the scored leader at the nearest edge of its label.
    fraction <- 1 - pmin(1, half_w[i] / pmax(abs(vx), 1e-6), half_h[i] / pmax(abs(vy), 1e-6))
    ex <- target_x[i] + fraction * vx
    ey <- target_y[i] + fraction * vy
    leader_length <- fraction * length_centre
    near_points <- vapply(seq_along(cx), function(j) {
      over <- abs(point_x - cx[j]) < half_w[i] + 1 & abs(point_y - cy[j]) < half_h[i] + 1
      over_labelled <- abs(target_x - cx[j]) < half_w[i] + 1.6 & abs(target_y - cy[j]) < half_h[i] + 1.6
      1.5 * log1p(sum(over)) + 3.2 * log1p(sum(over & coloured)) + 150 * sum(over_labelled)
    }, numeric(1))
    outward_x <- (target_x[i] - 50) / 50
    base <- near_points + .13 * leader_length + .025 * pmax(leader_length - 19, 0)^2 +
      1.2 * pmax(3.5 - leader_length, 0) - .70 * outward_x * vx / length_centre -
      .42 * vy / length_centre
    data.frame(x = cx, y = cy, ex = ex, ey = ey, base = base)
  })

  # Test whether a line reaches the neighbourhood of a label, using coordinates
  # scaled by that label's extents. A unit circle bounds the text's centre.
  crosses_text <- function(x1, y1, x2, y2, x, y, hw, hh) {
    vx <- (x2 - x1) / hw
    vy <- (y2 - y1) / hh
    wx <- (x - x1) / hw
    wy <- (y - y1) / hh
    t <- clamp((wx * vx + wy * vy) / pmax(vx^2 + vy^2, 1e-8), 0, 1)
    (wx - t * vx)^2 + (wy - t * vy)^2 < 1.35
  }
  orient <- function(ax, ay, bx, by, cx, cy) (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
  pair_cost <- function(i, opt, j, other) {
    overlap_x <- half_w[i] + half_w[j] + 1.7 - abs(opt$x - other$x)
    overlap_y <- half_h[i] + half_h[j] + 1.7 - abs(opt$y - other$y)
    overlap <- overlap_x > 0 & overlap_y > 0
    hit1 <- crosses_text(target_x[i], target_y[i], opt$ex, opt$ey,
                         other$x, other$y, half_w[j]+1, half_h[j]+1)
    hit2 <- crosses_text(target_x[j], target_y[j], other$ex, other$ey,
                         opt$x, opt$y, half_w[i]+1, half_h[i]+1)
    a <- orient(target_x[i], target_y[i], opt$ex, opt$ey, target_x[j], target_y[j])
    b <- orient(target_x[i], target_y[i], opt$ex, opt$ey, other$ex, other$ey)
    c <- orient(target_x[j], target_y[j], other$ex, other$ey, target_x[i], target_y[i])
    d <- orient(target_x[j], target_y[j], other$ex, other$ey, opt$ex, opt$ey)
    cross <- a * b < -1e-6 & c * d < -1e-6
    overlap * (1000 + pmax(0, overlap_x) * pmax(0, overlap_y)) +
      100 * (hit1 + hit2) + 40 * cross
  }
  # Try forward and reverse orders, then improve each solution until stable.
  # Sorting the inputs by OG makes slide/CSV row reordering immaterial.
  best_cost <- Inf
  best_choice <- integer(n)
  for (run_order in list(seq_len(n), rev(seq_len(n)), order(-target_y, target_x))) {
    choice <- integer(n)
    for (pass in seq_len(5)) {
      before <- choice
      for (i in run_order) {
        opt <- candidates[[i]]
        scores <- opt$base
        for (j in setdiff(which(choice > 0), i)) {
          other <- candidates[[j]][choice[j], , drop = FALSE]
          scores <- scores + pair_cost(i, opt, j, other)
        }
        choice[i] <- which.min(scores)
      }
      if (identical(choice, before)) break
    }
    total <- 0
    for (i in seq_len(n)) {
      opt <- candidates[[i]][choice[i], , drop = FALSE]
      total <- total + opt$base
      if (i > 1) for (j in seq_len(i - 1)) {
        total <- total + pair_cost(i, opt, j, candidates[[j]][choice[j], , drop = FALSE])
      }
    }
    if (total < best_cost) {
      best_cost <- total
      best_choice <- choice
    }
  }
  x <- vapply(seq_len(n), function(i) candidates[[i]]$x[best_choice[i]], numeric(1))
  y <- vapply(seq_len(n), function(i) candidates[[i]]$y[best_choice[i]], numeric(1))
  data.frame(label_x = x / scale_x + limits$xlim[1], label_y = y / scale_y + limits$ylim[1])
}

position_s23_labels <- function(labels, points, reference_points, reference_anchors) {
  labels$label_x <- numeric(nrow(labels))
  labels$label_y <- numeric(nrow(labels))
  groups <- unique(labels[c("strain", "contrast")])
  for (k in seq_len(nrow(groups))) {
    group <- groups[k, ]
    is_panel <- function(tab) tab$strain == group$strain & tab$contrast == group$contrast
    idx <- which(is_panel(labels))
    idx <- idx[order(labels$orthofinder_orthogroup[idx], method = "radix")]
    lim <- s23_axis_limits(reference_points[is_panel(reference_points), , drop = FALSE],
                           reference_anchors[is_panel(reference_anchors), , drop = FALSE])
    anchors <- s23_label_panel(labels[idx, , drop = FALSE], points[is_panel(points), , drop = FALSE], lim)
    labels$label_x[idx] <- anchors$label_x
    labels$label_y[idx] <- anchors$label_y
  }
  labels
}
