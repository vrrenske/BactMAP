## Geometry helpers used throughout bactMAP.
##
## These replace shotGroups::getMinBBox(), sp::point.in.polygon() and
## sp::Polygon()@area, so the package no longer depends on shotGroups, sp,
## raster or rgeos. Output conventions are kept identical to the functions they
## replace, so downstream results do not change.

# Minimum-area bounding rectangle (rotating calipers over the convex hull).
#
# `xy` is a data frame or matrix with columns x/y (or point.x/point.y); `y` may
# be given separately. Returns a list with
#   pts    4 x 2 matrix of corners (columns x, y), in drawing order
#   width  extent along the hull edge that defines the rectangle
#   height extent perpendicular to that edge
#   angle  angle (degrees) of the longer side, pointing upwards
min_bbox <- function(xy, y = NULL) {
  if (is.null(y)) {
    xy <- as.data.frame(xy)
    nm <- tolower(names(xy))
    x <- xy[[which(nm %in% c("x", "point.x"))[1]]]
    y <- xy[[which(nm %in% c("y", "point.y"))[1]]]
  } else {
    x <- xy
  }
  pts_in <- cbind(as.numeric(x), as.numeric(y))
  if (nrow(pts_in) < 2L) stop("Need at least two points for a bounding box.")

  hull <- pts_in[grDevices::chull(pts_in), , drop = FALSE]
  n <- nrow(hull)
  edges <- hull[c(seq_len(n)[-1], 1L), , drop = FALSE] - hull
  u <- edges / sqrt(rowSums(edges^2))   # unit vector along each hull edge
  v <- cbind(-u[, 2], u[, 1])           # unit vector perpendicular to it

  pu <- u %*% t(hull)                   # projections: one row per edge
  pv <- v %*% t(hull)
  u_lo <- apply(pu, 1, min); u_hi <- apply(pu, 1, max)
  v_lo <- apply(pv, 1, min); v_hi <- apply(pv, 1, max)
  widths <- abs(u_hi - u_lo)
  heights <- abs(v_hi - v_lo)

  e <- which.min(widths * heights)
  basis <- cbind(u[e, ], v[e, ])
  corners <- rbind(c(u_lo[e], v_lo[e]),
                   c(u_hi[e], v_lo[e]),
                   c(u_hi[e], v_hi[e]),
                   c(u_lo[e], v_hi[e]))
  pts <- corners %*% t(basis)
  colnames(pts) <- c("x", "y")

  sides <- diff(pts)
  long <- sides[which.max(rowSums(sides^2)), ]
  long <- long * sign(long[2])
  list(pts = pts, width = widths[e], height = heights[e],
       angle = atan2(long[2], long[1]) * 180 / pi)
}

# Centre of the smallest circle enclosing all points (Welzl's incremental
# algorithm on the convex hull). Returns c(x, y); replaces
# shotGroups::getMinCircle()$ctr.
min_circle_centre <- function(x, y) {
  p <- cbind(as.numeric(x), as.numeric(y))
  p <- p[grDevices::chull(p), , drop = FALSE]
  n <- nrow(p)
  if (n == 1L) return(p[1, ])
  tol <- 1e-10
  from2 <- function(a, b) list(c = (a + b) / 2, r = sqrt(sum((a - b)^2)) / 2)
  from3 <- function(a, b, d) {
    den <- 2 * (a[1] * (b[2] - d[2]) + b[1] * (d[2] - a[2]) + d[1] * (a[2] - b[2]))
    if (abs(den) < .Machine$double.eps) {
      # collinear: the circle on the farthest pair
      pr <- list(from2(a, b), from2(a, d), from2(b, d))
      return(pr[[which.max(vapply(pr, `[[`, numeric(1), "r"))]])
    }
    sa <- sum(a^2); sb <- sum(b^2); sd <- sum(d^2)
    ctr <- c(sa * (b[2] - d[2]) + sb * (d[2] - a[2]) + sd * (a[2] - b[2]),
             sa * (d[1] - b[1]) + sb * (a[1] - d[1]) + sd * (b[1] - a[1])) / den
    list(c = ctr, r = sqrt(sum((a - ctr)^2)))
  }
  covers <- function(C, q) sqrt(sum((q - C$c)^2)) <= C$r * (1 + tol) + tol
  C <- list(c = p[1, ], r = 0)
  for (i in 2:n) {
    if (covers(C, p[i, ])) next
    C <- list(c = p[i, ], r = 0)
    for (j in seq_len(i - 1L)) {
      if (covers(C, p[j, ])) next
      C <- from2(p[i, ], p[j, ])
      for (k in seq_len(j - 1L)) {
        if (!covers(C, p[k, ])) C <- from3(p[i, ], p[j, ], p[k, ])
      }
    }
  }
  C$c
}

# Point in polygon, same return codes as sp::point.in.polygon():
# 0 = outside, 1 = strictly inside, 2 = on an edge, 3 = on a vertex.
point_in_polygon <- function(point.x, point.y, pol.x, pol.y) {
  n_pts <- length(point.x)
  res <- integer(n_pts)
  if (n_pts == 0L) return(res)
  # drop a closing vertex if the ring is explicitly closed
  np <- length(pol.x)
  if (np > 1L && pol.x[1] == pol.x[np] && pol.y[1] == pol.y[np]) {
    pol.x <- pol.x[-np]; pol.y <- pol.y[-np]; np <- np - 1L
  }
  inside <- logical(n_pts)
  on_edge <- logical(n_pts)
  on_vertex <- logical(n_pts)
  j <- np
  for (i in seq_len(np)) {
    xi <- pol.x[i]; yi <- pol.y[i]; xj <- pol.x[j]; yj <- pol.y[j]
    on_vertex <- on_vertex | (point.x == xi & point.y == yi)
    cross <- (xj - xi) * (point.y - yi) - (yj - yi) * (point.x - xi)
    on_edge <- on_edge | (cross == 0 &
                            point.x >= min(xi, xj) & point.x <= max(xi, xj) &
                            point.y >= min(yi, yj) & point.y <= max(yi, yj))
    straddles <- (yi > point.y) != (yj > point.y)
    x_at <- (xj - xi) * (point.y - yi) / (yj - yi) + xi
    inside <- xor(inside, straddles & point.x < x_at)
    j <- i
  }
  res[inside] <- 1L
  res[on_edge] <- 2L
  res[on_vertex] <- 3L
  res
}

# Area of a simple polygon (shoelace formula); the ring may be open or closed.
polygon_area <- function(x, y) {
  n <- length(x)
  if (n < 3L) return(0)
  nxt <- c(seq_len(n)[-1], 1L)
  abs(sum(x * y[nxt] - x[nxt] * y)) / 2
}

## ---- vectorised per-cell geometry -------------------------------------------
## The pattern `do.call(rbind, lapply(unique(id), function(i) f(df[df$id == i, ])))`
## scans the whole table once per cell and copies every piece again in rbind().
## Instead: split the row indices once, compute a few numbers per cell, and do
## the per-row work (rotation) as one vectorised calculation.

# Integer group index (1, 2, ...) in order of first appearance.
group_index <- function(key) {
  match(key, unique(key))
}

# One key per (frame, cell); NA-safe and independent of locale.
cell_key <- function(frame, cell) {
  paste(frame, cell, sep = "\r")
}

# Minimum bounding box of every group of points. Returns one row per group, in
# order of `group_index(key)`: angle (degrees, as min_bbox), width, height, the
# box centre (x_mid, y_mid), area of the outline and the first row of the group.
group_boxes <- function(x, y, key, area = FALSE) {
  g <- group_index(key)
  idx <- split(seq_along(x), g)
  res <- vapply(idx, function(i) {
    b <- min_bbox(x[i], y[i])
    c(b$angle, b$width, b$height, mean(b$pts[, 1]), mean(b$pts[, 2]),
      if (area) polygon_area(x[i], y[i]) else NA_real_)
  }, numeric(6))
  data.frame(angle = res[1, ], width = res[2, ], height = res[3, ],
             x_mid = res[4, ], y_mid = res[5, ], area = res[6, ],
             first = vapply(idx, `[`, 1L, 1L), row.names = NULL)
}

# Rotate points (x, y) around the origin by `angle` (radians, vectorised).
rotate_xy <- function(x, y, angle) {
  ca <- cos(angle)
  sa <- sin(angle)
  list(x = x * ca - y * sa, y = x * sa + y * ca)
}
