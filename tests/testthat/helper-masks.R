# Synthetic segmentation masks for extr_Mask() and extr_Outlines().

# A mask with cells of known length: the pixels whose centre lies within `h` of
# a centre curve (straight rods and arcs with round ends).
curve_dist <- function(px, py, cv) {
  out <- rep(Inf, length(px))
  for (i in seq_len(nrow(cv) - 1)) {
    a <- cv[i, ]; b <- cv[i + 1, ]
    t <- pmin(1, pmax(0, ((px - a[1]) * (b[1] - a[1]) + (py - a[2]) * (b[2] - a[2])) / sum((b - a)^2)))
    out <- pmin(out, sqrt((px - a[1] - t * (b[1] - a[1]))^2 + (py - a[2] - t * (b[2] - a[2]))^2))
  }
  out
}
draw_cell <- function(m, id, cv, h) {
  m[curve_dist(col(m) - 0.5, row(m) - 0.5, cv) <= h] <- id
  m
}
rod <- function(cx, cy, L, ang) { s <- seq(-L / 2, L / 2, length.out = 30); cbind(cx + s * cos(ang), cy + s * sin(ang)) }
arc <- function(cx, cy, R, phi, rot) { a <- seq(-phi / 2, phi / 2, length.out = 150) + rot; cbind(cx + R * cos(a), cy + R * sin(a)) }

mask_fixture <- function() {
  m <- matrix(0, 120, 200)
  m <- draw_cell(m, 1, rod(30, 30, 20, 0), 4)          # straight, length 28
  m <- draw_cell(m, 2, rod(80, 30, 20, pi / 2), 4)     # upright, length 28
  m <- draw_cell(m, 3, rod(140, 30, 30, 0.6), 4)       # oblique, length 38
  m <- draw_cell(m, 4, arc(60, 90, 22, 3, 0), 4)       # curved: 22 * 3 + 8 = 74
  m <- draw_cell(m, 5, rod(150, 90, 6, 0), 4)          # short, length 14
  m[118:120, 190:200] <- 6                              # touches the edge
  m[60, 100] <- 7                                       # a speck
  list(m = m, length = c(28, 28, 38, 74, 14))
}

# The boundary pixels of one label, in order (Moore neighbour tracing), as
# 0-based pixel indices x (column) and y (row): the Cellpose outline format.
trace_boundary <- function(m, id) {
  b <- m == id
  idx <- which(b, arr.ind = TRUE)
  start <- idx[order(idx[, 1], idx[, 2])[1], ]
  dirs <- rbind(c(0, -1), c(-1, -1), c(-1, 0), c(-1, 1), c(0, 1), c(1, 1), c(1, 0), c(1, -1)) # W, NW, N, ... clockwise
  inside <- function(p) p[1] >= 1 && p[2] >= 1 && p[1] <= nrow(b) && p[2] <= ncol(b) && b[p[1], p[2]]
  path <- matrix(start, 1)
  cur <- start; from <- 0
  repeat {
    nxt <- NULL
    for (k in 0:7) {
      d <- (from + k) %% 8
      p <- cur + dirs[d + 1, ]
      if (inside(p)) { nxt <- p; break }
    }
    if (is.null(nxt) || all(nxt == start)) break
    path <- rbind(path, nxt)
    cur <- nxt; from <- (d + 6) %% 8
  }
  list(x = path[, 2] - 1, y = path[, 1] - 1)
}

# A Cellpose/Omnipose outline file of all labels of a mask.
write_cp_outlines <- function(m, file) {
  ids <- sort(unique(m[m > 0]))
  lines <- vapply(ids, function(i) {
    o <- trace_boundary(m, i)
    paste(as.vector(rbind(o$x, o$y)), collapse = ",")
  }, character(1))
  writeLines(lines, file)
  invisible(file)
}
