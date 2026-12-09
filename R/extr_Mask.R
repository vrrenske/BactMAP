## Import of segmentation masks (Omnipose, Cellpose, MiSiC, DeepBacs, ...)

#' Cell outlines, length and width from segmentation masks
#'
#' Reads segmentation masks as made by Omnipose, Cellpose, MiSiC or any
#' other program, and returns a \code{bactmap} object with the cell outlines,
#' length, width and area. The length of a cell is measured along its midline:
#' a spline through the middle of the cell, from pole to pole, so curved cells
#' get their real length. Optionally, objects from a second mask (e.g. a
#' segmentation of the fluorescence) and spots from a table are linked to the
#' cells.
#'
#' @section Masks:
#' A mask is a TIFF in which the cells are pixels above 0. It can have one page
#' or several (a stack: one frame per page). Two kinds are read:
#' \describe{
#'   \item{label masks}{each cell has its own number (Omnipose, Cellpose). Cells
#'   may touch.}
#'   \item{binary masks}{cell pixels are 1 or 255 (MiSiC, thresholded images).
#'   Cells are the separate patches of pixels at or above \code{threshold}, so
#'   cells that touch become one.}
#' }
#' With \code{type = "auto"}, a mask counts as binary when one value covers more
#' than half of the cell pixels, or its values are not whole numbers.
#'
#' Several files are read as consecutive frames: the pages of the first file,
#' then the next. The cells of different frames are not linked (no tracking).
#'
#' @section Length and width:
#' The outline of each cell is smoothed, and its medial axis (the skeleton of
#' the Voronoi diagram of the outline points) is computed. The longest path
#' through the skeleton, without its side branches into the poles, is fitted
#' with a smoothing spline, which is extended along its direction until it
#' meets the outline at both poles. The length (\code{max.length}) is the
#' length of this spline. The width is twice the distance from the spline to
#' the outline: \code{max.width} is the largest, \code{mean_width} the mean
#' along the cell. Small or round cells for which no midline can be found get
#' the long and short side of their minimal bounding box, as other importers.
#' The midlines are kept in \code{x$extra$midlines} (in pixels).
#'
#' The relative positions of spots and objects (\code{x_rel}, \code{y_rel}) are
#' measured in the bounding box of the cell, as for the other importers, not
#' along the curved midline.
#'
#' @param masks Path(s) of the mask TIFF(s), a folder with mask TIFFs, or a
#'   matrix (or 3D array: one frame per slice) of mask values.
#' @param mag Pixel size: the name of a magnification converter (see
#'   \code{\link{addPixels2um}}) or "No_PixelCorrection".
#' @param type \code{"auto"}, \code{"label"} or \code{"binary"} (see Masks).
#' @param threshold For binary masks: the lowest value that counts as cell.
#'   Default: half of the highest value in the mask.
#' @param min_area Cells smaller than this (in pixels) are left out.
#' @param exclude_edge If \code{TRUE}, cells that touch the edge of the image
#'   are left out (their length is not known).
#' @param smooth Width (in pixels) of the moving average over the outline.
#'   0: the pixel edges.
#' @param objects Optional: mask(s) of objects, as \code{masks}, with the same
#'   frames. Objects are linked to the cell they lie in.
#' @param objects_type,objects_min_area \code{type} and \code{min_area} for the
#'   object masks.
#' @param spots Optional: a data frame or the path of a CSV file with spot
#'   positions in pixels: columns \code{x} and \code{y} (any case) and,
#'   for stacks, \code{frame} (or \code{slice}, counted from 1). Positions use
#'   the ImageJ convention: the top-left corner of the image is (0, 0).
#' @return A \code{bactmap} object (see \code{\link{new_bactmap}}).
#' @seealso \code{\link{extr_Outlines}} for the outline text files of Cellpose
#'   and Omnipose, and ImageJ ROIs.
#' @examples
#' \dontrun{
#' bm <- extr_Mask("phase_cp_masks.tif", mag = "100x_DVMolgen")
#' bm <- extr_Mask("masks.tif", objects = "foci_masks.tif", spots = "spots.csv")
#' ggplot2::ggplot(as.data.frame(bm, table = "outlines"), ggplot2::aes(x, y, group = cell_id)) +
#'   geom_cell_outline()
#' }
#' @export
extr_Mask <- function(masks, mag = "No_PixelCorrection", type = c("auto", "label", "binary"),
                      threshold = NULL, min_area = 20, exclude_edge = TRUE, smooth = 2,
                      objects = NULL, objects_type = c("auto", "label", "binary"), objects_min_area = 3,
                      spots = NULL) {
  need_pkgs(c("terra", "deldir"), "to read segmentation masks")
  type <- match.arg(type)
  objects_type <- match.arg(objects_type)
  p2um <- unlist(get(magnificationList, envir = magEnv)[mag])
  if (!is.numeric(p2um)) {
    cli::cli_abort("Magnification {.val {mag}} not found. Add it with {.fn addPixels2um}.")
  }

  layers <- mask_layers(masks)
  labels <- label_layers(layers, type, threshold, what = "cell")
  cells <- lapply_progress(seq_along(labels), function(k) {
    mask_cells(labels[[k]], frame = k, min_area = min_area, exclude_edge = exclude_edge, smooth = smooth)
  }, label = "Measuring cells")
  obs <- NULL
  if (!is.null(objects)) {
    olayers <- mask_layers(objects)
    if (length(olayers) != length(layers)) {
      cli::cli_abort("The object masks have {length(olayers)} frame{?s}, the cell masks {length(layers)}: give one object mask per frame.")
    }
    olabels <- label_layers(olayers, objects_type, threshold = NULL, what = "object")
    obs <- dplyr::bind_rows(lapply(seq_along(olabels), function(k) {
      mask_objects(olabels[[k]], frame = k, min_area = objects_min_area)
    }))
  }
  outline_import(cells, p2um, mag, obs, spots, source = "Mask",
                 none = paste0("No cells found in the masks (with {.arg min_area} = ", min_area, ")."))
}

# Shared ending of extr_Mask() and extr_Outlines(): `cells` is a list (one per
# frame) of list(mesh, midlines); `obs` the objects as objectInBox() takes them.
outline_import <- function(cells, p2um, mag, obs, spots, source, none) {
  midlines <- dplyr::bind_rows(lapply(cells, `[[`, "midlines"))
  MESH <- dplyr::bind_rows(lapply(cells, `[[`, "mesh"))
  if (nrow(MESH) == 0) cli::cli_abort(none)
  MESH <- meshTurn(MESH)

  outlist <- list(mesh = MESH, pixel2um = p2um, midlines = midlines)

  if (!is.null(obs)) {
    if (nrow(obs) > 0) {
      outlist$object_relative <- suppressMessages(objectInBox(obs, MESH, mag = mag))
    } else {
      cli::cli_inform("No objects found.")
    }
  }

  if (!is.null(spots)) {
    sp <- read_spot_table(spots)
    outlist$spotframe <- sp
    rel <- suppressMessages(spotsInBox(sp, MESH))$spots_relative
    if (nrow(rel) > 0) outlist$spots_relative <- rel
  }

  out <- finish_import(outlist, source)
  if (inherits(out, "bactmap")) { # mean_width is an extra column: in the unit of the other sizes
    cells <- .subset2(out, "cells")
    cells$mean_width <- cells$mean_width * bm_meta(out)$pixel_size
    out[["cells"]] <- cells
  }
  out
}

## ---- reading masks --------------------------------------------------------

# One SpatRaster per frame, in pixel coordinates (x: column, y: up from the
# bottom row, as terra reads images without georeference).
mask_layers <- function(masks) {
  if (is.numeric(masks) || is.logical(masks)) {
    m <- if (is.matrix(masks)) array(masks, c(dim(masks), 1)) else masks
    if (length(dim(m)) != 3) cli::cli_abort("A mask given as numbers must be a matrix or a 3D array.")
    return(lapply(seq_len(dim(m)[3]), function(k) {
      terra::rast(m[, , k] + 0, extent = terra::ext(0, ncol(m), 0, nrow(m)))
    }))
  }
  if (!is.character(masks)) cli::cli_abort("{.arg masks} must be file paths, a folder or a matrix.")
  if (length(masks) == 1 && dir.exists(masks)) {
    masks <- list.files(masks, pattern = "\\.tiff?$", ignore.case = TRUE, full.names = TRUE)
    if (length(masks) == 0) cli::cli_abort("No TIFF files found in the folder.")
  }
  missing <- !file.exists(masks)
  if (any(missing)) cli::cli_abort("Not found: {.file {masks[missing]}}.")
  unlist(lapply(masks, function(f) {
    r <- suppressWarnings(terra::rast(f))
    terra::ext(r) <- terra::ext(0, terra::ncol(r), 0, terra::nrow(r)) # pixel coordinates, also for georeferenced TIFFs
    lapply(seq_len(terra::nlyr(r)), function(k) r[[k]])
  }), recursive = FALSE)
}

# Label rasters (one number per cell, NA outside), deciding once whether the
# masks are label or binary masks.
label_layers <- function(layers, type, threshold, what) {
  if (type == "auto") {
    v <- terra::values(layers[[1]], mat = FALSE)
    v <- v[!is.na(v) & v > 0]
    tab <- if (length(v)) table(v) else integer()
    type <- if (length(v) == 0 || any(v != round(v)) || length(tab) <= 2 || max(tab) > length(v) / 2) "binary" else "label"
    cli::cli_inform("Reading the {what} masks as {type} masks{if (type == 'binary') ': touching cells are not split' else ''}.")
  }
  lapply(layers, function(l) {
    if (type == "binary") {
      top <- terra::global(l, "max", na.rm = TRUE)[[1]]
      thr <- if (is.null(threshold)) top / 2 else threshold
      if (!is.finite(top) || top <= 0) thr <- Inf # an empty frame: no cells
      b <- terra::classify(l >= thr & !is.na(l), cbind(0, NA))
      terra::patches(b, directions = 4)
    } else {
      terra::classify(l, cbind(-Inf, 0, NA), include.lowest = TRUE, right = TRUE)
    }
  })
}

# Spot table from a data frame or CSV: columns x, y and frame.
read_spot_table <- function(spots) {
  if (is.character(spots)) {
    if (!file.exists(spots)) cli::cli_abort("Spot file {.file {spots}} not found.")
    spots <- utils::read.csv(spots, check.names = FALSE)
  }
  spots <- as.data.frame(spots)
  low <- tolower(names(spots))
  find <- function(cands) {
    i <- match(cands, low)
    i <- i[!is.na(i)]
    if (length(i)) i[1] else NA_integer_
  }
  ix <- find(c("x", "x [px]", "x_px", "position x"))
  iy <- find(c("y", "y [px]", "y_px", "position y"))
  if (is.na(ix) || is.na(iy)) cli::cli_abort("The spot table needs the columns {.field x} and {.field y} (in pixels).")
  iframe <- find(c("frame", "slice", "t"))
  out <- data.frame(x = as.numeric(spots[[ix]]), y = as.numeric(spots[[iy]]),
                    frame = if (is.na(iframe)) 1L else as.integer(spots[[iframe]]))
  cbind(out, spots[-c(ix, iy, if (!is.na(iframe)) iframe)])
}

## ---- outlines -------------------------------------------------------------

# Outer outline of each label (largest part, holes ignored), in image
# coordinates (y down), with the pixel count of each label.
label_outlines <- function(lab, min_area, exclude_edge = FALSE) {
  fr <- terra::freq(lab)
  fr <- fr[fr$count >= min_area, , drop = FALSE]
  if (exclude_edge && nrow(fr) > 0) {
    m <- terra::as.matrix(lab, wide = TRUE)
    edge <- unique(c(m[1, ], m[nrow(m), ], m[, 1], m[, ncol(m)]))
    fr <- fr[!fr$value %in% edge, , drop = FALSE]
  }
  if (nrow(fr) == 0) return(NULL)
  pol <- terra::as.polygons(lab, dissolve = TRUE)
  if (nrow(pol) == 0) return(NULL)
  vals <- terra::values(pol)[[1]]
  g <- terra::geom(pol)
  g <- g[g[, "hole"] == 0 & vals[g[, "geom"]] %in% fr$value, , drop = FALSE]
  if (nrow(g) == 0) return(NULL)
  height <- terra::nrow(lab)
  out <- lapply(split(seq_len(nrow(g)), g[, "geom"]), function(i) {
    parts <- split(i, g[i, "part"])
    if (length(parts) > 1) { # a label in several pieces: keep the largest
      a <- vapply(parts, function(p) polygon_area(g[p, "x"], g[p, "y"]), numeric(1))
      i <- parts[[which.max(a)]]
    }
    x <- g[i, "x"]; y <- height - g[i, "y"]
    keep <- !(x == c(x[-1], x[1]) & y == c(y[-1], y[1])) # drop the closing vertex
    data.frame(value = vals[g[i[1], "geom"]], X = x[keep], Y = y[keep])
  })
  out <- dplyr::bind_rows(out)
  out$area <- fr$count[match(out$value, fr$value)]
  out
}

# Resample a closed ring at equal steps and smooth it with a moving average.
smooth_ring <- function(x, y, step = 0.5, width = 2) {
  n <- length(x)
  seg <- sqrt(diff(c(x, x[1]))^2 + diff(c(y, y[1]))^2)
  s <- c(0, cumsum(seg))
  total <- s[n + 1]
  at <- seq(0, total, length.out = max(8, round(total / step)) + 1)[-1]
  rx <- stats::approx(s, c(x, x[1]), at)$y
  ry <- stats::approx(s, c(y, y[1]), at)$y
  k <- 2 * round(width / step / 2) + 1
  if (width > 0 && k > 1 && length(rx) > 2 * k) {
    h <- (k - 1) / 2
    w <- rep(1 / k, k)
    circ <- function(v) as.vector(stats::filter(c(v[(length(v) - h + 1):length(v)], v, v[1:h]), w, sides = 2))[(h + 1):(h + length(v))]
    rx <- circ(rx); ry <- circ(ry)
  }
  list(x = rx, y = ry)
}

## ---- midline --------------------------------------------------------------

# Midline of a cell outline (closed ring x, y): a spline along the medial axis,
# extended to the outline at both poles. Returns the midline points and the
# length, the maximum and the mean width; NULL if no midline can be made.
cell_midline <- function(x, y, trim = 0.8) {
  n <- length(x)
  if (n < 8) return(NULL)
  # deldir fails on very regular point sets (e.g. an upright cell): move the
  # points by a fixed, tiny amount
  voronoi <- function(eps) tryCatch({
    i <- seq_len(n)
    utils::capture.output(v <- suppressMessages(suppressWarnings(
      deldir::deldir(x + eps * sin(1.7 * i), y + eps * cos(2.3 * i)))))
    v$dirsgs
  }, error = function(e) NULL)
  d <- NULL
  for (eps in c(1e-4, 1e-2, 0.05, 0.1)) { # smooth, evenly spaced outlines may need more
    d <- voronoi(eps)
    if (!is.null(d)) break
  }
  if (is.null(d) || nrow(d) == 0) return(NULL)
  in1 <- point_in_polygon(d$x1, d$y1, x, y) == 1
  in2 <- point_in_polygon(d$x2, d$y2, x, y) == 1
  d <- d[in1 & in2, , drop = FALSE]
  if (nrow(d) < 3) return(NULL)

  # skeleton graph: Voronoi vertices inside the cell, joined by Voronoi edges
  k1 <- paste(round(d$x1, 6), round(d$y1, 6))
  k2 <- paste(round(d$x2, 6), round(d$y2, 6))
  keys <- unique(c(k1, k2))
  e1 <- match(k1, keys); e2 <- match(k2, keys)
  vx <- c(d$x1, d$x2)[match(keys, c(k1, k2))]
  vy <- c(d$y1, d$y2)[match(keys, c(k1, k2))]
  w <- sqrt((d$x1 - d$x2)^2 + (d$y1 - d$y2)^2)
  rad <- nearest_dist(vx, vy, x, y)

  # longest path: farthest node from the widest node, then farthest from that
  a <- graph_dist(length(keys), e1, e2, w, which.max(rad))
  start <- which.max(ifelse(is.finite(a$d), a$d, -1))
  b <- graph_dist(length(keys), e1, e2, w, start)
  end <- which.max(ifelse(is.finite(b$d), b$d, -1))
  path <- end
  while (!is.na(b$prev[path[1]])) path <- c(b$prev[path[1]], path)
  if (length(path) < 3) return(NULL)

  # leave out the branches into the poles, where the skeleton gets thinner
  r <- rad[path]
  ok <- which(r >= trim * stats::median(r))
  path <- path[min(ok):max(ok)]
  px <- vx[path]; py <- vy[path]
  t <- c(0, cumsum(sqrt(diff(px)^2 + diff(py)^2)))
  if (length(path) < 4 || t[length(t)] < 1) return(NULL)

  # smooth curve through the path: x(t) and y(t) each smoothed with a local
  # quadratic fit (loess) over a window of about three cell widths
  rmed <- stats::median(rad[path])
  total <- t[length(t)]
  tt <- seq(0, total, length.out = max(10, ceiling(total / 0.5)))
  span <- min(1, max(6 * rmed / total, 6 / length(t)))
  fit <- function(v) {
    f <- tryCatch(suppressWarnings(stats::loess(v ~ t, span = span, degree = 2,
                                                 control = stats::loess.control(surface = "direct"))),
                  error = function(e) NULL)
    if (is.null(f)) return(NA)
    stats::predict(f, data.frame(t = tt))
  }
  sx <- fit(px); sy <- fit(py)
  if (anyNA(sx) || anyNA(sy)) return(NULL)

  # extend both ends along the curve direction to the outline (the poles)
  look <- min(length(tt) - 1, max(1, round(2 / (tt[2] - tt[1])))) # about 2 pixels back
  m <- length(sx)
  p0 <- pole_point(sx[1], sy[1], sx[1] - sx[1 + look], sy[1] - sy[1 + look], x, y, 2.5 * rmed)
  p1 <- pole_point(sx[m], sy[m], sx[m] - sx[m - look], sy[m] - sy[m - look], x, y, 2.5 * rmed)
  mx <- c(p0[1], sx, p1[1]); my <- c(p0[2], sy, p1[2])
  len <- sum(sqrt(diff(mx)^2 + diff(my)^2))
  wd <- 2 * nearest_dist(sx, sy, x, y)
  # a midline longer than half the outline, or mostly outside the cell, is wrong
  perimeter <- sum(sqrt(diff(c(x, x[1]))^2 + diff(c(y, y[1]))^2))
  if (len > perimeter / 2 || mean(point_in_polygon(sx, sy, x, y) > 0) < 0.9) return(NULL)
  list(x = mx, y = my, length = len, max_width = max(wd), mean_width = mean(wd))
}

# Pole: where the ray from the end of the midline (px, py) in direction (dx, dy)
# leaves the cell. If the ray leaves the cell on the way, or is longer than
# `max_dist`, the nearest outline point instead.
pole_point <- function(px, py, dx, dy, x, y, max_dist) {
  hit <- ray_hit(px, py, dx, dy, x, y)
  if (!is.null(hit)) {
    s <- seq(0.1, 0.9, by = 0.2)
    inside <- point_in_polygon(px + s * (hit[1] - px), py + s * (hit[2] - py), x, y) > 0
    if (all(inside) && sqrt(sum((hit - c(px, py))^2)) <= max_dist) return(hit)
  }
  i <- which.min((x - px)^2 + (y - py)^2)
  c(x[i], y[i])
}

# Distance from each point (px, py) to the nearest of the points (x, y).
nearest_dist <- function(px, py, x, y) {
  vapply(seq_along(px), function(i) sqrt(min((x - px[i])^2 + (y - py[i])^2)), numeric(1))
}

# Shortest distances from node `s` in an undirected weighted graph (Dijkstra).
graph_dist <- function(n, e1, e2, w, s) {
  from <- c(e1, e2); to <- c(e2, e1); ww <- c(w, w)
  nb <- split(to, factor(from, levels = seq_len(n)))
  nw <- split(ww, factor(from, levels = seq_len(n)))
  dist <- rep(Inf, n); prev <- rep(NA_integer_, n); done <- logical(n)
  dist[s] <- 0
  repeat {
    cand <- which(!done & is.finite(dist))
    if (length(cand) == 0) break
    u <- cand[which.min(dist[cand])]
    done[u] <- TRUE
    v <- nb[[u]]
    nd <- dist[u] + nw[[u]]
    better <- nd < dist[v]
    dist[v[better]] <- nd[better]
    prev[v[better]] <- u
  }
  list(d = dist, prev = prev)
}

# First point where the ray from (px, py) in direction (dx, dy) crosses the
# closed ring (x, y); NULL if it does not.
ray_hit <- function(px, py, dx, dy, x, y) {
  l <- sqrt(dx^2 + dy^2)
  if (!is.finite(l) || l == 0) return(NULL)
  dx <- dx / l; dy <- dy / l
  ax <- x; ay <- y; bx <- c(x[-1], x[1]); by <- c(y[-1], y[1])
  ex <- bx - ax; ey <- by - ay
  den <- dx * ey - dy * ex
  s <- ((ax - px) * ey - (ay - py) * ex) / den # along the ray
  u <- ((ax - px) * dy - (ay - py) * dx) / den # along the segment
  ok <- is.finite(s) & s > 0 & u >= 0 & u <= 1
  if (!any(ok)) return(NULL)
  s <- min(s[ok])
  c(px + s * dx, py + s * dy)
}

## ---- cells and objects of one frame -----------------------------------------

mask_cells <- function(lab, frame, min_area, exclude_edge, smooth) {
  measure_outlines(label_outlines(lab, min_area, exclude_edge), frame, smooth)
}

# Length, width and midline of each outline in `ol` (columns value, X, Y, area;
# one ring per value, in image coordinates).
measure_outlines <- function(ol, frame, smooth) {
  if (is.null(ol) || nrow(ol) == 0) return(list(mesh = NULL, midlines = NULL))
  per <- split(ol, ol$value)
  res <- lapply(per, function(o) {
    r <- smooth_ring(o$X, o$Y, step = 0.5, width = smooth)
    ml <- cell_midline(r$x, r$y)
    if (is.null(ml)) {
      b <- min_bbox(r$x, r$y)
      ml <- list(x = NULL, y = NULL, length = max(b$width, b$height), max_width = min(b$width, b$height),
                 mean_width = NA_real_)
    }
    keep <- seq(1, length(r$x), by = 2) # outline points about 1 pixel apart
    mesh <- data.frame(X = r$x[keep], Y = r$y[keep], num = seq_along(keep), frame = frame, cell = o$value[1],
                       max.length = ml$length, max.width = ml$max_width, mean_width = ml$mean_width,
                       area = o$area[1])
    mid <- if (!is.null(ml$x)) data.frame(frame = frame, cell = o$value[1], x = ml$x, y = ml$y)
    list(mesh = mesh, midlines = mid)
  })
  list(mesh = dplyr::bind_rows(lapply(res, `[[`, "mesh")),
       midlines = dplyr::bind_rows(lapply(res, `[[`, "midlines")))
}

# Object outlines of one frame, as objectInBox() expects them.
mask_objects <- function(lab, frame, min_area) {
  outline_objects(label_outlines(lab, min_area), frame)
}

outline_objects <- function(ol, frame) {
  if (is.null(ol) || nrow(ol) == 0) return(NULL)
  ol$obpath <- stats::ave(ol$X, ol$value, FUN = seq_along)
  data.frame(ob_x = ol$X, ob_y = ol$Y, frame = frame, obID = paste(frame, ol$value, sep = "_"),
             obpath = ol$obpath, obarea = ol$area)
}
