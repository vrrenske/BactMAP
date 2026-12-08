# ggplot2 layers for bactMAP data.
#
# The layers work on the flat tables of a bactmap object, e.g.
# as.data.frame(bm, table = "outlines") or as.data.frame(bm, table = "spots"),
# which hold the cell values (length, width, condition, ...) on every row.

#' ggproto classes of bactMAP
#'
#' The stats and geoms behind the bactMAP layers, for extending them. Use the
#' layer functions (\code{\link{geom_cell_outline}()} etc.) to make plots.
#'
#' @name bactmap-ggproto
#' @importFrom grid gpar nullGrob polygonGrob
#' @keywords internal
NULL

# ---- cell outlines -----------------------------------------------------------

#' Cell outlines
#'
#' Draws cell outlines as polygons without fill. Map \code{group} to the cell
#' (\code{cell_id}), otherwise all points are joined into one polygon.
#'
#' @inheritParams ggplot2::geom_polygon
#' @return A ggplot2 layer.
#' @family bactMAP layers
#' @examples
#' \dontrun{
#' ggplot2::ggplot(as.data.frame(bm, table = "outlines"),
#'                 ggplot2::aes(x, y, group = cell_id)) +
#'   geom_cell_outline() +
#'   ggplot2::coord_fixed()
#' }
#' @export
geom_cell_outline <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity",
                              ..., na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = stat, geom = GeomCellOutline,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(na.rm = na.rm, check_group = identical(stat, "identity"), ...))
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
GeomCellOutline <- ggplot2::ggproto("GeomCellOutline", ggplot2::GeomPolygon,
  default_aes = ggplot2::aes(colour = "grey20", fill = NA, linewidth = 0.3, linetype = 1, alpha = NA, subgroup = NULL),
  extra_params = c("na.rm", "check_group"),
  setup_data = function(data, params) {
    if (isTRUE(params$check_group) && nrow(data) > 2 && all(data$group == -1L)) {
      cli::cli_warn("All points form one polygon: map {.code group = cell_id} to draw one outline per cell.")
    }
    data
  }
)

# ---- mean outline ------------------------------------------------------------

#' Mean cell outline
#'
#' Averages the outlines of all cells in a group (by default: all cells in a
#' panel, or per colour) into one outline. The outline points are binned by
#' their relative position along the cell (\code{x / length}, in quantile bins
#' so each bin holds as many points); per bin the mean x and the mean y of the
#' upper and the lower half of the cells are taken.
#'
#' Use the relative (rotated) coordinates \code{x_rel} and \code{y_rel}, with
#' \code{length} mapped to the cell length. Do not map \code{group} to the cell.
#'
#' @inheritParams ggplot2::stat_identity
#' @param geom The geom; by default an outline without fill.
#' @param bins Number of bins along the length of the cells.
#' @return A ggplot2 layer.
#' @section Aesthetics: \code{x}, \code{y} (required), \code{length} (the cell
#'   length, optional but recommended).
#' @family bactMAP layers
#' @examples
#' \dontrun{
#' ggplot2::ggplot(as.data.frame(bm, table = "outlines"),
#'                 ggplot2::aes(x_rel, y_rel, length = length)) +
#'   stat_mean_outline() +
#'   ggplot2::coord_fixed()
#' }
#' @export
stat_mean_outline <- function(mapping = NULL, data = NULL, geom = GeomCellOutline, position = "identity",
                              ..., bins = 20, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = StatMeanOutline, geom = geom,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(bins = bins, na.rm = na.rm, ...))
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
StatMeanOutline <- ggplot2::ggproto("StatMeanOutline", ggplot2::Stat,
  required_aes = c("x", "y"),
  optional_aes = c("length", "width"),
  dropped_aes = c("length", "width"),
  compute_group = function(data, scales, bins = 20) {
    mean_outline(data$x, data$y, data$length, bins)
  }
)

mean_outline <- function(x, y, length = NULL, bins = 20) {
  pos <- if (is.null(length)) x else x / length
  keep <- is.finite(pos) & is.finite(y)
  x <- x[keep]; y <- y[keep]; pos <- pos[keep]
  if (length(x) < 3) return(data.frame(x = numeric(0), y = numeric(0)))
  breaks <- unique(stats::quantile(pos, (0:bins) / bins))
  bin <- cut(pos, breaks, include.lowest = TRUE, labels = FALSE)
  up <- y > 0
  down <- y < 0
  mx <- tapply(x, bin, mean)
  yp <- tapply(y[up], factor(bin[up], levels = names(mx)), mean)
  ym <- tapply(y[down], factor(bin[down], levels = names(mx)), mean)
  ok <- !is.na(yp) & !is.na(ym)
  if (!is.null(length)) {
    half <- tapply(length[keep], bin, mean) / 2
    ok <- ok & abs(mx) <= half
  }
  mx <- as.vector(mx[ok]); yp <- as.vector(yp[ok]); ym <- as.vector(ym[ok])
  # upper half from left to right, lower half back
  data.frame(x = c(mx, rev(mx)), y = c(yp, rev(ym)))
}

# ---- projection --------------------------------------------------------------

#' Spot positions projected on one mean cell
#'
#' Scales the positions of spots (or object centres) in every cell to the mean
#' cell size of the panel, so cells of different sizes can be combined, and
#' shows their 2D density. This is the heatmap of \code{createPlotList()} and
#' \code{plotOverlay(type = "projection")}.
#'
#' Map \code{x}, \code{y} to the relative positions (\code{x_rel},
#' \code{y_rel}) and \code{length} (and \code{width}) to the cell size. Add
#' \code{\link{stat_mean_outline}()} to draw the mean cell around it.
#'
#' @inheritParams ggplot2::stat_density_2d
#' @param geom The geom; by default a raster coloured by density.
#' @param contour If \code{FALSE} (default), the density grid; if \code{TRUE},
#'   contour lines or bands as in \code{\link[ggplot2]{stat_density_2d}}.
#' @return A ggplot2 layer.
#' @section Aesthetics: \code{x}, \code{y} (required), \code{length},
#'   \code{width} (optional: without them positions are not scaled).
#' @section Computed variables: as \code{\link[ggplot2]{stat_density_2d}}:
#'   \code{density}, \code{ndensity}, \code{count}, \code{n}.
#' @family bactMAP layers
#' @examples
#' \dontrun{
#' spots <- as.data.frame(bm, table = "spots")
#' ggplot2::ggplot(spots, ggplot2::aes(x_rel, y_rel, length = length, width = width)) +
#'   stat_cell_projection() +
#'   scale_fill_bactmap() +
#'   ggplot2::coord_fixed()
#' }
#' @export
stat_cell_projection <- function(mapping = NULL, data = NULL, geom = "raster", position = "identity",
                                 ..., contour = FALSE, n = 100, h = NULL, adjust = c(1, 1),
                                 na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = StatCellProjection, geom = geom,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(contour = contour, n = n, h = h, adjust = adjust, na.rm = na.rm, ...))
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
StatCellProjection <- ggplot2::ggproto("StatCellProjection", ggplot2::StatDensity2d,
  optional_aes = c("length", "width"),
  dropped_aes = c("length", "width"),
  default_aes = ggplot2::aes(colour = NA, fill = ggplot2::after_stat(density), linewidth = 0.5, linetype = 1, alpha = NA, weight = 1),
  setup_data = function(data, params) {
    data <- ggplot2::ggproto_parent(ggplot2::StatDensity2d, StatCellProjection)$setup_data(data, params)
    scale_to_mean <- function(v, size) {
      if (is.null(size)) return(v)
      v * stats::ave(size, data$PANEL, FUN = function(s) mean(s, na.rm = TRUE)) / size
    }
    data$x <- scale_to_mean(data$x, data$length)
    data$y <- scale_to_mean(data$y, data$width)
    data <- data[is.finite(data$x) & is.finite(data$y), , drop = FALSE]
    # the scales were trained on the unscaled positions: the density grid spans
    # the scaled ones, widened to the mean cell (length x width) when known. One
    # grid for all panels, so the raster has even steps when faceted.
    half_mean <- function(size) if (is.null(size)) 0 else stats::ave(size, data$PANEL, FUN = function(s) mean(s, na.rm = TRUE)) / 2
    data$grid_x <- max(abs(data$x), half_mean(data$length))
    data$grid_y <- max(abs(data$y), half_mean(data$width))
    data
  },
  compute_panel = function(self, data, scales, ...) {
    rx <- c(-1, 1) * data$grid_x[1]
    ry <- c(-1, 1) * data$grid_y[1]
    data$grid_x <- data$grid_y <- NULL
    grid <- list(x = list(dimension = function(...) rx), y = list(dimension = function(...) ry))
    ggplot2::ggproto_parent(ggplot2::StatDensity2d, self)$compute_panel(data, grid, ...)
  }
)

# ---- demograph ---------------------------------------------------------------

#' Demograph: cells ordered by length
#'
#' \code{stat_demograph()} puts each cell at its rank by length (shortest
#' first) on the x axis, separately per panel, so facets work. Use it with
#' points for spot positions along the cell (the length plot of
#' \code{createPlotList()}), or with \code{geom = "tile"} and a fill for
#' fluorescence profiles. \code{geom_cell_poles()} draws the cell poles
#' (\eqn{\pm} length / 2) at the same ranks.
#'
#' The rank is computed from the cells in the layer's data, so use the same
#' data for both layers.
#'
#' @inheritParams ggplot2::stat_identity
#' @param geom The geom (\code{"point"} for \code{stat_demograph()},
#'   \code{"step"} for \code{geom_cell_poles()}).
#' @param relative If \code{TRUE}, positions are divided by the cell length
#'   (and the poles are at \eqn{\pm} 0.5).
#' @return A ggplot2 layer.
#' @section Aesthetics: \code{y} (\code{stat_demograph()} only), \code{length}
#'   and \code{cell} (an identifier of the cell, e.g. \code{cell_id}).
#' @section Computed variables: \code{rank}: the rank of the cell by length.
#' @family bactMAP layers
#' @examples
#' \dontrun{
#' spots <- as.data.frame(bm, table = "spots")
#' ggplot2::ggplot(spots, ggplot2::aes(y = x_rel, length = length, cell = cell_id)) +
#'   stat_demograph() +
#'   geom_cell_poles()
#' }
#' @export
stat_demograph <- function(mapping = NULL, data = NULL, geom = "point", position = "identity",
                           ..., relative = FALSE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = StatDemograph, geom = geom,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(relative = relative, na.rm = na.rm, ...))
}

#' @rdname stat_demograph
#' @export
geom_cell_poles <- function(mapping = NULL, data = NULL, geom = "step", position = "identity",
                            ..., relative = FALSE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = StatCellPoles, geom = geom,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(relative = relative, na.rm = na.rm, ...))
}

# rank of each row's cell by length within the data (ties: first come first)
length_rank <- function(cell, length) {
  first <- !duplicated(cell)
  cells <- cell[first]
  r <- rank(length[first], ties.method = "first")
  r[match(cell, cells)]
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
StatDemograph <- ggplot2::ggproto("StatDemograph", ggplot2::Stat,
  required_aes = c("y", "length", "cell"),
  dropped_aes = c("length", "width", "cell"),
  default_aes = ggplot2::aes(x = ggplot2::after_stat(rank)),
  compute_panel = function(data, scales, relative = FALSE) {
    data$rank <- length_rank(data$cell, data$length)
    if (relative) data$y <- data$y / data$length
    data
  }
)

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
StatCellPoles <- ggplot2::ggproto("StatCellPoles", ggplot2::Stat,
  required_aes = c("length", "cell"),
  dropped_aes = c("length", "width", "cell"),
  compute_panel = function(data, scales, relative = FALSE) {
    data <- data[!duplicated(data$cell), , drop = FALSE]
    data$rank <- length_rank(data$cell, data$length)
    data <- data[order(data$rank), , drop = FALSE]
    half <- if (relative) rep(0.5, nrow(data)) else data$length / 2
    out <- rbind(transform(data, pole = half, side = 1L), transform(data, pole = -half, side = 2L))
    # a y mapped for the spots (inherited from the plot) is replaced by the poles
    out$x <- out$rank
    out$y <- out$pole
    # one line per pole, and per colour or line type; not per cell
    keys <- out[intersect(c("colour", "linetype"), names(out))]
    keys$side <- out$side
    out$group <- as.integer(interaction(keys, drop = TRUE, lex.order = TRUE))
    out
  }
)

# ---- kymograph ---------------------------------------------------------------

#' Kymograph or demograph of fluorescence along the cells
#'
#' Bins positions along each cell into \code{bins} equal parts and averages
#' the fluorescence per bin, per row of the plot. The rows (\code{y}) can be
#' the frames of a time lapse (a kymograph) or the rank of the cells by length
#' (a demograph). This replaces \code{prepForKymo()} + \code{bactKymo()}.
#'
#' With \code{length} mapped, positions are divided by the cell length
#' (\code{relative = TRUE}); without it, each row is scaled to its own range.
#'
#' @inheritParams ggplot2::stat_identity
#' @param geom The geom; by default tiles.
#' @param bins Number of bins along the cell.
#' @param normalise If \code{TRUE}, the fluorescence of each row is divided by
#'   its maximum.
#' @return A ggplot2 layer.
#' @section Aesthetics: \code{x} (position along the cell), \code{y} (row),
#'   \code{fill} (fluorescence), \code{length} (optional).
#' @family bactMAP layers
#' @examples
#' \dontrun{
#' # pixels of one cell over time, from extr_OriginalCells()
#' ggplot2::ggplot(pixels, ggplot2::aes(X_rot, frame, fill = values, length = max.length)) +
#'   stat_kymograph() +
#'   scale_fill_bactmap()
#' }
#' @export
stat_kymograph <- function(mapping = NULL, data = NULL, geom = "tile", position = "identity",
                           ..., bins = 25, normalise = TRUE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = StatKymograph, geom = geom,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(bins = bins, normalise = normalise, na.rm = na.rm, ...))
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
StatKymograph <- ggplot2::ggproto("StatKymograph", ggplot2::Stat,
  required_aes = c("x", "y", "fill"),
  optional_aes = "length",
  dropped_aes = "length",
  compute_group = function(data, scales, bins = 25, normalise = TRUE) {
    row <- data$y
    pos <- if (!is.null(data$length)) {
      data$x / data$length
    } else {
      lo <- stats::ave(data$x, row, FUN = min)
      hi <- stats::ave(data$x, row, FUN = max)
      ifelse(hi > lo, (data$x - lo) / (hi - lo) - 0.5, 0)
    }
    keep <- is.finite(pos) & abs(pos) <= 0.5 & is.finite(data$fill)
    breaks <- seq(-0.5, 0.5, length.out = bins + 1)
    bin <- cut(pos[keep], breaks, include.lowest = TRUE, labels = FALSE)
    agg <- stats::aggregate(list(fill = data$fill[keep]), list(y = row[keep], bin = bin), mean)
    if (normalise) agg$fill <- agg$fill / stats::ave(agg$fill, agg$y, FUN = function(f) max(f, na.rm = TRUE))
    data.frame(x = (breaks[agg$bin] + breaks[agg$bin + 1]) / 2, y = agg$y, fill = agg$fill,
               width = 1 / bins, PANEL = data$PANEL[1], group = data$group[1])
  }
)

# ---- rotated pixels ----------------------------------------------------------

#' Image pixels of turned cells
#'
#' Draws each pixel as a square turned by \code{angle} (radians) around its
#' centre: the pixels of an image, shown in the coordinates of a cell that was
#' laid flat. The corners are computed when drawing, so the data hold one row
#' per pixel.
#'
#' @inheritParams ggplot2::geom_tile
#' @param pixel_size Side of a pixel in data units (1 for pixel coordinates).
#' @return A ggplot2 layer.
#' @section Aesthetics: \code{x}, \code{y} (the pixel centre, required),
#'   \code{angle} (radians, default 0), \code{fill}, \code{colour},
#'   \code{alpha}.
#' @family bactMAP layers
#' @export
geom_rotated_pixel <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity",
                               ..., pixel_size = 1, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = stat, geom = GeomRotatedPixel,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = list(pixel_size = pixel_size, na.rm = na.rm, ...))
}

#' @rdname bactmap-ggproto
#' @format NULL
#' @usage NULL
#' @export
GeomRotatedPixel <- ggplot2::ggproto("GeomRotatedPixel", ggplot2::Geom,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(fill = "grey50", colour = NA, alpha = NA, angle = 0, linewidth = 0.1),
  extra_params = c("na.rm", "pixel_size"),
  setup_data = function(data, params) {
    h <- (if (is.null(params$pixel_size)) 1 else params$pixel_size) * sqrt(2) / 2
    # extent of the turned squares, so the scales include whole pixels
    transform(data, xmin = x - h, xmax = x + h, ymin = y - h, ymax = y + h)
  },
  draw_panel = function(data, panel_params, coord, pixel_size = 1) {
    n <- nrow(data)
    if (n == 0) return(grid::nullGrob())
    h <- pixel_size / 2
    dx <- rep(c(-1, 1, 1, -1), n) * h
    dy <- rep(c(-1, -1, 1, 1), n) * h
    a <- rep(data$angle, each = 4)
    corners <- data.frame(x = rep(data$x, each = 4) + dx * cos(a) - dy * sin(a),
                          y = rep(data$y, each = 4) + dx * sin(a) + dy * cos(a))
    corners <- coord$transform(corners, panel_params)
    grid::polygonGrob(corners$x, corners$y, id = rep(seq_len(n), each = 4), default.units = "native",
                      gp = grid::gpar(fill = ggplot2::alpha(data$fill, data$alpha),
                                      col = data$colour, lwd = data$linewidth * ggplot2::.pt))
  },
  draw_key = ggplot2::draw_key_polygon
)

# ---- scales and theme --------------------------------------------------------

#' bactMAP colour scales and theme
#'
#' Continuous fill and colour scales with the bactMAP palettes (see
#' \code{\link{showCurrentPalettes}()}; add your own with
#' \code{\link{addPalette}()}), and a plain theme for cell plots.
#'
#' @param palette Name of a bactMAP palette.
#' @param ... Passed to \code{\link[ggplot2]{scale_fill_gradientn}} or
#'   \code{\link[ggplot2]{theme_minimal}}.
#' @param dark If \code{TRUE}, a black panel background (for heatmaps whose
#'   palette starts at black).
#' @return A ggplot2 scale or theme.
#' @family bactMAP layers
#' @export
scale_fill_bactmap <- function(palette = "GreenYellow", ...) {
  ggplot2::scale_fill_gradientn(colours = bactmap_palette(palette), ...)
}

#' @rdname scale_fill_bactmap
#' @export
scale_colour_bactmap <- function(palette = "GreenYellow", ...) {
  ggplot2::scale_colour_gradientn(colours = bactmap_palette(palette), ...)
}

#' @rdname scale_fill_bactmap
#' @export
theme_bactmap <- function(..., dark = FALSE) {
  t <- ggplot2::theme_minimal(...) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
  if (dark) {
    t <- t + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "black", colour = NA),
                            panel.grid = ggplot2::element_blank())
  }
  t
}

bactmap_palette <- function(palette) {
  pals <- get(colopts, envir = colEnv)
  if (!palette %in% names(pals)) {
    cli::cli_abort(c("Unknown palette {.val {palette}}.", i = "Choose one of {.val {names(pals)}}, or add one with {.fn addPalette}."))
  }
  unlist(pals[[palette]])
}
