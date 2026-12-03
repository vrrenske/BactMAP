## The bactmap data model -----------------------------------------------------
##
## One object with related tables, linked by integer keys. Every fact is stored
## once: cell dimensions live in `cells`, not on every outline point, and every
## relative coordinate is called x_rel / y_rel in the unit of `meta$units`.
##
##   cells            cell_id | frame | cell | (condition | channel) | length | width | area | angle | x_mid | y_mid | ...
##   outlines         cell_id | vertex | x | y | x_rel | y_rel
##   spots            spot_id | cell_id | frame | x | y | x_rel | y_rel | ...
##   objects          object_id | cell_id | frame | x | y | x_rel | y_rel | length | width | area | ...
##   object_outlines  object_id | vertex | x | y | x_rel | y_rel
##   meta             pixel_size, units, source, bactmap_version
##
## x / y are image coordinates and always in pixels (so they can be drawn on top
## of the image). x_rel / y_rel, length, width and area are in `meta$units`:
## "um" when a pixel size is known, otherwise "px".

bm_tables <- c("cells", "outlines", "spots", "objects", "object_outlines")

or_null <- function(a, b) if (is.null(a)) b else a

#' The bactmap data object
#'
#' A \code{bactmap} object holds the cells, cell outlines, spots and objects of
#' one experiment as separate tables that are linked by \code{cell_id} and
#' \code{object_id}. Per-cell values (length, width, area, ...) are stored once
#' per cell, and all coordinates relative to the cell centre are called
#' \code{x_rel} / \code{y_rel}.
#'
#' \code{new_bactmap()} builds the object from tables. \code{as_bactmap()}
#' converts the output of the \code{extr_*()} import functions (or a list with
#' elements \code{mesh}, \code{spots_relative} and \code{object_relative}) and
#' converts sizes to micron when a pixel size is known.
#'
#' @param cells,outlines,spots,objects,object_outlines data frames; see Details.
#' @param meta list with \code{pixel_size}, \code{units} and \code{source}.
#' @param extra named list of other data that came with the import (e.g. the
#'   raw \code{cellList}); kept as they are.
#' @param x an object to convert.
#' @param pixel_size size of a pixel in micron: a number, or the name of a
#'   conversion factor added with \code{\link{addPixels2um}}. Defaults to the
#'   \code{pixel2um} stored in \code{x}. Use 1 to keep everything in pixels.
#' @param source name of the software the data came from.
#' @param ... unused.
#'
#' @details
#' \describe{
#'   \item{cells}{one row per cell per frame: \code{cell_id}, \code{frame},
#'     \code{cell}, optionally \code{condition} and \code{channel}, and
#'     \code{length}, \code{width}, \code{area}, \code{angle}, \code{x_mid},
#'     \code{y_mid} plus any other per-cell column of the input.}
#'   \item{outlines}{one row per outline point: \code{cell_id}, \code{vertex},
#'     \code{x}, \code{y}, \code{x_rel}, \code{y_rel}.}
#'   \item{spots}{one row per spot: \code{spot_id}, \code{cell_id},
#'     \code{frame}, \code{x}, \code{y}, \code{x_rel}, \code{y_rel} plus extra
#'     columns such as \code{trajectory}. Detected spots that are not inside a
#'     cell have \code{cell_id} \code{NA}.}
#'   \item{objects}{one row per object: \code{object_id}, \code{cell_id},
#'     \code{frame}, centre \code{x}, \code{y}, \code{x_rel}, \code{y_rel} and
#'     \code{length}, \code{width}, \code{area} when known.}
#'   \item{object_outlines}{one row per object outline point.}
#' }
#' \code{x}, \code{y}, \code{x_mid} and \code{y_mid} are image coordinates in
#' pixels. \code{x_rel}, \code{y_rel}, \code{length}, \code{width} and
#' \code{area} are in \code{meta$units}. Derived numbers (spot counts, cell
#' rank, size groups) are not stored; compute them when needed.
#'
#' The \code{extr_*()} functions return a \code{bactmap}. Old code that uses
#' \code{out$mesh}, \code{out$spots_relative} etc. keeps working: these names
#' give the old tables (with a warning once per session). Set
#' \code{options(bactMAP.output = "legacy")} to get the old list format from the
#' import functions.
#'
#' @return a \code{bactmap} object.
#' @seealso \code{\link{bm_cells}} to get the tables, \code{\link{write_bactmap}}
#'   to save them, \code{\link{as_legacy}} for the old list format.
#' @examples
#' cells <- data.frame(cell_id = 1L, frame = 1L, cell = 1L, length = 2, width = 1)
#' bm <- new_bactmap(cells, meta = list(pixel_size = 0.0645, units = "um"))
#' bm
#' @export
new_bactmap <- function(cells, outlines = NULL, spots = NULL, objects = NULL,
                        object_outlines = NULL, meta = list(), extra = list()) {
  tabs <- list(cells = cells, outlines = outlines, spots = spots,
               objects = objects, object_outlines = object_outlines)
  tabs <- lapply(tabs, function(t) if (is.null(t)) NULL else tibble::as_tibble(as.data.frame(t)))
  meta <- utils::modifyList(list(pixel_size = 1, units = "px", source = NA_character_,
                                 bactmap_version = as.character(utils::packageVersion("bactMAP"))),
                            meta)
  x <- structure(c(tabs, list(meta = meta, extra = extra)), class = "bactmap")
  validate_bactmap(x)
}

validate_bactmap <- function(x) {
  if (is.null(x$cells) || !"cell_id" %in% names(x$cells)) {
    cli::cli_abort("A bactmap needs a {.field cells} table with a {.field cell_id} column.")
  }
  if (anyDuplicated(x$cells$cell_id)) {
    cli::cli_abort("{.field cell_id} must be unique in the {.field cells} table.")
  }
  for (t in c("outlines", "spots", "objects")) {
    d <- x[[t]]
    if (!is.null(d) && "cell_id" %in% names(d) && !all(d$cell_id %in% c(x$cells$cell_id, NA))) {
      cli::cli_abort("The {.field {t}} table refers to a {.field cell_id} that is not in {.field cells}.")
    }
  }
  if (!is.null(x$object_outlines) && !all(x$object_outlines$object_id %in% or_null(x$objects$object_id, integer()))) {
    cli::cli_abort("{.field object_outlines} refers to an {.field object_id} that is not in {.field objects}.")
  }
  x
}

#' @rdname new_bactmap
#' @export
as_bactmap <- function(x, ...) {
  UseMethod("as_bactmap")
}

#' @rdname new_bactmap
#' @export
as_bactmap.bactmap <- function(x, ...) {
  x
}

#' @rdname new_bactmap
#' @export
as_bactmap.list <- function(x, pixel_size = NULL, source = NA_character_, ...) {
  if (is.null(x$mesh)) {
    cli::cli_abort("{.arg x} needs a {.field mesh} element with the cell outlines.")
  }
  old_p <- if (is.null(x$pixel2um)) 1 else unname(as.numeric(x$pixel2um))[1]
  ps <- resolve_pixel_size(pixel_size, default = old_p)
  bm_from_legacy(mesh = x$mesh,
                 spots = or_null(x$spots_relative, x$spotframe),
                 all_spots = if (!is.null(x$spots_relative)) x$spotframe,
                 objects = or_null(x$object_relative, x$objectframe),
                 extra = x[setdiff(names(x), legacy_elements)],
                 old_p = old_p, ps = ps, source = source)
}

# elements of the old list format that become bactmap tables
legacy_elements <- c("mesh", "spots_relative", "spotframe", "object_relative", "objectframe", "pixel2um")

#' @rdname new_bactmap
#' @export
as_bactmap.data.frame <- function(x, pixel_size = NULL, source = NA_character_, ...) {
  as_bactmap.list(list(mesh = x), pixel_size = pixel_size, source = source)
}

resolve_pixel_size <- function(pixel_size, default = 1) {
  if (is.null(pixel_size)) return(default)
  if (is.character(pixel_size)) {
    p <- unlist(get(magnificationList, envir = magEnv)[pixel_size])
    if (!is.numeric(p)) {
      cli::cli_abort("Pixel size {.val {pixel_size}} not found. Give a number or add it with {.fn addPixels2um}.")
    }
    return(unname(p))
  }
  if (!is.numeric(pixel_size) || length(pixel_size) != 1 || !(pixel_size > 0)) {
    cli::cli_abort("{.arg pixel_size} must be one positive number (micron per pixel).")
  }
  pixel_size
}

# snake_case column names: "max.length" -> "max_length", "fluorMean" -> "fluor_mean"
snake_case <- function(x) {
  x <- gsub("([a-z0-9])([A-Z])", "\\1_\\2", x)
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  gsub("^_|_$", "", x)
}

# whole-number doubles as integers (smaller, and clearly IDs)
as_id <- function(v) {
  if (is.double(v) && all(is.na(v) | v == round(v)) && all(abs(v) < .Machine$integer.max, na.rm = TRUE)) {
    return(as.integer(v))
  }
  v
}

# columns (other than `skip`) whose value is the same on every row of a group
constant_columns <- function(d, g, first, skip) {
  keep <- character()
  for (n in setdiff(names(d), skip)) {
    v <- d[[n]]
    if (!is.atomic(v)) next
    f <- v[first][g]
    same <- (is.na(v) & is.na(f)) | (!is.na(v) & !is.na(f) & v == f)
    if (all(same)) keep <- c(keep, n)
  }
  keep
}

# add extra columns of `d` (one value per group) to table `out`, snake_case names
add_extras <- function(out, d, cols, rows, rename = character()) {
  for (n in cols) {
    nm <- if (n %in% names(rename)) rename[[n]] else snake_case(n)
    if (nm %in% names(out) || nm == "") next
    out[[nm]] <- d[[n]][rows]
  }
  out
}

# value of the first existing column, times a factor; NA if none exists
pick <- function(d, cols, factor = 1, rows = seq_len(nrow(d))) {
  for (n in names(cols)) {
    if (n %in% names(d)) return(d[[n]][rows] * cols[[n]] * factor)
  }
  rep(NA_real_, length(rows))
}

key_of <- function(d, cols) {
  do.call(paste, c(unname(lapply(d[cols], as.character)), list(sep = "\r")))
}

# Convert the old list format (mesh / spots_relative / object_relative tables
# with per-cell values on every row, and both pixel and micron columns).
# old_p: pixel size used for the micron columns of the input; ps: pixel size
# of the result (1 = keep pixels).
bm_from_legacy <- function(mesh, spots = NULL, all_spots = NULL, objects = NULL, extra = list(), old_p = 1, ps = old_p,
                           source = NA_character_) {
  mesh <- as.data.frame(mesh)
  if (!"frame" %in% names(mesh)) mesh$frame <- 1
  key_cols <- intersect(c("condition", "channel", "class", "frame", "cell"), names(mesh))
  key <- key_of(mesh, key_cols)
  g <- group_index(key)
  first <- match(seq_len(max(g)), g)

  # ---- cells
  cells <- data.frame(cell_id = seq_along(first))
  for (n in key_cols) cells[[n]] <- mesh[[n]][first]
  cells$length <- pick(mesh, c(max.length = ps, max_um = ps / old_p), rows = first)
  cells$width <- pick(mesh, c(max.width = ps, maxwum = ps / old_p), rows = first)
  cells$area <- pick(mesh, c(area = ps^2, area_um = (ps / old_p)^2), rows = first)
  cells$angle <- pick(mesh, c(angle = 1), rows = first)
  cells$x_mid <- pick(mesh, c(Xmid = 1), rows = first)
  cells$y_mid <- pick(mesh, c(Ymid = 1), rows = first)
  mesh_known <- c(key_cols, "X", "Y", "num", "X_rot", "Y_rot", "Xrot_micron", "Yrot_micron",
                  "max.length", "max.width", "area", "angle", "Xmid", "Ymid", "max_um", "maxwum",
                  "area_um", "length", "steplength", "xy", "x0", "y0", "x1", "y1", "pointN",
                  "cellframe", "cellnum")
  per_cell <- constant_columns(mesh, g, first, mesh_known)
  cells <- add_extras(cells, mesh, per_cell, first, rename = c(cellID = "source_id"))
  per_vertex <- setdiff(names(mesh)[vapply(mesh, is.atomic, logical(1))], c(mesh_known, per_cell))

  # ---- outlines
  vertex <- if ("num" %in% names(mesh)) mesh$num else sequence(tabulate(g))
  ord <- order(g, vertex)
  outlines <- data.frame(cell_id = g[ord], vertex = vertex[ord],
                         x = mesh$X[ord], y = mesh$Y[ord],
                         x_rel = pick(mesh, c(X_rot = ps, Xrot_micron = ps / old_p), rows = ord),
                         y_rel = pick(mesh, c(Y_rot = ps, Yrot_micron = ps / old_p), rows = ord))
  if ("xy" %in% names(mesh)) outlines$side <- mesh$xy[ord]
  outlines <- add_extras(outlines, mesh, per_vertex, ord)

  # ---- spots: the spots inside cells, plus (cell_id NA) the other detected spots
  spot_known <- c(key_cols, "x", "y", "l", "d", "Lmid", "Dum", "pole1", "pole2", "max.length",
                  "max.width", "max_um", "maxwum", "area", "area_um", "cellnum", "cellframe",
                  "num", "spot", "totalspot", "pip", "cellID", "X_rot", "Y_rot")
  spot_tab <- NULL
  if (!is.null(spots) && nrow(spots) > 0) {
    spots <- as.data.frame(spots)
    spots <- spots[!(is.na(spots$x) & is.na(spots$y)), , drop = FALSE] # cells without spots
    spot_keys <- intersect(key_cols, names(spots))
    cell_id <- if (identical(spot_keys, key_cols)) match(key_of(spots, key_cols), key[first]) else rep(NA_integer_, nrow(spots))
    spot_tab <- data.frame(cell_id = cell_id,
                           frame = or_null(spots$frame, rep(NA, nrow(spots))),
                           x = spots$x, y = spots$y,
                           x_rel = pick(spots, c(Lmid = ps / old_p, l = ps)),
                           y_rel = pick(spots, c(Dum = ps / old_p, d = ps)))
    spot_tab <- add_extras(spot_tab, spots, setdiff(names(spots), spot_known), seq_len(nrow(spots)))
  }
  if (!is.null(all_spots) && nrow(all_spots) > 0) {
    all_spots <- as.data.frame(all_spots)
    kc <- intersect(c("frame", "x", "y"), names(all_spots))
    placed <- if (is.null(spot_tab)) character() else key_of(spot_tab, kc)
    rest <- all_spots[!key_of(all_spots, kc) %in% placed & !(is.na(all_spots$x) & is.na(all_spots$y)), , drop = FALSE]
    if (nrow(rest) > 0) {
      rest_tab <- data.frame(cell_id = rep(NA_integer_, nrow(rest)),
                             frame = as.integer(or_null(rest$frame, rep(NA, nrow(rest)))), # some importers store it as text
                             x = rest$x, y = rest$y, x_rel = NA_real_, y_rel = NA_real_)
      rest_tab <- add_extras(rest_tab, rest, setdiff(names(rest), spot_known), seq_len(nrow(rest)))
      spot_tab <- as.data.frame(dplyr::bind_rows(spot_tab, rest_tab))
    }
  }
  if (!is.null(spot_tab)) {
    spot_tab <- cbind(spot_id = seq_len(nrow(spot_tab)), spot_tab)
  }

  # ---- objects
  obj_tab <- NULL
  obj_outlines <- NULL
  if (!is.null(objects) && nrow(objects) > 0) {
    objects <- as.data.frame(objects)
    objects <- objects[!is.na(objects$ob_x) & !is.na(objects$ob_y), , drop = FALSE] # cells without objects
  }
  if (!is.null(objects) && nrow(objects) > 0) {
    obj_key_cols <- intersect(c("condition", "channel", "frame", "obID"), names(objects))
    og <- group_index(key_of(objects, obj_key_cols))
    ofirst <- match(seq_len(max(og)), og)
    obj_cell_keys <- intersect(key_cols, names(objects))
    cell_id <- if (identical(obj_cell_keys, key_cols)) match(key_of(objects, key_cols)[ofirst], key[first]) else rep(NA_integer_, length(ofirst))
    centre_x <- if ("centre_x" %in% names(objects)) objects$centre_x[ofirst] else as.vector(tapply(objects$ob_x, og, mean))
    centre_y <- if ("centre_y" %in% names(objects)) objects$centre_y[ofirst] else as.vector(tapply(objects$ob_y, og, mean))
    obj_tab <- data.frame(object_id = seq_along(ofirst), cell_id = cell_id,
                          frame = or_null(objects$frame[ofirst], rep(NA, length(ofirst))),
                          x = centre_x, y = centre_y,
                          x_rel = pick(objects, c(Lmid = ps / old_p), rows = ofirst),
                          y_rel = pick(objects, c(Dum = ps / old_p), rows = ofirst),
                          length = pick(objects, c(oblength = ps), rows = ofirst),
                          width = pick(objects, c(obwidth = ps), rows = ofirst),
                          area = pick(objects, c(obarea = ps^2), rows = ofirst))
    obj_known <- c(key_cols, "obID", "obpath", "obnum", "max.length", "max.width", "Dum", "Lmid",
                   "ob_out_x", "ob_out_y", "num", "pole1", "pole2", "max_um", "maxwum", "ob_x",
                   "ob_y", "oblength", "obwidth", "obarea", "centre_x", "centre_y", "pip", "l", "d",
                   "cellID", "obarea_um", "oblength_um", "obwidth_um", "angle")
    obj_tab <- add_extras(obj_tab, objects, constant_columns(objects, og, ofirst, obj_known), ofirst,
                          rename = c(obID = "source_id"))
    if ("obID" %in% names(objects)) obj_tab$source_id <- as.character(objects$obID[ofirst])

    overtex <- if ("obpath" %in% names(objects)) objects$obpath else sequence(tabulate(og))
    oord <- order(og, overtex)
    obj_outlines <- data.frame(object_id = og[oord], vertex = overtex[oord],
                               x = objects$ob_x[oord], y = objects$ob_y[oord],
                               x_rel = pick(objects, c(ob_out_x = ps / old_p), rows = oord),
                               y_rel = pick(objects, c(ob_out_y = ps / old_p), rows = oord))
  }

  tidy <- function(d) {
    if (is.null(d)) return(NULL)
    for (n in intersect(names(d), c("cell_id", "spot_id", "object_id", "vertex", "frame", "cell"))) d[[n]] <- as_id(d[[n]])
    for (n in intersect(names(d), c("condition", "channel"))) d[[n]] <- factor(d[[n]], levels = unique(d[[n]]))
    d
  }
  new_bactmap(cells = tidy(cells), outlines = tidy(outlines), spots = tidy(spot_tab),
              objects = tidy(obj_tab), object_outlines = tidy(obj_outlines),
              meta = list(pixel_size = ps, units = if (ps == 1) "px" else "um", source = source),
              extra = extra)
}

#' Get the tables of a bactmap object
#'
#' @param x a \code{bactmap} object (see \code{\link{new_bactmap}}).
#' @return a tibble (\code{NULL} if the table is absent); \code{bm_meta()}
#'   returns a list.
#' @examples
#' cells <- data.frame(cell_id = 1:2, frame = 1L, cell = 1:2, length = c(2, 3))
#' bm <- new_bactmap(cells)
#' bm_cells(bm)
#' @export
bm_cells <- function(x) bm_table(x, "cells")

#' @rdname bm_cells
#' @export
bm_outlines <- function(x) bm_table(x, "outlines")

#' @rdname bm_cells
#' @export
bm_spots <- function(x) bm_table(x, "spots")

#' @rdname bm_cells
#' @export
bm_objects <- function(x) bm_table(x, "objects")

#' @rdname bm_cells
#' @export
bm_object_outlines <- function(x) bm_table(x, "object_outlines")

#' @rdname bm_cells
#' @export
bm_meta <- function(x) bm_table(x, "meta")

bm_table <- function(x, name) {
  if (!inherits(x, "bactmap")) cli::cli_abort("{.arg x} must be a {.cls bactmap} object; see {.fn as_bactmap}.")
  x[[name]]
}

#' @export
print.bactmap <- function(x, ...) {
  n <- function(t) if (is.null(x[[t]])) 0L else nrow(x[[t]])
  cat("<bactmap>", n("cells"), "cells",
      if (!is.null(x$cells$frame)) paste("in", length(unique(x$cells$frame)), "frame(s)"),
      "|", n("outlines"), "outline points |", n("spots"), "spots |", n("objects"), "objects\n")
  m <- x$meta
  cat("units:", m$units,
      if (!identical(m$units, "px")) paste0("(pixel size ", signif(m$pixel_size, 4), " um)"),
      if (!is.na(m$source)) paste("| source:", m$source), "\n")
  other <- x$extra
  if (length(other)) cat("also:", paste(names(other), collapse = ", "), "\n")
  invisible(x)
}

#' Flat table of a bactmap object
#'
#' Joins one table of a \code{bactmap} with the cell (and object) data it refers
#' to, for when you want everything in one data frame.
#'
#' @param x a \code{bactmap} object.
#' @param row.names,optional unused.
#' @param table which table: \code{"cells"}, \code{"outlines"}, \code{"spots"},
#'   \code{"objects"} or \code{"object_outlines"}.
#' @param ... unused.
#' @return a data frame (or tibble for \code{as_tibble()}). Columns of the cell a
#'   row belongs to are added; where a name is taken they get the suffix
#'   \code{_cell} (e.g. \code{length_cell} for objects).
#' @export
as.data.frame.bactmap <- function(x, row.names = NULL, optional = FALSE, table = "spots", ...) {
  as.data.frame(bm_flat(x, table))
}

#' @rdname as.data.frame.bactmap
#' @exportS3Method tibble::as_tibble
as_tibble.bactmap <- function(x, ..., table = "spots") {
  bm_flat(x, table)
}

bm_flat <- function(x, table) {
  table <- match.arg(table, bm_tables)
  d <- x[[table]]
  if (is.null(d)) cli::cli_abort("This bactmap has no {.field {table}} table.")
  if (table == "object_outlines") {
    d <- dplyr::left_join(d, x$objects, by = "object_id", suffix = c("", "_object"))
  }
  if (table != "cells" && "cell_id" %in% names(d)) {
    cells <- x$cells
    if ("frame" %in% names(d)) cells$frame <- NULL
    d <- dplyr::left_join(d, cells, by = "cell_id", suffix = c("", "_cell"))
  }
  d
}

#' Convert a bactmap to the old list format
#'
#' Returns the list of data frames that the \code{extr_*()} functions return
#' (\code{mesh}, \code{spots_relative}, \code{object_relative} and
#' \code{pixel2um}), with per-cell values repeated on every row and both pixel
#' and micron columns. The plotting functions call this for you when they are
#' given a \code{bactmap}.
#'
#' @param x a \code{bactmap} object.
#' @return a named list of data frames.
#' @export
as_legacy <- function(x) {
  x <- as_bactmap(x)
  ps <- x$meta$pixel_size
  cells <- as.data.frame(x$cells)
  out <- list()

  key_cols <- intersect(c("frame", "cell", "condition", "channel", "class"), names(cells))
  extra <- setdiff(names(cells), c("cell_id", key_cols, "length", "width", "area", "angle", "x_mid", "y_mid"))
  cell_cols <- function(rows) {
    d <- cells[rows, key_cols, drop = FALSE]
    d$max.length <- cells$length[rows] / ps
    d$max.width <- cells$width[rows] / ps
    d$area <- cells$area[rows] / ps^2
    d$max_um <- cells$length[rows]
    d$maxwum <- cells$width[rows]
    d$area_um <- cells$area[rows]
    d
  }

  if (!is.null(x$outlines)) {
    o <- as.data.frame(x$outlines)
    r <- match(o$cell_id, cells$cell_id)
    mesh <- data.frame(X = o$x, Y = o$y, num = o$vertex)
    mesh <- cbind(mesh, cell_cols(r))
    mesh$angle <- cells$angle[r]
    mesh$Xmid <- cells$x_mid[r]
    mesh$Ymid <- cells$y_mid[r]
    mesh$X_rot <- o$x_rel / ps
    mesh$Y_rot <- o$y_rel / ps
    mesh$Xrot_micron <- o$x_rel
    mesh$Yrot_micron <- o$y_rel
    if ("side" %in% names(o)) mesh$xy <- o$side
    for (n in extra) mesh[[n]] <- cells[[n]][r]
    for (n in setdiff(names(o), c("cell_id", "vertex", "x", "y", "x_rel", "y_rel", "side"))) mesh[[n]] <- o[[n]]
    rownames(mesh) <- NULL
    out$mesh <- drop_empty_cols(mesh)
  }

  cell_rank <- rank(cells$length, ties.method = "first")

  # the old tables have one row with empty coordinates for each cell without spots/objects
  add_empty_cells <- function(d) {
    empty <- setdiff(cells$cell_id, d$cell_id)
    if (length(empty) == 0) return(d)
    e <- d[rep(NA_integer_, length(empty)), , drop = FALSE]
    e$cell_id <- empty
    e <- rbind(d, e)
    e[order(match(e$cell_id, cells$cell_id)), , drop = FALSE]
  }

  if (!is.null(x$spots)) {
    s <- as.data.frame(x$spots)
    # all detected spots
    sf <- data.frame(x = s$x, y = s$y, frame = s$frame)
    for (n in setdiff(names(s), c("spot_id", "cell_id", "frame", "x", "y", "x_rel", "y_rel"))) sf[[n]] <- s[[n]]
    out$spotframe <- sf
    # spots placed in a cell
    s <- add_empty_cells(s[!is.na(s$cell_id) & !is.na(s$x_rel), , drop = FALSE])
    r <- match(s$cell_id, cells$cell_id)
    has <- !is.na(s$spot_id)
    sp <- data.frame(x = s$x, y = s$y)
    sp <- cbind(sp, cell_cols(r))
    sp$l <- s$x_rel / ps
    sp$d <- s$y_rel / ps
    sp$Lmid <- s$x_rel
    sp$Dum <- s$y_rel
    sp$pole1 <- -cells$length[r] / 2
    sp$pole2 <- cells$length[r] / 2
    sp$spot <- ifelse(has, stats::ave(seq_along(r), r, FUN = seq_along), 0)
    sp$totalspot <- stats::ave(as.numeric(has), r, FUN = sum)
    sp$cellnum <- cell_rank[r]
    for (n in setdiff(names(s), c("spot_id", "cell_id", "frame", "x", "y", "x_rel", "y_rel"))) sp[[n]] <- s[[n]]
    # rows ordered and numbered by cell length, as mergeframes() did
    sp <- sp[order(sp$max.length), , drop = FALSE]
    sp$num <- seq_len(nrow(sp))
    rownames(sp) <- NULL
    out$spots_relative <- drop_empty_cols(sp)
  }

  if (!is.null(x$objects) && !is.null(x$object_outlines)) {
    ob <- as.data.frame(x$objects)
    oo <- as.data.frame(x$object_outlines)
    k <- match(oo$object_id, ob$object_id)
    out$objectframe <- data.frame(frame = ob$frame[k], ob_x = oo$x, ob_y = oo$y, obpath = oo$vertex,
                                  obID = if ("source_id" %in% names(ob)) ob$source_id[k] else ob$object_id[k])
    k <- match(oo$object_id, ob$object_id)
    oo$cell_id <- ob$cell_id[k]
    oo <- add_empty_cells(oo[!is.na(oo$cell_id), , drop = FALSE])
    k <- match(oo$object_id, ob$object_id)
    r <- match(oo$cell_id, cells$cell_id)
    obnum <- stats::ave(ob$object_id, ob$cell_id, FUN = seq_along)
    od <- cell_cols(r)
    od$obpath <- oo$vertex
    od$obnum <- obnum[k]
    od$obID <- if ("source_id" %in% names(ob)) ob$source_id[k] else ob$object_id[k]
    od$Lmid <- ob$x_rel[k]
    od$Dum <- ob$y_rel[k]
    od$ob_out_x <- oo$x_rel
    od$ob_out_y <- oo$y_rel
    od$num <- cell_rank[r]
    od$pole1 <- -cells$length[r] / 2
    od$pole2 <- cells$length[r] / 2
    od$ob_x <- oo$x
    od$ob_y <- oo$y
    od$centre_x <- ob$x[k]
    od$centre_y <- ob$y[k]
    rownames(od) <- NULL
    out$object_relative <- drop_empty_cols(od)
  }

  out$pixel2um <- stats::setNames(ps, if (ps == 1) "No_PixelCorrection" else "pixel_size")
  other <- or_null(x$extra, list())
  out[names(other)] <- other
  out
}

# Let the old functions take a bactmap in place of their data frames: returns
# the old-format tables plus the name of a registered pixel conversion factor.
unpack_bactmap <- function(x) {
  out <- as_legacy(x)
  ps <- x$meta$pixel_size
  nm <- if (ps == 1) "No_PixelCorrection" else paste0("bactmap_", format(ps, digits = 10))
  l <- get(magnificationList, envir = magEnv)
  if (is.null(l[[nm]])) {
    l[[nm]] <- ps
    assign(magnificationList, l, envir = magEnv)
  }
  out$mag <- nm
  out
}

#' Save and read bactmap objects
#'
#' \code{write_bactmap()} saves a \code{bactmap} either as one \code{.rds} file
#' or, for large data sets, as a folder with one Parquet file per table (needs
#' the \pkg{arrow} package). Parquet files are compressed per column and can be
#' read lazily with \code{arrow::open_dataset()}.
#'
#' @param x a \code{bactmap} object.
#' @param path a file name ending in \code{.rds}, or a folder for Parquet.
#' @return \code{write_bactmap()} returns \code{path} invisibly;
#'   \code{read_bactmap()} returns a \code{bactmap}.
#' @export
write_bactmap <- function(x, path) {
  x <- as_bactmap(x)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    saveRDS(x, path)
    return(invisible(path))
  }
  need_pkgs("arrow", "to save bactmap tables as Parquet files")
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  for (t in bm_tables) {
    f <- file.path(path, paste0(t, ".parquet"))
    if (file.exists(f)) file.remove(f)
    if (!is.null(x[[t]])) arrow::write_parquet(x[[t]], f)
  }
  file.remove(list.files(path, pattern = "^extra_.*\\.parquet$", full.names = TRUE))
  for (n in names(x$extra)) {
    e <- x$extra[[n]]
    if (is.data.frame(e) && !any(vapply(e, is.list, logical(1)))) {
      arrow::write_parquet(e, file.path(path, paste0("extra_", n, ".parquet")))
    } else {
      cli::cli_warn("{.field {n}} is not a plain table and is not saved as Parquet; save to an {.file .rds} file to keep it.")
    }
  }
  m <- x$meta
  arrow::write_parquet(data.frame(pixel_size = as.numeric(m$pixel_size), units = as.character(m$units),
                                  source = as.character(m$source), bactmap_version = as.character(m$bactmap_version)),
                       file.path(path, "meta.parquet"))
  invisible(path)
}

#' @rdname write_bactmap
#' @export
read_bactmap <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    x <- readRDS(path)
    if (!inherits(x, "bactmap")) cli::cli_abort("{.file {path}} does not contain a bactmap object.")
    return(validate_bactmap(x))
  }
  need_pkgs("arrow", "to read bactmap Parquet files")
  if (!file.exists(file.path(path, "cells.parquet"))) {
    cli::cli_abort("{.file {path}} is not a bactmap folder (no {.file cells.parquet}).")
  }
  tabs <- lapply(stats::setNames(bm_tables, bm_tables), function(t) {
    f <- file.path(path, paste0(t, ".parquet"))
    if (file.exists(f)) as.data.frame(arrow::read_parquet(f)) else NULL
  })
  meta <- as.list(as.data.frame(arrow::read_parquet(file.path(path, "meta.parquet"))))
  ef <- list.files(path, pattern = "^extra_.*\\.parquet$", full.names = TRUE)
  extra <- lapply(ef, function(f) as.data.frame(arrow::read_parquet(f)))
  names(extra) <- sub("^extra_(.*)\\.parquet$", "\\1", basename(ef))
  do.call(new_bactmap, c(tabs, list(meta = meta, extra = extra)))
}

## ---- compatibility with the old list format --------------------------------

# Old code reads `out$mesh`, `out$spots_relative`, ... from the import functions.
# On a bactmap these names give the old tables (made by as_legacy()), and other
# data that came with the import (e.g. `out$cellList`) is found in `extra`.
legacy_names <- c(legacy_elements, "pixel2um")

#' @export
`$.bactmap` <- function(x, name) {
  bm_get(x, name)
}

#' @export
`[[.bactmap` <- function(x, i, ...) {
  if (is.character(i) && length(i) == 1) return(bm_get(x, i))
  .subset2(x, i)
}

bm_get <- function(x, name) {
  if (name %in% c(bm_tables, "meta", "extra")) return(.subset2(x, name))
  other <- .subset2(x, "extra")
  if (!is.null(other[[name]])) return(other[[name]])
  if (name %in% legacy_names) {
    rlang::warn(c(paste0("`$", name, "` on a bactmap object gives the old table format."),
                  i = "Use `bm_cells()`, `bm_outlines()`, `bm_spots()`, ... for the new tables, or `as_legacy()` for all old tables at once.",
                  i = "Set `options(bactMAP.output = \"legacy\")` to get the old format from the import functions."),
                .frequency = "once", .frequency_id = "bactmap_legacy_dollar")
    return(as_legacy(x)[[name]])
  }
  NULL
}

# Return value of the import functions: a bactmap, unless the user asked for the
# old format with options(bactMAP.output = "legacy") or there are no cells.
finish_import <- function(x, source) {
  if (identical(getOption("bactMAP.output"), "legacy") || is.null(x$mesh) || nrow(x$mesh) == 0) {
    return(x)
  }
  as_bactmap(x, source = source)
}

#' Combine bactmap objects
#'
#' Binds several \code{bactmap} objects (e.g. different strains or channels)
#' into one, renumbering the IDs and adding \code{condition} and/or
#' \code{channel} to the cells.
#'
#' @param ... \code{bactmap} objects, or one list of them.
#' @param condition,channel optional labels, one per object; stored as factors
#'   (levels in the given order).
#' @return one \code{bactmap} object.
#' @export
bm_bind <- function(..., condition = NULL, channel = NULL) {
  xs <- list(...)
  if (length(xs) == 1 && is.list(xs[[1]]) && !inherits(xs[[1]], "bactmap")) xs <- xs[[1]]
  xs <- lapply(xs, as_bactmap)
  for (lab in list(condition, channel)) {
    if (!is.null(lab) && length(lab) != length(xs)) {
      cli::cli_abort("Give one {.arg condition} / {.arg channel} per bactmap object ({length(xs)}).")
    }
  }
  ps <- vapply(xs, function(b) b$meta$pixel_size, numeric(1))
  if (length(unique(ps)) > 1) {
    cli::cli_abort("All bactmap objects need the same pixel size; found {unique(ps)}.")
  }
  shift <- function(tab, by) {
    if (is.null(tab)) return(NULL)
    for (n in names(by)) if (n %in% names(tab)) tab[[n]] <- tab[[n]] + by[[n]]
    tab
  }
  off <- c(cell_id = 0L, spot_id = 0L, object_id = 0L)
  parts <- lapply(seq_along(xs), function(i) {
    b <- xs[[i]]
    o <- off
    off[["cell_id"]] <<- off[["cell_id"]] + max(c(0L, b$cells$cell_id))
    off[["spot_id"]] <<- off[["spot_id"]] + max(c(0L, b$spots$spot_id))
    off[["object_id"]] <<- off[["object_id"]] + max(c(0L, b$objects$object_id))
    cells <- shift(b$cells, o["cell_id"])
    if (!is.null(condition)) cells$condition <- condition[i]
    if (!is.null(channel)) cells$channel <- channel[i]
    list(cells = cells,
         outlines = shift(b$outlines, o["cell_id"]),
         spots = shift(b$spots, o[c("spot_id", "cell_id")]),
         objects = shift(b$objects, o[c("object_id", "cell_id")]),
         object_outlines = shift(b$object_outlines, o["object_id"]))
  })
  tabs <- lapply(stats::setNames(bm_tables, bm_tables), function(t) {
    d <- lapply(parts, `[[`, t)
    if (all(vapply(d, is.null, logical(1)))) return(NULL)
    for (j in seq_along(d)) {
      # factor levels differ between objects: bind as character, factor again below
      if (!is.null(d[[j]])) d[[j]] <- dplyr::mutate(d[[j]], dplyr::across(tidyselect::where(is.factor), as.character))
    }
    dplyr::bind_rows(d)
  })
  for (n in c("condition", "channel")) {
    lab <- if (n == "condition") condition else channel
    if (n %in% names(tabs$cells)) {
      tabs$cells[[n]] <- factor(tabs$cells[[n]], levels = unique(c(lab, tabs$cells[[n]])))
    }
  }
  src <- unique(stats::na.omit(vapply(xs, function(b) as.character(b$meta$source), character(1))))
  meta <- xs[[1]]$meta
  meta$source <- if (length(src)) paste(src, collapse = ", ") else NA_character_
  do.call(new_bactmap, c(tabs, list(meta = meta)))
}

# the old cell outline table, also when given a bactmap
legacy_mesh <- function(x) {
  if (inherits(x, "bactmap")) as_legacy(x)$mesh else x
}

# columns that are NA on every row did not exist in the old tables
drop_empty_cols <- function(d) {
  if (nrow(d) == 0) return(d)
  d[, !vapply(d, function(v) all(is.na(v)), logical(1)), drop = FALSE]
}
