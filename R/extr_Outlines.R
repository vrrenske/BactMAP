## Import of cell outlines: Cellpose/Omnipose text files and ImageJ ROIs

#' Cell outlines, length and width from outline files or ImageJ ROIs
#'
#' Reads cell outlines saved as text by Cellpose or Omnipose
#' (\code{*_cp_outlines.txt}) or as ImageJ ROIs (\code{.roi} files or a
#' \code{RoiSet.zip} from the ROI Manager), and measures the cells as
#' \code{\link{extr_Mask}} does: the length along a midline that follows the
#' cell, the width from that midline to the outline. Objects and spots are
#' linked to the cells as in \code{\link{extr_Mask}}.
#'
#' @section Files:
#' \describe{
#'   \item{Text files}{one cell per line: \code{x1,y1,x2,y2,...} in pixels, as
#'   Cellpose and Omnipose save them (\code{--save_outlines}). Each file is one
#'   frame.}
#'   \item{ImageJ ROIs}{polygon, freehand, traced, rectangle and oval ROIs; other
#'   kinds (lines, points, composite ROIs) are skipped. Each \code{.zip} file is
#'   one frame, unless the ROIs have a position (slice or time point) in a
#'   stack: then that is the frame. Single \code{.roi} files are read together
#'   as one frame.}
#'   \item{A data frame}{with columns \code{x}, \code{y}, \code{cell} and
#'   optionally \code{frame}.}
#' }
#'
#' Outlines that run through the boundary pixels of a cell (as in the Cellpose
#' text files, and ImageJ ROIs made from them) are filled in to the pixels of the
#' cell, so the cells are measured exactly as from the mask itself. Other
#' outlines (drawn, traced or with sub-pixel coordinates) are used as they are.
#' \code{pixels = "auto"} decides this from the coordinates: whole numbers that
#' step one pixel at a time, also diagonally.
#'
#' @section Image size:
#' Outline files do not store the size of the image, which is needed to leave
#' out the cells at the right and bottom edges. Give \code{image_size}, or keep
#' the image or the mask next to the outlines: for \code{name_cp_outlines.txt},
#' \code{name_cp_masks.tif} or \code{name.tif} in the same folder is used.
#' Without it, only cells at the left and top edges are left out.
#'
#' @inheritParams extr_Mask
#' @inheritSection extr_Mask Length and width
#' @param outlines Path(s) of outline text files, \code{.roi} files or ROI sets
#'   (\code{.zip}), a folder with such files, or a data frame (see Files).
#' @param image_size The size of the image in pixels: \code{c(width, height)},
#'   or the path of the image or mask (a TIFF). See Image size.
#' @param pixels \code{"auto"}, \code{"yes"} or \code{"no"}: do the outlines
#'   run through the boundary pixels of the cells? See Files.
#' @param objects Optional: outlines of objects (files as \code{outlines}), or
#'   mask(s) of objects (TIFF, as in \code{\link{extr_Mask}}). Objects are
#'   linked to the cell they lie in.
#' @param objects_min_area Objects smaller than this (in pixels) are left out.
#' @return A \code{bactmap} object (see \code{\link{new_bactmap}}).
#' @seealso \code{\link{extr_Mask}} to read the masks themselves.
#' @examples
#' \dontrun{
#' bm <- extr_Outlines("phase_cp_outlines.txt", mag = "100x_DVMolgen")
#' bm <- extr_Outlines("RoiSet.zip", image_size = "phase.tif", spots = "spots.csv")
#' }
#' @export
extr_Outlines <- function(outlines, mag = "No_PixelCorrection", image_size = NULL,
                          pixels = c("auto", "yes", "no"), min_area = 20, exclude_edge = TRUE,
                          smooth = 2, objects = NULL, objects_min_area = 3, spots = NULL) {
  need_pkgs("deldir", "to measure cell outlines")
  pixels <- match.arg(pixels)
  p2um <- unlist(get(magnificationList, envir = magEnv)[mag])
  if (!is.numeric(p2um)) {
    cli::cli_abort("Magnification {.val {mag}} not found. Add it with {.fn addPixels2um}.")
  }

  ol <- read_outlines(outlines)
  size <- outline_image_size(image_size, attr(ol, "files"))
  if (is.null(size) && exclude_edge) {
    cli::cli_inform(c("i" = "The image size is not known: cells at the right and bottom edges are not left out.",
                      " " = "Give {.arg image_size} to leave them out."))
  }
  pix <- outline_pixel_mode(ol, pixels, what = "cell")
  frames <- sort(unique(ol$frame))
  cells <- lapply_progress(frames, function(k) {
    o <- ol[ol$frame == k, , drop = FALSE]
    if (pix) {
      mask_cells(outline_raster(o, size), frame = k, min_area = min_area, exclude_edge = exclude_edge, smooth = smooth)
    } else {
      measure_outlines(polygon_outlines(o, min_area, exclude_edge, size), frame = k, smooth = smooth)
    }
  }, label = "Measuring cells")

  obs <- NULL
  if (!is.null(objects)) {
    is_tiff <- is.character(objects) && all(grepl("\\.tiff?$", objects, ignore.case = TRUE))
    if (is_tiff) {
      olabels <- label_layers(mask_layers(objects), "auto", threshold = NULL, what = "object")
      obs <- dplyr::bind_rows(lapply(seq_along(olabels), function(k) {
        mask_objects(olabels[[k]], frame = k, min_area = objects_min_area)
      }))
    } else {
      oo <- read_outlines(objects)
      opix <- outline_pixel_mode(oo, pixels, what = "object", default = pix)
      obs <- dplyr::bind_rows(lapply(sort(unique(oo$frame)), function(k) {
        o <- oo[oo$frame == k, , drop = FALSE]
        if (opix) {
          mask_objects(outline_raster(o, size), frame = k, min_area = objects_min_area)
        } else {
          outline_objects(polygon_outlines(o, objects_min_area, FALSE, size), frame = k)
        }
      }))
    }
  }
  outline_import(cells, p2um, mag, obs, spots, source = "Outlines",
                 none = paste0("No cells found in the outlines (with {.arg min_area} = ", min_area, ")."))
}

## ---- reading --------------------------------------------------------------

# All outlines as one data frame: frame, cell, x, y (image coordinates, y down).
# The files read are kept in attr(, "files").
read_outlines <- function(outlines) {
  if (is.data.frame(outlines)) {
    low <- tolower(names(outlines))
    need <- c("x", "y", "cell")
    if (!all(need %in% low)) cli::cli_abort("A data frame of outlines needs the columns {.field x}, {.field y} and {.field cell}.")
    out <- data.frame(frame = if ("frame" %in% low) as.integer(outlines[[match("frame", low)]]) else 1L,
                      cell = outlines[[match("cell", low)]],
                      x = as.numeric(outlines[[match("x", low)]]), y = as.numeric(outlines[[match("y", low)]]))
    out$cell <- match(paste(out$frame, out$cell), unique(paste(out$frame, out$cell)))
    attr(out, "files") <- character(0)
    return(out)
  }
  if (!is.character(outlines)) cli::cli_abort("{.arg outlines} must be file paths, a folder or a data frame.")
  if (length(outlines) == 1 && dir.exists(outlines)) {
    outlines <- list.files(outlines, pattern = "(outlines\\.txt|\\.roi|\\.zip)$", ignore.case = TRUE, full.names = TRUE)
    if (length(outlines) == 0) cli::cli_abort("No outline files ({.file *outlines.txt}, {.file .roi}, {.file .zip}) found in the folder.")
  }
  missing <- !file.exists(outlines)
  if (any(missing)) cli::cli_abort("Not found: {.file {outlines[missing]}}.")

  ext <- tolower(file_ext(outlines))
  # frames: each text file and each zip is one; the single .roi files together one
  group <- ifelse(ext == "roi", "roi", outlines)
  frame_of <- match(group, unique(group))
  parts <- lapply(unique(group), function(g) {
    files <- outlines[group == g]
    k <- frame_of[group == g][1]
    e <- tolower(file_ext(files[1]))
    if (e == "roi") {
      rois <- lapply(files, function(f) read_ijroi(readBin(f, "raw", file.size(f)), basename(f)))
      roi_frame(rois, k)
    } else if (e == "zip") {
      roi_frame(read_roi_zip(files), k)
    } else {
      read_cp_outlines(files, k)
    }
  })
  out <- dplyr::bind_rows(parts)
  if (nrow(out) == 0) cli::cli_abort("No outlines found in {.file {basename(outlines)}}.")
  attr(out, "files") <- outlines
  out
}

# Cellpose/Omnipose text outlines: one cell per line, x1,y1,x2,y2,...
read_cp_outlines <- function(file, frame) {
  lines <- readLines(file, warn = FALSE)
  keep <- nzchar(trimws(lines))
  cells <- which(keep)
  out <- lapply(seq_along(cells), function(i) {
    v <- suppressWarnings(as.numeric(strsplit(lines[cells[i]], ",", fixed = TRUE)[[1]]))
    if (anyNA(v) || length(v) < 2 || length(v) %% 2 != 0) {
      cli::cli_abort("Line {cells[i]} of {.file {basename(file)}} is not a list of x,y coordinates.")
    }
    data.frame(frame = frame, cell = i, x = v[c(TRUE, FALSE)], y = v[c(FALSE, TRUE)])
  })
  dplyr::bind_rows(out)
}

read_roi_zip <- function(file) {
  dir <- tempfile("rois")
  on.exit(unlink(dir, recursive = TRUE))
  files <- utils::unzip(file, exdir = dir)
  files <- files[grepl("\\.roi$", files, ignore.case = TRUE)]
  if (length(files) == 0) cli::cli_abort("No {.file .roi} files in {.file {basename(file)}}.")
  lapply(files, function(f) read_ijroi(readBin(f, "raw", file.size(f)), basename(f)))
}

# ROIs as outlines; the frame is the ROI's position in the stack, else `frame`.
roi_frame <- function(rois, frame) {
  kinds <- vapply(rois, function(r) r$kind, character(1))
  skipped <- kinds[kinds != "outline"]
  if (length(skipped)) {
    tab <- table(skipped)
    cli::cli_inform("Skipped {length(skipped)} ROI{?s} that {?is/are} not an outline: {paste(names(tab), tab, sep = ': ', collapse = ', ')}.")
  }
  rois <- rois[kinds == "outline"]
  dplyr::bind_rows(lapply(seq_along(rois), function(i) {
    r <- rois[[i]]
    data.frame(frame = if (r$position > 0) r$position else frame, cell = i, x = r$x, y = r$y)
  }))
}

# One ImageJ ROI (the binary .roi format of ImageJ's RoiEncoder). Returns a list
# with kind ("outline" or what it is instead), x, y and position.
read_ijroi <- function(b, name = "") {
  bad <- function(kind) list(kind = kind, x = numeric(0), y = numeric(0), position = 0L)
  if (length(b) < 64 || rawToChar(b[1:4]) != "Iout") {
    cli::cli_abort("{.file {name}} is not an ImageJ ROI.")
  }
  u16 <- function(o) sum(as.integer(b[o + 1:2]) * c(256L, 1L))
  s16 <- function(o) { v <- u16(o); if (v >= 32768) v - 65536 else v }
  s16v <- function(o, n) { v <- as.integer(b[o + seq(1, 2 * n, 2)]) * 256L + as.integer(b[o + seq(2, 2 * n, 2)]); ifelse(v >= 32768, v - 65536, v) }
  i32 <- function(o) readBin(b[o + 1:4], "integer", size = 4, endian = "big")
  f32 <- function(o, n) readBin(b[o + seq_len(4 * n)], "numeric", n = n, size = 4, endian = "big")

  version <- u16(4); type <- as.integer(b[7])
  top <- s16(8); left <- s16(10); bottom <- s16(12); right <- s16(14)
  n <- u16(16)
  options <- u16(50)
  position <- i32(56)
  h2 <- i32(60)
  if (h2 > 0 && h2 + 16 <= length(b)) { # hyperstacks: the time point, else the slice
    tpos <- i32(h2 + 12); zpos <- i32(h2 + 8)
    if (tpos > 0) position <- tpos else if (position == 0 && zpos > 0) position <- zpos
  }
  position <- max(0L, position)
  if (i32(36) > 0) return(bad("composite"))

  if (type == 1) { # rectangle
    out <- list(x = c(left, right, right, left), y = c(top, top, bottom, bottom))
  } else if (type == 2) { # oval
    a <- seq(0, 2 * pi, length.out = 73)[-73]
    out <- list(x = (left + right) / 2 + (right - left) / 2 * cos(a), y = (top + bottom) / 2 + (bottom - top) / 2 * sin(a))
  } else if (type %in% c(0, 7, 8)) { # polygon, freehand, traced
    if (n == 0) n <- i32(18) # more than 65535 points
    if (n < 3) return(bad("too few points"))
    x <- s16v(64, n) + left
    y <- s16v(64 + 2 * n, n) + top
    if (version >= 222 && bitwAnd(options, 128L) > 0 && length(b) >= 64 + 12 * n) { # sub-pixel coordinates
      xf <- f32(64 + 4 * n, n); yf <- f32(64 + 8 * n, n)
      # absolute in current ImageJ; relative to the bounds in some older files
      if (!(min(xf) >= left - 1 && max(xf) <= right + 1)) { xf <- xf + left; yf <- yf + top }
      x <- xf; y <- yf
    }
    out <- list(x = x, y = y)
  } else {
    kinds <- c("3" = "line", "4" = "line", "5" = "line", "6" = "no ROI", "9" = "angle", "10" = "point")
    return(bad(if (!is.na(kinds[as.character(type)])) kinds[[as.character(type)]] else paste("type", type)))
  }
  list(kind = "outline", x = as.numeric(out$x), y = as.numeric(out$y), position = as.integer(position))
}

# c(width, height) from `image_size`, or from the image or mask next to a
# Cellpose/Omnipose outline file; NULL if unknown.
outline_image_size <- function(image_size, files) {
  if (is.numeric(image_size)) {
    if (length(image_size) != 2) cli::cli_abort("{.arg image_size} must be {.code c(width, height)} or the path of an image.")
    return(image_size)
  }
  read_size <- function(f) {
    need_pkgs("terra", "to read the image size")
    r <- suppressWarnings(terra::rast(f))
    c(terra::ncol(r), terra::nrow(r))
  }
  if (is.character(image_size)) {
    if (!file.exists(image_size)) cli::cli_abort("Not found: {.file {image_size}}.")
    return(read_size(image_size))
  }
  txt <- files[grepl("_cp_outlines\\.txt$", files)]
  for (f in txt) {
    base <- sub("_cp_outlines\\.txt$", "", f)
    cand <- paste0(base, c("_cp_masks.tif", "_cp_masks.tiff", ".tif", ".tiff"))
    cand <- cand[file.exists(cand)]
    if (length(cand) && requireNamespace("terra", quietly = TRUE)) {
      s <- read_size(cand[1])
      cli::cli_inform("Image size {s[1]} x {s[2]} from {.file {basename(cand[1])}}.")
      return(s)
    }
  }
  NULL
}

## ---- outlines to cells ------------------------------------------------------

# Do the outlines run through the boundary pixels of the cells?
outline_pixel_mode <- function(ol, pixels, what, default = FALSE) {
  if (pixels != "auto") return(pixels == "yes")
  whole <- all(ol$x == round(ol$x) & ol$y == round(ol$y))
  pix <- FALSE
  if (whole) {
    per <- split(seq_len(nrow(ol)), paste(ol$frame, ol$cell))
    step1 <- TRUE; diag <- FALSE
    for (i in per) {
      dx <- abs(diff(ol$x[c(i, i[1])])); dy <- abs(diff(ol$y[c(i, i[1])]))
      if (any(pmax(dx, dy) > 1)) { step1 <- FALSE; break }
      diag <- diag || any(dx == 1 & dy == 1)
    }
    # small or square objects may have no diagonal steps: then as the cells
    pix <- step1 && (diag || isTRUE(default))
  }
  cli::cli_inform(if (pix) "The {what} outlines run through the boundary pixels: filling them in to the {what} pixels."
                  else "Using the {what} outlines as they are.")
  pix
}

# Label raster from outlines through boundary pixels: the boundary pixels and
# the pixels whose centre lies inside the outline.
outline_raster <- function(o, size) {
  need_pkgs("terra", "to fill in pixel outlines")
  if (is.null(size)) size <- c(max(o$x) + 2, max(o$y) + 2) # no cell touches the right or bottom edge
  w <- size[1]; h <- size[2]
  m <- matrix(NA_integer_, nrow = h, ncol = w)
  for (i in split(seq_len(nrow(o)), o$cell)) {
    x <- o$x[i]; y <- o$y[i]
    gx <- max(0, min(x)):min(w - 1, max(x)); gy <- max(0, min(y)):min(h - 1, max(y))
    g <- expand.grid(x = gx, y = gy)
    inside <- point_in_polygon(g$x + 0.5, g$y + 0.5, x + 0.5, y + 0.5) > 0
    px <- c(g$x[inside], x); py <- c(g$y[inside], y)
    ok <- px >= 0 & px < w & py >= 0 & py < h
    m[cbind(py[ok] + 1, px[ok] + 1)] <- o$cell[i[1]]
  }
  terra::rast(m, extent = terra::ext(0, w, 0, h))
}

# Outlines used as polygons: columns value, X, Y, area as label_outlines().
polygon_outlines <- function(o, min_area, exclude_edge, size) {
  out <- lapply(split(seq_len(nrow(o)), o$cell), function(i) {
    x <- o$x[i]; y <- o$y[i]
    n <- length(x)
    if (n > 1 && x[1] == x[n] && y[1] == y[n]) { x <- x[-n]; y <- y[-n] }
    if (length(x) < 3) return(NULL)
    a <- polygon_area(x, y)
    if (a < min_area) return(NULL)
    # within 2 pixels of the edge counts as touching it (smoothed or drawn
    # outlines of cells at the edge do not reach it)
    if (exclude_edge && (any(x < 2 | y < 2) || (!is.null(size) && any(x > size[1] - 2 | y > size[2] - 2)))) return(NULL)
    data.frame(value = o$cell[i[1]], X = x, Y = y, area = a)
  })
  out <- dplyr::bind_rows(out)
  if (nrow(out) == 0) NULL else out
}

file_ext <- function(f) tolower(ifelse(grepl("[.][^./\\\\]+$", f), sub(".*[.]", "", f), ""))
