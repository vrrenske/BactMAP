# Write an ImageJ ROI file (format of ImageJ's RoiEncoder) for the tests.
# type: 0 polygon, 1 rectangle, 2 oval, 5 polyline, 7 freehand, 8 traced.
# With `subpixel`, the coordinates are also stored as floats (absolute).
write_test_roi <- function(file, x, y, type = 0L, position = 0L, subpixel = FALSE) {
  u16 <- function(v) { v <- as.integer(v) %% 65536L; as.raw(c(v %/% 256L, v %% 256L)) }
  i32 <- function(v) writeBin(as.integer(v), raw(), size = 4, endian = "big")
  left <- floor(min(x)); top <- floor(min(y))
  right <- ceiling(max(x)); bottom <- ceiling(max(y))
  n <- if (type %in% c(1L, 2L)) 0L else length(x)
  h <- raw(64)
  h[1:4] <- charToRaw("Iout")
  h[5:6] <- u16(228)
  h[7] <- as.raw(type)
  h[9:10] <- u16(top); h[11:12] <- u16(left); h[13:14] <- u16(bottom); h[15:16] <- u16(right)
  h[17:18] <- u16(n)
  if (subpixel) h[51:52] <- u16(128)
  h[57:60] <- i32(position)
  body <- raw(0)
  if (n > 0) {
    body <- c(unlist(lapply(round(x) - left, u16)), unlist(lapply(round(y) - top, u16)))
    if (subpixel) body <- c(body, writeBin(as.numeric(x), raw(), size = 4, endian = "big"),
                            writeBin(as.numeric(y), raw(), size = 4, endian = "big"))
  }
  writeBin(c(h, body), file)
  invisible(file)
}

# A RoiSet.zip as saved by the ImageJ ROI Manager: one polygon per cell.
write_test_roiset <- function(zipfile, cells, ...) {
  dir <- tempfile("roiset")
  dir.create(dir)
  files <- vapply(seq_along(cells), function(i) {
    write_test_roi(file.path(dir, sprintf("%04d.roi", i)), cells[[i]]$x, cells[[i]]$y, ...)
  }, character(1))
  zip::zip(zipfile, basename(files), root = dir)
  unlink(dir, recursive = TRUE)
  invisible(zipfile)
}
