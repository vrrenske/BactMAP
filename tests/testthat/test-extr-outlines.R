# extr_Outlines(): cells from Cellpose/Omnipose outline files and ImageJ ROIs
# (mask_fixture(), write_cp_outlines() and write_test_roiset() are in helper-*.R)

# A rod with round ends as a smooth polygon: centre segment `L`, half width `h`.
stadium <- function(cx, cy, L, h, ang = 0, n = 40) {
  a1 <- seq(-pi / 2, pi / 2, length.out = n); a2 <- a1 + pi
  x <- c(L / 2 + h * cos(a1), -L / 2 + h * cos(a2)); y <- c(h * sin(a1), h * sin(a2))
  list(x = cx + x * cos(ang) - y * sin(ang), y = cy + x * sin(ang) + y * cos(ang))
}

test_that("extr_Outlines() reads Cellpose outlines as the mask itself", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir")
  withr::local_options(bactMAP.output = NULL) # the new format (helper-scenarios.R sets "legacy")
  f <- mask_fixture()
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "img_cp_outlines.txt")
  write_cp_outlines(f$m, txt)
  # the outlines filled in are the pixels of the mask
  ol <- read_outlines(txt)
  m <- terra::as.matrix(outline_raster(ol, c(200, 120)), wide = TRUE)
  m[is.na(m)] <- 0
  expect_equal(m, f$m, ignore_attr = TRUE)

  expect_message(bt <- extr_Outlines(txt, image_size = c(200, 120)), "boundary pixels")
  bm <- quietly(extr_Mask(f$m))
  ct <- bm_cells(bt); cm <- bm_cells(bm)
  expect_equal(ct$cell, cm$cell)
  expect_equal(ct$length, cm$length)
  expect_equal(ct$area, cm$area)
  expect_equal(ct$length[order(ct$cell)], f$length, tolerance = 0.03)

  # the image size from the mask next to the outlines
  terra::writeRaster(terra::rast(f$m), file.path(dir, "img_cp_masks.tif"), datatype = "INT2U")
  expect_message(b2 <- extr_Outlines(txt), "200 x 120")
  expect_equal(bm_cells(b2)$length, ct$length)
  # without it, the cell at the bottom-right edge is kept
  unlink(file.path(dir, "img_cp_masks.tif"))
  expect_message(b3 <- extr_Outlines(txt), "image size is not known")
  expect_equal(nrow(bm_cells(b3)), 6)

  # a data frame of outlines
  df <- data.frame(cell = ol$cell, X = ol$x, Y = ol$y)
  expect_equal(bm_cells(quietly(extr_Outlines(df, image_size = c(200, 120))))$length, ct$length)

  bad <- file.path(dir, "bad_cp_outlines.txt")
  writeLines(c("1,2,3,4,5,6", "1,2,a"), bad)
  expect_error(extr_Outlines(bad), "Line 2")
})

test_that("extr_Outlines() reads ImageJ ROI sets", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir"); skip_if_not_installed("zip")
  withr::local_options(bactMAP.output = NULL)
  f <- mask_fixture()
  dir <- withr::local_tempdir()
  # ROIs as the converter script makes them from the outline file
  cells <- lapply(1:7, function(i) trace_boundary(f$m, i))
  zf <- file.path(dir, "RoiSet.zip")
  write_test_roiset(zf, cells)
  br <- quietly(extr_Outlines(zf, image_size = c(200, 120)))
  bm <- quietly(extr_Mask(f$m))
  expect_equal(bm_cells(br)$length, bm_cells(bm)$length)

  # drawn ROIs with sub-pixel coordinates are used as they are
  rods <- list(stadium(40, 30, 20, 4), stadium(100, 60, 30, 4, ang = 0.7))
  zs <- file.path(dir, "drawn.zip")
  write_test_roiset(zs, rods, subpixel = TRUE)
  expect_message(bs <- extr_Outlines(zs, image_size = c(200, 120)), "as they are")
  cs <- bm_cells(bs)
  expect_equal(cs$length, c(28, 38), tolerance = 0.03)
  expect_equal(cs$width, c(8, 8), tolerance = 0.05)
  expect_equal(cs$area, c(20 * 8 + pi * 16, 30 * 8 + pi * 16), tolerance = 0.01)

  # single .roi files: rectangle, oval and a line (skipped); position = frame
  rd <- file.path(dir, "rois"); dir.create(rd)
  write_test_roi(file.path(rd, "rect.roi"), c(20, 50), c(80, 88), type = 1L, position = 2L)
  write_test_roi(file.path(rd, "oval.roi"), c(100, 140), c(80, 90), type = 2L, position = 2L)
  write_test_roi(file.path(rd, "line.roi"), c(10, 20), c(10, 20), type = 5L)
  expect_message(bo <- extr_Outlines(rd, image_size = c(200, 120)), "Skipped 1 ROI.*line")
  co <- bm_cells(bo)
  expect_equal(co$frame, c(2L, 2L))
  # read in file order: oval.roi, rect.roi
  expect_equal(co$area, c(pi * 20 * 5, 30 * 8), tolerance = 0.02)
  expect_equal(co$length, c(40, 30), tolerance = 0.05)

  not_roi <- file.path(dir, "x.roi"); writeBin(as.raw(1:80), not_roi)
  expect_error(extr_Outlines(not_roi), "not an ImageJ ROI")
})

test_that("extr_Outlines() links objects and spots to the cells", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir")
  withr::local_options(bactMAP.output = NULL)
  f <- mask_fixture()
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "cells_cp_outlines.txt")
  write_cp_outlines(f$m, txt)
  ob <- matrix(0, nrow(f$m), ncol(f$m))
  ob[29:31, 24:26] <- 1; ob[28:32, 79:81] <- 2
  otxt <- file.path(dir, "foci_cp_outlines.txt")
  write_cp_outlines(ob, otxt)
  sp <- data.frame(x = c(36.5, 80.5), y = c(30.5, 20.5))
  bt <- quietly(extr_Outlines(txt, image_size = c(200, 120), objects = otxt, spots = sp))
  bm <- quietly(extr_Mask(f$m, objects = ob, spots = sp))
  expect_equal(nrow(bm_objects(bt)), 2)
  expect_equal(bm_objects(bt)$cell_id, bm_objects(bm)$cell_id)
  expect_equal(bm_spots(bt)$x_rel, bm_spots(bm)$x_rel)
  # objects as a mask
  tif <- file.path(dir, "foci.tif")
  terra::writeRaster(terra::rast(ob), tif, datatype = "INT2U")
  bt2 <- quietly(extr_Outlines(txt, image_size = c(200, 120), objects = tif))
  expect_equal(nrow(bm_objects(bt2)), 2)
})
