# extr_Mask(): cells from segmentation masks, with the length along the midline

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

test_that("extr_Mask() measures the length along the midline", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir")
  withr::local_options(bactMAP.output = NULL) # the new format (helper-scenarios.R sets "legacy")
  f <- mask_fixture()
  bm <- quietly(extr_Mask(f$m))
  expect_s3_class(bm, "bactmap")
  cl <- bm_cells(bm)
  expect_equal(sort(cl$cell), 1:5) # the edge cell and the speck are left out
  expect_equal(cl$length[order(cl$cell)], f$length, tolerance = 0.03)
  expect_equal(cl$width, rep(8, 5), tolerance = 0.06)
  expect_true(all(cl$mean_width <= cl$width))
  # the curved cell is much longer than its bounding box
  ol <- bm_outlines(bm)
  o <- ol[ol$cell_id == cl$cell_id[cl$cell == 4], ]
  box <- min_bbox(o$x, o$y)
  expect_gt(cl$length[cl$cell == 4], 1.4 * max(box$width, box$height))
  ml <- bm$extra$midlines
  expect_setequal(unique(ml$cell), 1:5)
  # with a pixel size, sizes are in micron
  bm_um <- quietly(extr_Mask(f$m, mag = "100x_FRAP"))
  expect_equal(bm_cells(bm_um)$length, cl$length * 0.0499548, tolerance = 1e-6)
  expect_equal(bm_cells(bm_um)$mean_width, cl$mean_width * 0.0499548, tolerance = 1e-6)
  expect_equal(bm_cells(bm_um)$area, cl$area * 0.0499548^2, tolerance = 1e-6)
})

test_that("extr_Mask() reads binary masks and multi-page TIFFs", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir")
  withr::local_options(bactMAP.output = NULL) # the new format (helper-scenarios.R sets "legacy")
  f <- mask_fixture()
  bin <- (f$m > 0) * 255
  bm <- quietly(extr_Mask(bin, exclude_edge = FALSE))
  expect_message(extr_Mask(bin), "binary")
  expect_equal(nrow(bm_cells(bm)), 6) # the edge cell is kept now
  # an empty frame in a binary stack has no cells (not one cell of background)
  bm2 <- quietly(extr_Mask(array(c(bin, 0 * bin), c(dim(bin), 2)), type = "binary"))
  expect_equal(unique(bm_cells(bm2)$frame), 1L)
  # two pages of a TIFF are two frames; the second has cell 4 only
  m2 <- f$m; m2[m2 != 4] <- 0
  tif <- tempfile(fileext = ".tif")
  terra::writeRaster(terra::rast(array(c(f$m, m2), c(dim(f$m), 2))), tif, datatype = "INT2U")
  bt <- quietly(extr_Mask(tif))
  cl <- bm_cells(bt)
  expect_equal(as.vector(table(cl$frame)), c(5, 1))
  expect_equal(cl$length[cl$frame == 2], cl$length[cl$frame == 1 & cl$cell == 4])
  # image coordinates: y runs down, as in the matrix rows
  ol <- bm_outlines(bt)
  o1 <- ol[ol$cell_id == cl$cell_id[cl$frame == 1 & cl$cell == 1], ]
  expect_equal(range(o1$y), c(26, 34), tolerance = 0.1)
  expect_equal(range(o1$x), c(16, 44), tolerance = 0.1)
})

test_that("extr_Mask() links objects and spots to the cells", {
  skip_if_not_installed("terra"); skip_if_not_installed("deldir")
  withr::local_options(bactMAP.output = NULL) # the new format (helper-scenarios.R sets "legacy")
  f <- mask_fixture()
  ob <- matrix(0, nrow(f$m), ncol(f$m))
  ob[29:31, 24:26] <- 1   # in cell 1, left of the middle
  ob[28:32, 79:81] <- 2   # in cell 2
  ob[5:7, 5:7] <- 3       # outside every cell
  sp <- data.frame(X = c(36.5, 80.5, 5), Y = c(30.5, 20.5, 110), Frame = 1)
  bm <- quietly(extr_Mask(f$m, objects = ob, spots = sp))
  cl <- bm_cells(bm)
  obs <- bm_objects(bm)
  expect_equal(nrow(obs), 2)
  expect_setequal(cl$cell[match(obs$cell_id, cl$cell_id)], c(1, 2))
  expect_equal(nrow(bm_object_outlines(bm)) > 0, TRUE)
  s <- bm_spots(bm)
  expect_equal(nrow(s), 3)
  expect_equal(sum(!is.na(s$cell_id)), 2)
  expect_equal(sort(cl$cell[match(s$cell_id[!is.na(s$cell_id)], cl$cell_id)]), c(1, 2))
  # a spot 6.5 px right of the middle of the horizontal cell 1
  expect_equal(abs(s$x_rel[s$x == 36.5]), 6.5, tolerance = 0.05)
  expect_error(extr_Mask(f$m, spots = data.frame(a = 1)), "x.*y")
  expect_error(extr_Mask(f$m, objects = array(0, c(dim(f$m), 2))), "frame")
})
