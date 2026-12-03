# Tests for bugs fixed after the regression baseline was recorded.

test_that("spots outside the cell's width are left out, in micron", {
  MR <- data.frame(cell = 1, frame = 1, l = c(0, 0, 0, NA), d = c(1, 8, NA, NA),
                   max.length = 40, max.width = 12)
  out <- LimDum(MR, pix2um = 0.0645)
  # half the width is 6 px: d = 8 px is outside; a spot without d is kept
  expect_equal(out$d, c(1, NA, NA))
  expect_equal(out$Dum, c(0.0645, NA, NA))
  expect_false(anyNA(out$cell)) # no empty rows from NA in the filter
})

test_that("MicrobeJ: sizes are rescaled with the contours, cellID is kept", {
  mj <- inp()$mj
  # all mesh sizes in pixels: width and length in micron differ by the same factor
  expect_equal(mj$mesh$maxwum / mj$mesh$max.width, rep(0.06455, nrow(mj$mesh)))
  expect_true(all(mj$mesh$max.width < mj$mesh$max.length))
  expect_true("cellID" %in% colnames(mj$spotframe))
  # every spot is kept, although its PARENT matches no contour name
  expect_equal(sum(!is.na(mj$spots_relative$x)), nrow(mj$spotframe))
  # several spot files at once
  two <- quietly(extr_MicrobeJ(fixture("microbej_contours.csv"),
                               list(fixture("microbej_maxima.csv"), fixture("microbej_maxima.csv")), mag = MAG))
  expect_equal(nrow(two$spotframe), 2 * nrow(mj$spotframe))
})

test_that("orientCells() turns cells to the side most spots are on", {
  mj <- inp()$mj
  o <- quietly(orientCells(mj$spots_relative, mj$mesh))
  expect_equal(nrow(o$cellData), nrow(mj$mesh)) # mesh rows are not repeated per spot
  s <- o$dataTurn[o$dataTurn$pol != 0 & !is.na(o$dataTurn$Lmid), ]
  majority <- tapply(sign(s$Lmid), paste(s$frame, s$cell), sum)
  expect_true(all(majority > 0))
  # ties stay as they are
  tie <- data.frame(frame = 1, cell = 1, spot = 1:2, totalspot = 2, Lmid = c(-1, 1))
  expect_equal(unique(quietly(orientCells(tie, data.frame(frame = 1, cell = 1, X_rot = 1:3, Xrot_micron = 1:3)))$dataTurn$pol), 0)
})

test_that("plotOverlay(): equal_groups = FALSE groups by bins of equal width", {
  i <- inp()
  m <- combineDataframes(list(i$mj$mesh), listofconditions = "a")$finalframe
  s <- combineDataframes(list(i$mj$spots_relative), listofconditions = "a")$finalframe
  ov <- function(...) quietly(plotOverlay(meshdata = m, spotdata = s, type = "projection", by = "condition",
                                          quantiles = 3, summaryquant = TRUE, ...))$summary
  eq_n <- ov()
  eq_w <- ov(equal_groups = FALSE)
  expect_equal(nrow(eq_w), 3) # was 1 group: the bins were made from the column name
  # equal numbers of cells, or equal ranges of cell length
  expect_lte(diff(range(eq_n$ncells)), 1)
  expect_true(all(eq_w$max[-3] < eq_w$min[-1])) # ordered bins that do not overlap
  expect_equal(sum(eq_w$ncells), sum(eq_n$ncells))
})

test_that("createPlotList() works without cell outlines", {
  s <- inp()$mj$spots_relative
  out <- quietly(createPlotList(s, groups = 2, mag = MAG, showPlot = FALSE, getData = TRUE))
  expect_s3_class(out$plottotal, "ggplot")
  expect_equal(out$pixel2um, 0.06455)
})

test_that("plotOverlay() works with object data alone", {
  i <- inp()
  ob <- quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG))
  ob <- combineDataframes(list(ob), listofconditions = "a")$finalframe
  expect_s3_class(quietly(plotOverlay(objectdata = ob, by = "condition", type = "projection")), "ggplot")
})
