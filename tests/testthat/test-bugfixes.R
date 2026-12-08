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

test_that("Oufti/MicrobeTracker spots are read by field name", {
  mt <- list(11.6, 3.2, 4.4, 0.05, 0.5, -0.5, 21.8, 735, 13)
  dim(mt) <- c(9, 1, 1)
  dimnames(mt) <- list(c("l", "magnitude", "w", "h", "b", "d", "x", "y", "positions"), NULL, NULL)
  out <- extr_OuftiSpots(list(spots = list(mt), frame = 1, cell = 2))
  expect_equal(unlist(out[1, c("l", "d", "x", "y", "position", "magnitude")]),
               c(l = 11.6, d = -0.5, x = 21.8, y = 735, position = 13, magnitude = 3.2))
  # without names: the Oufti order
  ou <- list(5, 0.3, 10, 20, 7, 0.9, matrix(1:4, 2))
  out2 <- extr_OuftiSpots(list(spots = list(ou), frame = 1, cell = 1))
  expect_equal(unlist(out2[1, c("l", "d", "x", "y", "position", "adj_Rsquared")]),
               c(l = 5, d = 0.3, x = 10, y = 20, position = 7, adj_Rsquared = 0.9))
})

# found by running the wiki tutorials on the example data

test_that("plotOverlay(): objects without a cell outline get no group; outlines stay per object", {
  i <- inp()
  ob <- quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG))
  m <- combineDataframes(list(i$mesh), listofconditions = "a")$finalframe
  ob <- combineDataframes(list(ob), listofconditions = "a")$finalframe
  extra <- ob[ob$cell == ob$cell[1] & ob$frame == ob$frame[1], ]
  extra$cell <- 9999 # a cell that has no outline
  ob2 <- rbind(ob, extra)
  p <- quietly(plotOverlay(m, objectdata = ob2, by = "condition", type = "all", quantiles = 2, quantiles_by = "max.length"))
  # projection: no NA facet row
  obl <- p$projection$layers[[2]]$data
  expect_false(anyNA(obl$quantiles))
  expect_false(9999 %in% obl$cell)
  # length plot: one path per object
  ld <- ggplot2::layer_data(p$length, 1)
  expect_equal(length(unique(ld$group)), length(unique(obl$frameOB)))
})

test_that("plotTreeBasic(yscalechange = TRUE) puts the values on y as numbers", {
  skip_if_not_installed("ggtree")
  e <- ex_inp()
  p <- quietly(plotTreeBasic(e$ssbb_phylos, e$ssbb_meanfluo, yscalechange = TRUE, ydata = "fluormean_D"))
  expect_type(p$data$y, "double")
  # layers can be added (failed with "default method not implemented for type 'list'")
  expect_s3_class(quietly(ggplot2::ggplot_build(p + ggplot2::geom_point(ggplot2::aes(colour = fluormean_D)))), "ggplot_built")
})

test_that("createPlotList(viridis = TRUE) uses the option name as palette, not as a colour", {
  s <- inp()$mj$spots_relative
  out <- quietly(createPlotList(s, inp()$mj$mesh, groups = 2, mag = MAG, colorpalette = "magma", viridis = TRUE, showPlot = FALSE))
  expect_s3_class(out$lengthplot, "ggplot")
  expect_no_error(quietly(ggplot2::ggplot_build(out$lengthplot)))
  expect_no_error(quietly(ggplot2::ggplotGrob(out$plottotal)))
})

test_that("extr_ISBatch() and objectInBox() explain wrong input", {
  expect_error(extr_ISBatch("no_such_file.txt"), "not found")
  f <- tempfile(fileext = ".xls"); writeLines("x", f)
  expect_error(extr_ISBatch(f), "not .*xls")
  i <- inp()
  linked <- quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG))
  expect_s3_class(quietly(objectInBox(linked, i$mesh, mag = MAG)), "data.frame") # its own output can be linked again
  linked$ob_x <- linked$ob_y <- NULL # as in the example data VanFL_objWT
  expect_error(objectInBox(linked, i$mesh, mag = MAG), "already linked")
})

test_that("createPlotList() explains a NULL meshdata", {
  s <- inp()$mj$spots_relative
  # spotsInBox(...)$mesh is NULL without meshInOutput = TRUE
  expect_error(createPlotList(s, NULL, mag = MAG, showPlot = FALSE), "meshInOutput")
})
