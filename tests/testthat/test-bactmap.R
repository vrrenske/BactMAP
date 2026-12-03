# The bactmap data model: conversion from the old list format, units, keys,
# round trip back to the old format, and old plot functions taking a bactmap.

mj_bm <- function() as_bactmap(inp()$mj, source = "MicrobeJ")

objects_legacy <- function() {
  i <- inp()
  list(mesh = i$mesh,
       object_relative = quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG)),
       pixel2um = c("100x_DVMolgen" = 0.06455))
}

by_cell <- function(d) d[order(d$frame, d$cell, d$num), ]

test_that("as_bactmap() splits the old tables into linked tables", {
  bm <- mj_bm()
  expect_s3_class(bm, "bactmap")
  cells <- bm_cells(bm)
  expect_equal(nrow(cells), nrow(unique(inp()$mj$mesh[c("frame", "cell")])))
  expect_false(anyDuplicated(cells$cell_id) > 0)
  expect_type(cells$cell_id, "integer")
  expect_type(cells$frame, "integer")
  # per-cell values are not repeated on the outline points
  expect_named(bm_outlines(bm), c("cell_id", "vertex", "x", "y", "x_rel", "y_rel"))
  expect_true(all(bm_outlines(bm)$cell_id %in% cells$cell_id))
  expect_true(all(bm_spots(bm)$cell_id %in% cells$cell_id))
  expect_identical(bm_meta(bm)$units, "um")
  expect_identical(bm_meta(bm)$source, "MicrobeJ")
  expect_output(print(bm), "18 cells")
})

test_that("sizes are converted to micron once, or kept in pixels", {
  mj <- inp()$mj
  first <- !duplicated(mj$mesh[c("frame", "cell")])
  um <- as_bactmap(mj)
  expect_equal(bm_cells(um)$length, mj$mesh$max_um[first])
  expect_equal(bm_cells(um)$width, mj$mesh$maxwum[first])
  px <- as_bactmap(mj, pixel_size = 1)
  expect_identical(bm_meta(px)$units, "px")
  expect_equal(bm_cells(px)$length, mj$mesh$max.length[first])
  expect_equal(sort(bm_outlines(px)$x_rel), sort(mj$mesh$X_rot))
  # by name of a registered conversion factor
  expect_equal(bm_meta(as_bactmap(mj, pixel_size = MAG))$pixel_size, 0.06455)
  expect_error(as_bactmap(mj, pixel_size = "no such factor"), "not found")
  expect_error(as_bactmap(mj, pixel_size = -1), "positive")
})

test_that("spots and outlines share one coordinate frame", {
  for (bm in list(mj_bm(), as_bactmap(quietly(extr_Oufti(fixture("oufti.csv"), mag = MAG))))) {
    s <- bm_spots(bm)
    o <- bm_outlines(bm)
    inside <- vapply(seq_len(nrow(s)), function(i) {
      oc <- o[o$cell_id == s$cell_id[i], ]
      point_in_polygon(s$x_rel[i], s$y_rel[i], oc$x_rel, oc$y_rel) > 0
    }, logical(1))
    expect_true(all(inside))
  }
})

test_that("objects get their own tables", {
  bm <- as_bactmap(objects_legacy())
  ob <- bm_objects(bm)
  oo <- bm_object_outlines(bm)
  expect_false(anyNA(ob$x))
  expect_true(all(oo$object_id %in% ob$object_id))
  expect_true(all(ob$cell_id %in% bm_cells(bm)$cell_id))
  flat <- tibble::as_tibble(bm, table = "object_outlines")
  expect_true(all(c("x_object", "length_cell", "cell") %in% names(flat)))
})

test_that("condition and channel become factors of the cells", {
  mj <- inp()$mj
  m <- combineDataframes(list(mj$mesh, mj$mesh), listofconditions = c("a", "b"))$finalframe
  s <- combineDataframes(list(mj$spots_relative, mj$spots_relative), listofconditions = c("a", "b"))$finalframe
  bm <- as_bactmap(list(mesh = m, spots_relative = s, pixel2um = mj$pixel2um))
  expect_s3_class(bm_cells(bm)$condition, "factor")
  expect_equal(nrow(bm_cells(bm)), 2 * nrow(bm_cells(mj_bm())))
  expect_equal(nrow(bm_spots(bm)), 2 * nrow(bm_spots(mj_bm())))
})

test_that("as_legacy() gives back the old tables", {
  mj <- inp()$mj
  old <- as_legacy(mj_bm())
  cols <- c("X", "Y", "cell", "frame", "num", "X_rot", "Y_rot", "Xrot_micron", "Yrot_micron",
            "max.length", "max.width", "max_um", "maxwum")
  expect_equal(normalise(by_cell(old$mesh)[cols]), normalise(by_cell(mj$mesh)[cols]))
  cols <- c("x", "y", "cell", "frame", "Lmid", "Dum", "max.length", "max.width", "max_um", "maxwum",
            "pole1", "pole2")
  expect_equal(normalise(old$spots_relative[cols]), normalise(mj$spots_relative[cols]))
  # the old import counted 1 spot for cells without spots
  has <- !is.na(old$spots_relative$x)
  had <- !is.na(mj$spots_relative$x)
  expect_equal(normalise(old$spots_relative[has, c(cols, "totalspot")]),
               normalise(mj$spots_relative[had, c(cols, "totalspot")]))
  expect_true(all(old$spots_relative$totalspot[!has] == 0))
})

test_that("plot functions take a bactmap and draw the same", {
  i <- inp()
  mj <- i$mj
  bm <- mj_bm()
  expect_equal(normalise(quietly(plotTracks(bm))),
               normalise(quietly(plotTracks(meshdata = mj$mesh, spotdata = mj$spots_relative, mag = MAG))))
  cp <- function(...) quietly(createPlotList(..., groups = 2, showPlot = FALSE, getData = TRUE))[c("lengthplot", "widthplot", "mean_outlines")]
  expect_equal(normalise(cp(bm)), normalise(cp(mj$spots_relative, mj$mesh, mag = MAG)), tolerance = 1e-6)
  ol <- objects_legacy()
  expect_equal(normalise(quietly(plotObjects(as_bactmap(ol), groups = 2))),
               normalise(quietly(plotObjects(ol$object_relative, ol$mesh, groups = 2))))
})

test_that("bactmap objects are saved and read back", {
  bm <- mj_bm()
  f <- withr::local_tempfile(fileext = ".rds")
  write_bactmap(bm, f)
  expect_equal(read_bactmap(f), bm)

  skip_if_not_installed("arrow")
  d <- withr::local_tempdir()
  write_bactmap(bm, d)
  expect_true(file.exists(file.path(d, "cells.parquet")))
  back <- read_bactmap(d)
  for (t in c("cells", "outlines", "spots")) {
    expect_equal(as.data.frame(back[[t]]), as.data.frame(bm[[t]]))
  }
  expect_equal(back$meta$pixel_size, bm$meta$pixel_size)
})

test_that("invalid tables are refused", {
  expect_error(new_bactmap(data.frame(cell = 1)), "cell_id")
  expect_error(new_bactmap(data.frame(cell_id = c(1, 1))), "unique")
  expect_error(new_bactmap(data.frame(cell_id = 1), spots = data.frame(spot_id = 1, cell_id = 2)), "not in")
  expect_error(as_bactmap(list(spots_relative = data.frame(x = 1))), "mesh")
})

test_that("real data: the DnaX example converts and shrinks", {
  e <- ex_inp()
  bm <- as_bactmap(list(mesh = e$dnax_mesh, pixel2um = c(x = 0.0645)))
  expect_equal(nrow(bm_cells(bm)), nrow(unique(e$dnax_mesh[c("frame", "cell")])))
  expect_lt(as.numeric(object.size(bm)), as.numeric(object.size(e$dnax_mesh)) / 2)
})

# ---- import functions return a bactmap ----------------------------------------

new_format <- function(expr) withr::with_options(list(bactMAP.output = NULL), quietly(expr))

test_that("import functions return a bactmap by default", {
  bm <- new_format(extr_MicrobeJ(fixture("microbej_contours.csv"), fixture("microbej_maxima.csv"), mag = MAG))
  expect_s3_class(bm, "bactmap")
  expect_equal(bm, as_bactmap(inp()$mj, source = "MicrobeJ"))

  ou <- new_format(extr_Oufti(fixture("oufti.csv"), mag = MAG))
  expect_s3_class(ou, "bactmap")
  expect_equal(ou, as_bactmap(quietly(extr_Oufti(fixture("oufti.csv"), mag = MAG)), source = "Oufti"))

  me <- new_format(extr_Meshes(fixture("mesh.csv"), mag = MAG))
  expect_s3_class(me, "bactmap")
  expect_identical(bm_meta(me)$source, "Meshes")

  # tables that have no place in the model are kept as they are
  oj <- new_format(extr_ObjectJ(fixture("objectj.txt"), mag = MAG, cellList = TRUE))
  expect_s3_class(oj, "bactmap")
  expect_true(all(c("cellList", "chainframe", "GFPframe") %in% names(oj$extra)))
  expect_output(print(oj), "also: cellList")

  # spot-only and image importers keep their format
  expect_false(inherits(new_format(extr_Spots(fixture("spots.csv"))), "bactmap"))
})

test_that("old code reading out$mesh etc. keeps working", {
  bm <- mj_bm()
  rlang::reset_warning_verbosity("bactmap_legacy_dollar")
  expect_warning(m <- bm$mesh, "old table format")
  expect_equal(m, as_legacy(bm)$mesh)
  expect_no_warning(bm$spots_relative) # warns once per session
  expect_equal(bm[["pixel2um"]], as_legacy(bm)$pixel2um)
  expect_null(bm$no_such_table)
  # all detected spots, also those outside cells
  old <- inp()$mj$spotframe
  old$frame <- as.integer(old$frame) # was stored as text
  expect_equal(normalise(bm$spotframe[c("x", "y", "frame")]), normalise(old[c("x", "y", "frame")]))
})

test_that("options(bactMAP.output = 'legacy') gives the old format", {
  out <- withr::with_options(list(bactMAP.output = "legacy"),
                             quietly(extr_Meshes(fixture("mesh.csv"), mag = MAG)))
  expect_false(inherits(out, "bactmap"))
  expect_named(out, "mesh")
})

test_that("bactmap objects are combined with bm_bind() / combineDataframes()", {
  a <- mj_bm()
  b <- bm_bind(a, a, condition = c("WT", "mutant"))
  expect_equal(nrow(bm_cells(b)), 2 * nrow(bm_cells(a)))
  expect_false(anyDuplicated(bm_cells(b)$cell_id) > 0)
  expect_false(anyDuplicated(bm_spots(b)$spot_id) > 0)
  expect_equal(levels(bm_cells(b)$condition), c("WT", "mutant"))
  expect_true(all(stats::na.omit(bm_spots(b)$cell_id) %in% bm_cells(b)$cell_id))
  expect_equal(combineDataframes(list(a, a), listofconditions = c("WT", "mutant")), b)
  expect_error(bm_bind(a, as_bactmap(inp()$mj, pixel_size = 1)), "same pixel size")
  expect_error(bm_bind(a, a, condition = "WT"), "one")
})

test_that("functions that take cell outlines accept a bactmap", {
  s <- stack_inp()
  bm <- as_bactmap(s$smesh)
  expect_equal(normalise(quietly(extr_OriginalCells(s$stack, bm))),
               normalise(quietly(extr_OriginalCells(s$stack, s$smesh))))
  i <- inp()
  mesh_bm <- as_bactmap(list(mesh = i$mesh_raw))
  expect_equal(normalise(quietly(spotsInBox(i$spots_raw, mesh_bm))),
               normalise(quietly(spotsInBox(i$spots_raw, i$mesh_raw))))
})
