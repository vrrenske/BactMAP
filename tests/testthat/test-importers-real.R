# Importers on small pieces of real output files (see fixtures/README.md).
# These files are not in the repository (unpublished data); the tests that
# need them are skipped when they are missing.

skip_without <- function(path) {
  testthat::skip_if_not(file.exists(fixture(path)), paste("real-data fixture", path, "not available"))
}

in_format <- function(expr) withr::with_options(list(bactMAP.output = NULL), suppressMessages(expr))

centre_inside <- function(bm, objects) {
  o <- split(bm_outlines(bm), bm_outlines(bm)$cell_id)
  vapply(seq_len(nrow(objects)), function(i) {
    p <- o[[as.character(objects$cell_id[i])]]
    point_in_polygon(objects$x_rel[i], objects$y_rel[i], p$x_rel, p$y_rel) > 0
  }, logical(1))
}

test_that("Oufti CSV export with objects", {
  skip_without("oufti_objects.csv")
  bm <- in_format(extr_Oufti(fixture("oufti_objects.csv")))
  expect_s3_class(bm, "bactmap")
  expect_equal(nrow(bm_cells(bm)), 10)
  expect_equal(sort(unique(bm_cells(bm)$frame)), 1:2)
  ob <- bm_objects(bm)
  expect_equal(nrow(ob), 8)
  expect_true(all(ob$cell_id %in% bm_cells(bm)$cell_id))
  expect_true(all(centre_inside(bm, ob)))
  expect_true(all(bm_object_outlines(bm)$object_id %in% ob$object_id))
})

# The Ilastik export under its own names; "Object Predictions" has a space, which
# is not allowed in package files, so the fixture is stored as crop_mask.tiff.
ilastik_dir <- function(env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  file.copy(fixture("ilastik/crop_mask.tiff"), file.path(d, "crop_Object Predictions.tiff"))
  file.copy(fixture("ilastik/crop_table.csv"), d)
  writeLines("not a mask", file.path(d, "crop_Object Predictions.h5")) # other exports are ignored
  d
}

test_that("Ilastik: stack with object table", {
  skip_without("ilastik/crop_mask.tiff")
  dir <- ilastik_dir()
  bm <- in_format(getFilesIlastik(dir))
  expect_s3_class(bm, "bactmap")
  cells <- bm_cells(bm)
  tab <- utils::read.csv(fixture("ilastik/crop_table.csv"))
  # every object in the table, from both pages of the stack, with its class from the table
  expect_equal(nrow(cells), nrow(tab))
  expect_equal(as.vector(table(cells$frame)), as.vector(table(tab$timestep)))
  expect_equal(sort(as.character(cells$class)), sort(tab$Predicted.Class))
  expect_true(all(cells$length >= cells$width))
  expect_named(bm$extra, "midLines")

  # renaming the classes, in the order of the "Probability of ..." columns
  named <- in_format(getFilesIlastik(dir, name_classes = c("attack", "inside")))
  expect_setequal(unique(as.character(bm_cells(named)$class)), c("attack", "inside"))
  expect_error(in_format(getFilesIlastik(dir, name_classes = "one")), "2 classes")
  expect_error(getFilesIlastik(withr::local_tempdir()), "No Ilastik object predictions")
})

test_that("SuperSegger cell files", {
  skip_without("supersegger/xy1/cell")
  bm <- in_format(extr_SuperSeggerCells(fixture("supersegger"), frames = 1, startframe = 1, mag = MAG))
  expect_s3_class(bm, "bactmap")
  cells <- bm_cells(bm)
  expect_equal(nrow(cells), 4)
  expect_identical(bm_meta(bm)$units, "um")
  expect_true(all(cells$length >= cells$width))
  expect_true(all(cells$length > 0.5 & cells$length < 3))
})

test_that("MicrobeTracker and Oufti .mat layouts are told apart", {
  cell <- list(list(structure(list(1), dim = c(1L, 1L, 1L))))
  frames <- function(n) lapply(seq_len(n), function(i) list(rep(list(cell), 3)))
  # Oufti: struct with fields meshData and cellId
  oufti <- structure(list(frames(2), lapply(1:2, function(i) list(c(5, 6, 7)))),
                     dim = c(2L, 1L, 1L), dimnames = list(c("meshData", "cellId"), NULL, NULL))
  expect_true(is_oufti_celllist(oufti))
  # MicrobeTracker: one element per frame
  expect_false(is_oufti_celllist(frames(5)))
  expect_false(is_oufti_celllist(frames(2)))
})

test_that("MATLAB v7.3 files give a clear error", {
  f <- withr::local_tempfile(fileext = ".mat")
  writeBin(c(charToRaw("MATLAB 7.3 MAT-file, Platform: PCWIN64, Created on: Mon Dec 18 2023 HDF5 schema 1.00 ."), as.raw(rep(32, 40))), f)
  expect_error(read_mat(f, "Export as .csv."), "v7.3")
  expect_error(read_mat(file.path(tempdir(), "no_such_file.mat")), "not found")
})
