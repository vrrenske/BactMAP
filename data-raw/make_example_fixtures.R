# Takes small subsets of the real example datasets (example_datasets/data/*.rda)
# for the regression tests, so the tests do not depend on the full datasets.
# Run from the package root:  Rscript data-raw/make_example_fixtures.R
# Output: tests/testthat/fixtures/examples.rds

e <- new.env()
for (f in list.files(file.path("example_datasets", "data"), pattern = "\\.rda$", full.names = TRUE)) {
  load(f, envir = e)
}

frames <- 1:4
vanfl_cells <- function(obj, mesh, n = 8) {
  cells <- utils::head(sort(unique(obj$cell[obj$frame == 1])), n)
  list(obj = obj[obj$frame == 1 & obj$cell %in% cells, ],
       mesh = mesh[mesh$frame == 1 & mesh$cell %in% cells, ])
}
wt <- vanfl_cells(e$VanFL_objWT, e$VanFL_meshWT)
dm <- vanfl_cells(e$VanFL_objDM, e$VanFL_meshDM)

ex <- list(
  dnax_mesh = e$DnaX_mesh[e$DnaX_mesh$frame %in% frames, ],
  dnax_tracks = e$DnaX_tracks[e$DnaX_tracks$frame %in% frames, ],
  ftsz_tracks = e$FtsZ_tracks[e$FtsZ_tracks$frame %in% frames, ],
  turned4 = e$TurnedCell4[e$TurnedCell4$frame %in% c(1:3, 20:22), ],
  vanfl_mesh_wt = wt$mesh, vanfl_obj_wt = wt$obj,
  vanfl_mesh_dm = dm$mesh, vanfl_obj_dm = dm$obj,
  ssbb_phylos = e$ssbB_phylos,
  ssbb_meanfluo = e$ssbB_meanfluo
)
ex <- lapply(ex, function(x) { if (is.data.frame(x)) rownames(x) <- NULL; x })

out <- file.path("tests", "testthat", "fixtures", "examples.rds")
saveRDS(ex, out, version = 3, compress = "xz")
message("Wrote ", out, " (", round(file.size(out) / 1024), " KB)")
