# Regression scenarios.
#
# Each scenario runs a piece of the public API on the synthetic fixtures in
# tests/testthat/fixtures and returns plain data (data frames, numbers and the
# computed data of every ggplot layer). The same scenarios are used by
#   * data-raw/make_baseline.R  - to record the output of a reference version
#   * test-baseline.R           - to check the current code still gives the same
#
# If an intentional change alters an output, re-run data-raw/make_baseline.R and
# review the diff of tests/testthat/_baseline/ in git.

fixture <- function(...) {
  p <- file.path("tests", "testthat", "fixtures", ...)
  if (file.exists(p)) return(p)
  testthat::test_path("fixtures", ...)
}

baseline_dir <- function() {
  p <- file.path("tests", "testthat", "_baseline")
  if (dir.exists(p)) return(p)
  testthat::test_path("_baseline")
}

MAG <- "100x_DVMolgen"

# The regression scenarios compare against the old list format of the import
# functions (the new bactmap objects are tested in test-bactmap.R).
options(bactMAP.output = "legacy")

quietly <- function(expr) suppressWarnings(suppressMessages(expr))

# computed data of every layer of a ggplot (independent of how aes were written)
plot_data <- function(p) {
  if (!inherits(p, "ggplot")) return(NULL)
  set.seed(1) # geom_jitter and friends
  b <- ggplot2::ggplot_build(p)
  lapply(b$data, function(d) {
    d <- as.data.frame(d)
    # list-columns cannot be compared reliably
    d[!vapply(d, is.list, logical(1))]
  })
}

# ggplot numbers groups in the (locale dependent) sort order of the grouping
# values, e.g. R CMD check sorts with C collation. In ggplot layer data
# (recognised by the PANEL column) renumber groups by their first row in a
# locale-independent order instead.
canonical_groups <- function(x) {
  if (!all(c("group", "PANEL") %in% names(x)) || nrow(x) == 0 || all(x$group == -1)) return(x)
  other <- sort(setdiff(names(x), "group"), method = "radix")
  cols <- lapply(x[other], function(v) if (is.numeric(v)) format(signif(v, 8), digits = 8) else as.character(v))
  rows <- do.call(paste, c(unname(cols), list(sep = "\r")))
  # signature of a group = all its rows, sorted; identical groups are interchangeable
  sig <- vapply(split(rows, x$group), function(r) paste(sort(r, method = "radix"), collapse = "\n"), "")
  rank <- order(order(sig, method = "radix"))
  x$group <- rank[match(x$group, as.numeric(names(sig)))]
  x
}

# make outputs comparable: drop tibble/rowname differences, factors -> character,
# rows in a canonical order
normalise <- function(x) {
  if (inherits(x, "ggplot")) return(normalise(plot_data(x)))
  if (is.data.frame(x)) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    for (n in names(x)) {
      if (is.factor(x[[n]])) x[[n]] <- as.character(x[[n]])
      if (is.list(x[[n]])) { x[[n]] <- NULL; next }
      attributes(x[[n]]) <- NULL
    }
    x <- canonical_groups(x)
    # column order is not meaningful (e.g. depends on the order of aes())
    x <- x[sort(names(x), method = "radix")]
    if (nrow(x) > 0 && ncol(x) > 0) {
      x <- x[do.call(order, c(unname(as.list(x)), list(method = "radix"))), , drop = FALSE]
    }
    rownames(x) <- NULL
    return(x)
  }
  if (is.list(x) && !is.null(names(x))) return(lapply(x, normalise))
  if (is.list(x)) return(lapply(x, normalise))
  x
}

# ---- shared inputs -----------------------------------------------------------

inp <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    mesh_raw <- utils::read.csv(fixture("mesh.csv"))
    spots_raw <- utils::read.csv(fixture("spots.csv"))
    objects_raw <- utils::read.csv(fixture("objects.csv"))
    mesh <- quietly(extr_Meshes(fixture("mesh.csv"), mag = MAG)$mesh)
    mj <- quietly(extr_MicrobeJ(fixture("microbej_contours.csv"),
                                fixture("microbej_maxima.csv"), mag = MAG))
    cache <<- list(mesh_raw = mesh_raw, spots_raw = spots_raw,
                   objects_raw = objects_raw, mesh = mesh, mj = mj)
    cache
  }
})

stack_inp <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    stack <- quietly(extr_OriginalStack(fixture("stack.tif")))
    smesh <- utils::read.csv(fixture("stack_mesh.csv"))
    cells <- quietly(extr_OriginalCells(stack, smesh))
    cache <<- list(stack = stack, smesh = smesh, cells = cells)
    cache
  }
})

ex_inp <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- readRDS(fixture("examples.rds"))
    cache
  }
})

# ---- scenarios ---------------------------------------------------------------

scenarios <- list(

  extr_meshes = function() {
    quietly(extr_Meshes(fixture("mesh.csv"), mag = MAG)$mesh)
  },

  extr_meshes_noturn = function() {
    quietly(extr_Meshes(fixture("mesh.csv"), turn = FALSE)$mesh)
  },

  extr_spots = function() {
    quietly(extr_Spots(fixture("spots.csv"))$spotframe)
  },

  spots_in_box = function() {
    i <- inp()
    quietly(spotsInBox(i$spots_raw, i$mesh_raw, meshInOutput = TRUE))
  },

  object_in_box = function() {
    i <- inp()
    quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG))
  },

  extr_microbej = function() {
    inp()$mj
  },

  extr_microbej_contours_only = function() {
    quietly(extr_MicrobeJ(fixture("microbej_contours.csv"), mag = MAG))
  },

  extr_oufti = function() {
    quietly(extr_Oufti(fixture("oufti.csv"), mag = MAG))
  },

  extr_objectj = function() {
    quietly(extr_ObjectJ(fixture("objectj.txt"), mag = MAG, cellList = TRUE))
  },

  one_per_cell = function() {
    quietly(onePerCell(inp()$mesh))
  },

  combine_dataframes = function() {
    m <- inp()$mesh
    quietly(combineDataframes(list(m, m), listofconditions = c("a", "b"),
                              listofchannels = c("gfp", "rfp"), output = "all"))
  },

  perc_division = function() {
    tl <- utils::read.csv(fixture("timelapse.csv"))
    quietly(perc_Division(tl, av = TRUE, plotgrowth = TRUE))
  },

  orient_cells = function() {
    i <- inp()
    quietly(orientCells(i$mj$spots_relative, i$mj$mesh))
  },

  create_plot_list = function() {
    i <- inp()
    out <- quietly(createPlotList(i$mj$spots_relative, i$mj$mesh, groups = 2,
                                  mag = MAG, showPlot = FALSE, getData = TRUE))
    out[c("lengthplot", "widthplot", "plottotal", "qplots_separate",
          "mean_outlines", "spotdata", "meshdata", "data_summary", "pixel2um")]
  },

  plot_objects = function() {
    i <- inp()
    ob <- quietly(objectInBox(i$objects_raw, i$mesh, mag = MAG))
    list(
      with_mesh = quietly(plotObjects(ob, i$mesh, groups = 2)),
      no_mesh = quietly(plotObjects(ob))
    )
  },

  plot_overlay = function() {
    i <- inp()
    m <- combineDataframes(list(i$mj$mesh, i$mj$mesh), listofconditions = c("a", "b"))$finalframe
    s <- combineDataframes(list(i$mj$spots_relative, i$mj$spots_relative),
                           listofconditions = c("a", "b"))$finalframe
    p <- quietly(plotOverlay(meshdata = m, spotdata = s, by = "condition", type = "all",
                             quantiles = 2, summaryquant = TRUE))
    p
  },

  plot_tracks = function() {
    i <- inp()
    s <- i$mj$spots_relative
    list(
      both = quietly(plotTracks(meshdata = i$mj$mesh, spotdata = s, mag = MAG)),
      length = quietly(plotTracks(spotdata = s, dimension = "length", mag = MAG))
    )
  },

  original_stack = function() {
    s <- stack_inp()
    list(frame1 = s$stack[[1]], frame2 = s$stack[[2]])
  },

  original_cells = function() {
    stack_inp()$cells
  },

  kymo = function() {
    cells <- stack_inp()$cells$rawdata_turned
    list(
      prep = quietly(prepForKymo(cells, bins = 10)),
      demograph = quietly(bactKymo(cells, bins = 10)),
      time_one = quietly(bactKymo(cells, timeD = TRUE, cells = 1, bins = 10)),
      time_sizeav = quietly(bactKymo(cells, timeD = TRUE, cells = 1, bins = 10,
                                     sizeAV = TRUE, mag = MAG))
    )
  },

  plot_raw = function() {
    s <- stack_inp()
    quietly(plotRaw(s$stack, s$smesh, frameN = 1))
  },

  palettes = function() {
    list(pal = getPalette(), one = getPalette("GreenYellow"),
         cud = colorsCUD(), cud_named = colorsCUD(c("a", "b")), micron = micron())
  },

  # ---- real data: subsets of example_datasets (see data-raw/make_example_fixtures.R)

  ex_dnax_spots_in_box = function() {
    e <- ex_inp()
    spots <- e$dnax_tracks[, c("x", "y", "frame")]
    mesh <- e$dnax_mesh[, c("X", "Y", "cell", "frame", "num")]
    quietly(spotsInBox(spots, mesh))
  },

  ex_dnax_plot_tracks = function() {
    e <- ex_inp()
    list(
      both = quietly(plotTracks(meshdata = e$dnax_mesh, spotdata = e$dnax_tracks, mag = MAG)),
      tracks = quietly(plotTracks(spotdata = e$dnax_tracks, tracks = TRUE, dimension = "length", mag = MAG)),
      one_cell = quietly(plotTracks(meshdata = e$dnax_mesh, spotdata = e$dnax_tracks, cell = 5, mag = MAG))
    )
  },

  ex_ftsz_plot_tracks = function() {
    e <- ex_inp()
    list(
      length = quietly(plotTracks(spotdata = e$ftsz_tracks, dimension = "length", mag = MAG)),
      width = quietly(plotTracks(spotdata = e$ftsz_tracks, dimension = "width", mag = MAG))
    )
  },

  ex_vanfl_mesh_turn = function() {
    m <- ex_inp()$vanfl_mesh_wt[, c("X", "Y", "cell", "frame", "num")]
    quietly(meshTurn(m))
  },

  ex_vanfl_plot_objects = function() {
    e <- ex_inp()
    list(
      with_mesh = quietly(plotObjects(e$vanfl_obj_wt, e$vanfl_mesh_wt, groups = 2)),
      no_mesh = quietly(plotObjects(e$vanfl_obj_dm))
    )
  },

  ex_vanfl_overlay = function() {
    e <- ex_inp()
    m <- quietly(combineDataframes(list(e$vanfl_mesh_wt, e$vanfl_mesh_dm),
                                   listofconditions = c("WT", "DM"))$finalframe)
    o <- quietly(combineDataframes(list(e$vanfl_obj_wt, e$vanfl_obj_dm),
                                   listofconditions = c("WT", "DM"))$finalframe)
    list(
      combined_mesh = m,
      overlay = quietly(plotOverlay(meshdata = m, objectdata = o, by = "condition",
                                    type = "projection", mag = MAG))
    )
  },

  ex_turned_kymo = function() {
    cells <- ex_inp()$turned4
    list(
      demograph = quietly(bactKymo(cells, bins = 10)),
      time = quietly(bactKymo(cells, timeD = TRUE, cells = 4, bins = 10))
    )
  },

  ex_turned_cells_time = function() {
    cells <- ex_inp()$turned4
    quietly(plotCellsTime(cells, cellN = 4))
  },

  ex_ssbb_tree = function() {
    if (!requireNamespace("ggtree", quietly = TRUE)) return("ggtree not installed")
    e <- ex_inp()
    p <- quietly(plotTreeBasic(e$ssbb_phylos, e$ssbb_meanfluo))
    # ggtree layers carry ggtree-specific columns; the tree layout is what matters
    as.data.frame(p$data)[, c("node", "parent", "x", "y", "branch.length", "isTip", "cell", "fluormean")]
  }
)

run_scenario <- function(name) normalise(scenarios[[name]]())
