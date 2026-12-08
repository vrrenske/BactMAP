# ggplot2 layers (R/layers.R)

bm_fix <- function() {
  i <- inp()
  quietly(as_bactmap(i$mj))
}

test_that("geom_cell_outline() draws one polygon per cell", {
  ol <- as.data.frame(bm_fix(), table = "outlines")
  p <- ggplot2::ggplot(ol, ggplot2::aes(x, y, group = cell_id)) + geom_cell_outline()
  d <- ggplot2::layer_data(p)
  expect_equal(length(unique(d$group)), length(unique(ol$cell_id)))
  expect_true(all(is.na(d$fill)))
  expect_warning(ggplot2::layer_data(ggplot2::ggplot(ol, ggplot2::aes(x, y)) + geom_cell_outline()), "one polygon")
})

test_that("stat_mean_outline() gives the outline of superfun()", {
  mesh <- inp()$mj$mesh
  old <- superfun(mesh, 20, 1)
  p <- ggplot2::ggplot(mesh, ggplot2::aes(X_rot, Y_rot, length = max.length)) + stat_mean_outline(bins = 20)
  d <- ggplot2::layer_data(p)
  # same bins: the mean x of each bin of superfun is in the new outline
  expect_equal(d$x, old$x[-nrow(old)], tolerance = 1e-8)
  expect_equal(d$y, old$y[-nrow(old)], tolerance = 1e-8)
  expect_equal(nrow(d) %% 2, 0)
  expect_true(all(d$y[seq_len(nrow(d) / 2)] > 0))
})

test_that("stat_cell_projection() scales positions to the mean cell", {
  s <- data.frame(x = c(1, 2, -3), y = c(0.5, 1, 0), length = c(4, 8, 12), width = c(2, 4, 2))
  p <- ggplot2::ggplot(s, ggplot2::aes(x, y, length = length, width = width)) + stat_cell_projection(n = 10)
  d <- ggplot2::layer_data(p)
  expect_true(all(c("density", "fill") %in% names(d)))
  # the grid covers the mean cell: length 8, width 8/3
  expect_equal(range(d$x), c(-4, 4))
  expect_equal(range(d$y), c(-4 / 3, 4 / 3))
  # positions scaled to the mean cell: 1*8/4 = 2, 2*8/8 = 2, -3*8/12 = -2
  s2 <- StatCellProjection$setup_data(transform(s, PANEL = 1L, group = -1L), list())
  expect_equal(s2$x, c(2, 2, -2))
  expect_equal(s2$y, c(2 / 3, 2 / 3, 0))
})

test_that("stat_cell_projection() uses one grid for all panels", {
  s <- data.frame(x = c(1, 2, -3, 1, -1), y = c(0.5, 1, 0, 0.2, -0.2), length = c(4, 8, 12, 2, 2),
                  width = c(2, 4, 2, 1, 1), f = c("a", "a", "a", "b", "b"))
  p <- ggplot2::ggplot(s, ggplot2::aes(x, y, length = length, width = width)) +
    stat_cell_projection(n = 10) + ggplot2::facet_wrap(~f)
  d <- expect_no_warning(ggplot2::layer_data(p))
  # panel a has the larger mean cell (length 8, width 8/3); panel b uses the same grid
  expect_equal(range(d$x[d$PANEL == 2]), c(-4, 4))
  expect_equal(range(d$y[d$PANEL == 2]), c(-4 / 3, 4 / 3))
  expect_equal(sort(unique(d$x[d$PANEL == 1])), sort(unique(d$x[d$PANEL == 2])))
})

test_that("stat_demograph() and geom_cell_poles() rank cells by length per panel", {
  s <- data.frame(cell = c("a", "a", "b", "c"), pos = c(-1, 1, 0, 2), length = c(6, 6, 2, 10), f = c(1, 1, 1, 2))
  p <- ggplot2::ggplot(s, ggplot2::aes(y = pos, length = length, cell = cell)) + stat_demograph() + geom_cell_poles()
  d <- ggplot2::layer_data(p, 1)
  expect_equal(d$x, c(2, 2, 1, 3))
  poles <- ggplot2::layer_data(p, 2)
  expect_equal(sort(poles$y[poles$x == 3]), c(-5, 5))
  expect_equal(length(unique(poles$group)), 2)
  # relative positions; ranks per facet
  d2 <- ggplot2::layer_data(p + ggplot2::facet_wrap(~f), 1)
  expect_equal(d2$x[d2$PANEL == 2], 1)
  d3 <- ggplot2::layer_data(ggplot2::ggplot(s, ggplot2::aes(y = pos, length = length, cell = cell)) + stat_demograph(relative = TRUE))
  expect_equal(d3$y, s$pos / s$length)
})

test_that("stat_kymograph() bins fluorescence along the cell per row", {
  px <- expand.grid(x = seq(-4.5, 4.5, 1), frame = 1:3)
  px$values <- px$frame * (px$x > 0) + 1
  px$length <- 10
  kymo <- function(data, ...) StatKymograph$compute_group(transform(data, PANEL = 1L, group = -1L), NULL, ...)
  d <- kymo(data.frame(x = px$x, y = px$frame, fill = px$values, length = px$length), bins = 2)
  expect_equal(nrow(d), 6)
  expect_equal(d$fill[d$x > 0], rep(1, 3))
  expect_equal(d$fill[d$x < 0], 1 / (1:3 + 1))
  # without normalising, and without length (scaled to each row)
  d2 <- kymo(data.frame(x = px$x, y = px$frame, fill = px$values), bins = 2, normalise = FALSE)
  expect_equal(sort(d2$fill[d2$x > 0]), 2:4)
  p <- ggplot2::ggplot(px, ggplot2::aes(x, frame, fill = values, length = length)) + stat_kymograph(bins = 2)
  expect_equal(nrow(ggplot2::layer_data(p)), 6)
})

test_that("geom_rotated_pixel() draws turned squares", {
  px <- data.frame(x = 1:3, y = 0, v = 1:3, a = c(0, pi / 4, pi / 2))
  p <- ggplot2::ggplot(px, ggplot2::aes(x, y, fill = v, angle = a)) + geom_rotated_pixel() + scale_fill_bactmap()
  d <- ggplot2::layer_data(p)
  expect_equal(d$xmax - d$xmin, rep(sqrt(2), 3))
  g <- ggplot2::ggplotGrob(p)
  expect_s3_class(g, "gtable")
})

test_that("bactMAP scales use the palettes", {
  expect_equal(bactmap_palette("GreenYellow"), c("#000000", "#009E73", "#F0E442"))
  expect_error(scale_fill_bactmap("nope"), "Unknown palette")
  expect_s3_class(scale_colour_bactmap("ColdBlue"), "ScaleContinuous")
  expect_s3_class(theme_bactmap(dark = TRUE), "theme")
})
