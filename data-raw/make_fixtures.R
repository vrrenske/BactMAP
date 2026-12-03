# Generates the synthetic input files used by the test suite.
# Run from the package root:  Rscript data-raw/make_fixtures.R
# Output: tests/testthat/fixtures/*
#
# The data are synthetic rod-shaped cells (capsules) with spots and objects
# inside them. They only need to be realistic enough to exercise the import,
# geometry and plotting code paths; they are not biological data.

set.seed(20261203)
out <- file.path("tests", "testthat", "fixtures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ---- geometry helpers --------------------------------------------------------

# centre line + half width of a capsule of length L and width W, n steps
capsule_rungs <- function(L, W, n = 20) {
  s <- seq(-L / 2, L / 2, length.out = n + 1)
  r <- W / 2
  core <- L / 2 - r
  h <- ifelse(abs(s) <= core, r, sqrt(pmax(0, r^2 - (abs(s) - core)^2)))
  data.frame(s = s, h = h)
}

# closed outline (counter-clockwise), rotated by theta and shifted to (cx, cy)
capsule_outline <- function(L, W, cx, cy, theta, n = 20) {
  r <- capsule_rungs(L, W, n)
  # one side forward, other side backward; drop duplicated pole points
  s <- c(r$s, rev(r$s)[-c(1, nrow(r))])
  h <- c(r$h, -rev(r$h)[-c(1, nrow(r))])
  data.frame(
    X = cx + s * cos(theta) - h * sin(theta),
    Y = cy + s * sin(theta) + h * cos(theta)
  )
}

# random point strictly inside a capsule (in cell coordinates l, d)
inside_point <- function(L, W) {
  l <- stats::runif(1, -0.35 * L, 0.35 * L)
  d <- stats::runif(1, -0.3 * W, 0.3 * W)
  c(l = l, d = d)
}

to_xy <- function(l, d, cx, cy, theta) {
  l <- unname(l); d <- unname(d); cx <- unname(cx); cy <- unname(cy)
  c(x = cx + l * cos(theta) - d * sin(theta),
    y = cy + l * sin(theta) + d * cos(theta))
}

# ---- cell table: 2 frames x 9 cells on a 3x3 grid ---------------------------

cells <- do.call(rbind, lapply(1:2, function(fr) {
  g <- expand.grid(i = 0:2, j = 0:2)
  data.frame(
    frame = fr,
    cell  = seq_len(nrow(g)),
    cx    = 80 + g$i * 160 + stats::runif(nrow(g), -10, 10),
    cy    = 80 + g$j * 160 + stats::runif(nrow(g), -10, 10),
    L     = stats::runif(nrow(g), 30, 70),
    W     = stats::runif(nrow(g), 11, 15),
    theta = stats::runif(nrow(g), 0.1, pi - 0.1)
  )
}))

# ---- generic mesh CSV (extr_Meshes) ------------------------------------------

mesh <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]
  o <- capsule_outline(cc$L, cc$W, cc$cx, cc$cy, cc$theta)
  data.frame(X = round(o$X, 4), Y = round(o$Y, 4), cell = cc$cell, frame = cc$frame)
}))
utils::write.csv(mesh, file.path(out, "mesh.csv"), row.names = FALSE)

# ---- generic spot CSV (extr_Spots): 0-3 spots per cell + 4 background spots --

spots <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]
  n <- sample(0:3, 1)
  if (n == 0) return(NULL)
  do.call(rbind, lapply(seq_len(n), function(i) {
    p <- inside_point(cc$L, cc$W)
    xy <- to_xy(p["l"], p["d"], cc$cx, cc$cy, cc$theta)
    data.frame(x = round(unname(xy["x"]), 4), y = round(unname(xy["y"]), 4), frame = cc$frame)
  }))
}))
background <- data.frame(x = c(5, 250, 500, 10), y = c(5, 10, 500, 400), frame = c(1, 1, 2, 2))
spots <- rbind(spots, background)
utils::write.csv(spots, file.path(out, "spots.csv"), row.names = FALSE)

# ---- objects (small capsules inside cells) for objectInBox -------------------

objects <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]
  if (k %% 2 == 0) return(NULL)
  p <- c(l = stats::runif(1, -0.2, 0.2) * cc$L, d = 0)
  xy <- to_xy(p["l"], p["d"], cc$cx, cc$cy, cc$theta)
  o <- capsule_outline(cc$L * 0.3, cc$W * 0.5, xy["x"], xy["y"], cc$theta, n = 8)
  data.frame(ob_x = round(o$X, 4), ob_y = round(o$Y, 4),
             obID = paste(cc$frame, cc$cell, sep = "_"), frame = cc$frame,
             obpath = seq_len(nrow(o)))
}))
utils::write.csv(objects, file.path(out, "objects.csv"), row.names = FALSE)

# ---- MicrobeJ-style CSVs -------------------------------------------------------

mj_mesh <- data.frame(
  NAME.id  = paste0("b", mesh$cell, "_f", mesh$frame),
  POSITION = mesh$frame,
  COORD.x  = round(mesh$X * 0.06455, 6), # MicrobeJ exports positions in micron
  COORD.y  = round(mesh$Y * 0.06455, 6),
  INDEX    = seq_len(nrow(mesh))
)
utils::write.csv(mj_mesh, file.path(out, "microbej_contours.csv"), row.names = FALSE)

# MicrobeJ "maxima" export: trailing comma on every line, positions in micron
mj_spots <- spots[1:(nrow(spots) - 4), ]
lines <- c(
  "NAME,LOCATION.x,LOCATION.y,PARENT,POSITION,",
  sprintf("m%d,%.6f,%.6f,b0,%d,", seq_len(nrow(mj_spots)), mj_spots$x * 0.06455, mj_spots$y * 0.06455, mj_spots$frame)
)
writeLines(lines, file.path(out, "microbej_maxima.csv"))

# ---- Oufti-style CSV -----------------------------------------------------------

oufti_rows <- vapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]
  r <- capsule_rungs(cc$L, cc$W, n = 20)
  x0 <- cc$cx + r$s * cos(cc$theta) - r$h * sin(cc$theta)
  y0 <- cc$cy + r$s * sin(cc$theta) + r$h * cos(cc$theta)
  x1 <- cc$cx + r$s * cos(cc$theta) + r$h * sin(cc$theta)
  y1 <- cc$cy + r$s * sin(cc$theta) - r$h * cos(cc$theta)
  # Oufti stores the mesh as four ';'-separated vectors: x0;y0;x1;y1
  meshstr <- paste(
    paste(sprintf("%.4f", x0), collapse = " "), paste(sprintf("%.4f", y0), collapse = " "),
    paste(sprintf("%.4f", x1), collapse = " "), paste(sprintf("%.4f", y1), collapse = " "),
    sep = ";")
  # spots: positive l (from pole) and positive d to match Oufti parsing
  n <- (k %% 3)
  if (n == 0) {
    spotstr <- " "
  } else {
    pts <- lapply(seq_len(n), function(i) inside_point(cc$L, cc$W))
    l <- vapply(pts, function(p) p[["l"]] + cc$L / 2, numeric(1))
    d <- vapply(pts, function(p) abs(p[["d"]]), numeric(1))
    xy <- t(vapply(pts, function(p) to_xy(p[["l"]], p[["d"]], cc$cx, cc$cy, cc$theta), numeric(2)))
    spotstr <- paste(
      paste(sprintf("%.4f", l), collapse = " "),
      paste(sprintf("%.4f", d), collapse = " "),
      paste(sprintf("%.4f", xy[, 1]), collapse = " "),
      paste(sprintf("%.4f", xy[, 2]), collapse = " "),
      paste(seq_len(n) * 3, collapse = " "),
      sep = ";"
    )
  }
  paste(paste0("#", cc$frame), cc$cell, "[]", "[]", 1, sprintf("%.4f", cc$L),
        sprintf("%.4f", cc$L * cc$W), meshstr, " ", spotstr, sep = ",")
}, character(1))
writeLines(c(
  "% Synthetic Oufti cellList export for bactMAP tests",
  "% parameters",
  "frameNumber,cellId,ancestors,descendants,birthframe,length,area,mesh,objects,spots",
  oufti_rows
), file.path(out, "oufti.csv"))

# ---- ObjectJ-style tab-delimited export (outline points X1..X11 / Y1..Y11 in um) --

p2um <- 0.0645500
oj_cells <- cells[cells$frame == 1, ][1:6, ]
oj_cell_rows <- do.call(rbind, lapply(seq_len(nrow(oj_cells)), function(k) {
  cc <- oj_cells[k, ]
  o <- capsule_outline(cc$L, cc$W, cc$cx, cc$cy, cc$theta, n = 6)[1:11, ] * p2um
  xs <- stats::setNames(as.list(round(o$X, 4)), paste0("X", 1:11))
  ys <- stats::setNames(as.list(round(o$Y, 4)), paste0("Y", 1:11))
  data.frame(Frame = 5, n = k + 2, ChainAxis = NA, ChainDia = NA,
             CellAxis = round(cc$L * p2um, 4), DiaP = NA, CellDiaM = round(cc$W * p2um, 4),
             ParentID = ifelse(k <= 3, 1, 2), GFPfluor = round(stats::runif(1, 100, 500), 2),
             GFPMax = 900, GFPMean = 300, GFPMid = 250, xs, ys)
}))
oj_chain_rows <- data.frame(Frame = 5, n = 1:2, ChainAxis = c(5.1, 4.2), ChainDia = c(0.8, 0.9),
                            CellAxis = NA, DiaP = NA, CellDiaM = NA, ParentID = NA,
                            GFPfluor = c(1000, 1200), GFPMax = 950, GFPMean = 310, GFPMid = 260)
for (nm in setdiff(names(oj_cell_rows), names(oj_chain_rows))) oj_chain_rows[[nm]] <- NA
oj <- rbind(oj_chain_rows[names(oj_cell_rows)], oj_cell_rows)
utils::write.table(oj, file.path(out, "objectj.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

# ---- small image stack + matching cells (extr_OriginalStack) -----------------

img_cells <- data.frame(
  cell = 1:3, cx = c(30, 64, 98), cy = c(40, 90, 50),
  L = c(30, 40, 26), W = c(11, 12, 10), theta = c(0.4, 1.9, 1.2)
)
nx <- 128
grid <- expand.grid(x = seq_len(nx), y = seq_len(nx))
frames <- lapply(1:2, function(fr) {
  img <- matrix(0.05, nx, nx)
  for (k in seq_len(nrow(img_cells))) {
    cc <- img_cells[k, ]
    dx <- grid$x - cc$cx
    dy <- grid$y - cc$cy
    l <- dx * cos(cc$theta) + dy * sin(cc$theta)
    d <- -dx * sin(cc$theta) + dy * cos(cc$theta)
    inside <- abs(l) < cc$L / 2 & abs(d) < cc$W / 2
    # brighter towards one pole, shifts with frame
    val <- 0.3 + 0.5 * exp(-((l - (fr - 1.5) * 6)^2) / 60)
    # image rows = y, columns = x
    img[cbind(grid$y[inside], grid$x[inside])] <- val[inside]
  }
  img
})
tiff::writeTIFF(frames, file.path(out, "stack.tif"), bits.per.sample = 16L)

img_mesh <- do.call(rbind, lapply(1:2, function(fr) do.call(rbind, lapply(seq_len(nrow(img_cells)), function(k) {
  cc <- img_cells[k, ]
  o <- capsule_outline(cc$L, cc$W, cc$cx, cc$cy, cc$theta, n = 16)
  data.frame(X = round(o$X, 4), Y = round(o$Y, 4), cell = cc$cell, frame = fr,
             num = seq_len(nrow(o)))
}))))
utils::write.csv(img_mesh, file.path(out, "stack_mesh.csv"), row.names = FALSE)

# ---- time-lapse lengths for perc_Division -----------------------------------

tl <- do.call(rbind, lapply(1:6, function(cl) {
  L0 <- stats::runif(1, 2, 3)
  rate <- stats::runif(1, 0.03, 0.06)
  phase <- stats::runif(1, 0, 1)
  t <- 1:40
  g <- (t * rate + phase) %% log(2)
  data.frame(cell = cl, frame = t, max.length = round(L0 * exp(g) + stats::rnorm(40, 0, 0.03), 4))
}))
utils::write.csv(tl, file.path(out, "timelapse.csv"), row.names = FALSE)

message("Fixtures written to ", out)
