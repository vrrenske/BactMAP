# How to use the bactmap object and the ggplot2 layers

This is a short guide for bactMAP 0.2. The examples use the
[example datasets](https://veeninglab.com/f/example_datasets.zip): set the working directory to the
folder `data` in the zip.

```r
library(bactMAP)
library(ggplot2)
```

## 1. Get a bactmap object

The import functions for cell outlines (`extr_Oufti()`, `extr_MicrobeJ()`, `extr_ObjectJ()`,
`extr_Meshes()`, `extr_Morphometrics()`, `extr_SuperSeggerCells()`, `getFilesIlastik()`) return a
bactmap object. Give the pixel size with `mag`, so that sizes are in micron:

```r
# bm <- extr_Oufti("myOuftiFile.mat", mag = "100x_DVMolgen")
```

Segmentation masks (Omnipose, Cellpose, MiSiC, ...) are read with `extr_Mask()`. It measures the
cell length along a midline that follows curved cells, and can link objects from a second mask and
spots from a table:

```r
# bm <- extr_Mask("phase_cp_masks.tif", mag = "100x_DVMolgen",
#                 objects = "foci_masks.tif", spots = "spots.csv")  # spot positions in pixels
# bm$extra$midlines  # the midline of every cell, in pixels
```

`extr_Outlines()` does the same from outlines: the `_cp_outlines.txt` files of Cellpose and
Omnipose, or ImageJ ROIs (a `RoiSet.zip` or `.roi` files):

```r
# bm <- extr_Outlines("phase_cp_outlines.txt", mag = "100x_DVMolgen")
# bm <- extr_Outlines("RoiSet.zip", mag = "100x_DVMolgen", image_size = "phase.tif")
```

You can also convert old data frames, or the output of `spotsInBox()`, with `as_bactmap()`:

```r
load("DnaX_mesh.rda")
load("DnaX_tracks.rda")

bm <- as_bactmap(spotsInBox(DnaX_tracks, DnaX_mesh, meshInOutput = TRUE),
                 pixel_size = "100x_DVMolgen")
bm
#> <bactmap> 839 cells in 181 frame(s) | 54836 outline points | 1260 spots | 0 objects
#> units: um (pixel size 0.06455 um)
```

`pixel_size` is a number (in micron), or the name of a magnification converter (see
`addPixels2um()`).

## 2. What is inside

A bactmap object holds up to five tables, linked by `cell_id` and `object_id`:

| Table | One row per | Get it with |
|---|---|---|
| cells | cell (and frame) | `bm_cells(bm)` |
| outlines | point of a cell outline | `bm_outlines(bm)` |
| spots | spot | `bm_spots(bm)` |
| objects | object | `bm_objects(bm)` |
| object outlines | point of an object outline | `bm_object_outlines(bm)` |

The values of a cell (`length`, `width`, `area`, `angle`, ...) are stored once, in `cells`.
`bm_meta(bm)` gives the pixel size, the unit and the program the data came from.

There are two kinds of coordinates:

- `x`, `y`: the position in the image, always in pixels, so you can draw on top of the image.
- `x_rel`, `y_rel`: the position inside the cell, with the cell lying flat (its length along x) and
  its middle at (0, 0). These are in the unit of the object (`um` when the pixel size is known),
  like `length`, `width` and `area`.

Spots outside every cell are kept, with `cell_id = NA`.

## 3. Get a table for plotting

For plots and analysis you usually want one table with the cell values on every row:

```r
cells <- as.data.frame(bm, table = "cells")
outlines <- as.data.frame(bm, table = "outlines")
spots <- as.data.frame(bm, table = "spots")
spots <- spots[!is.na(spots$cell_id), ] # only the spots inside a cell
```

`tibble::as_tibble(bm, table = "spots")` gives the same as a tibble.

## 4. Plot with the layers

The layers work on these tables. Map the columns, then combine, facet and theme as in any ggplot.

**Cell outlines**: map `group = cell_id`.

```r
ggplot(outlines[outlines$frame == 1, ], aes(x, y, group = cell_id)) +
  geom_cell_outline() +
  geom_point(data = spots[spots$frame == 1, ], aes(x, y), inherit.aes = FALSE, colour = "red") +
  coord_fixed()
```

**Spots on the mean cell** (the heatmap of `createPlotList()`), here per length group:

```r
cells$size <- factor(dplyr::ntile(cells$length, 3), labels = c("short", "medium", "long"))
spots <- merge(spots, cells[c("cell_id", "size")])
outlines <- merge(outlines, cells[c("cell_id", "size")])

ggplot(spots, aes(x_rel, y_rel, length = length, width = width)) +
  stat_cell_projection() +                             # density, scaled to the mean cell
  stat_mean_outline(data = outlines, colour = "white") + # the mean outline
  scale_fill_bactmap("GreenYellow") +
  facet_wrap(~size, ncol = 1) +
  coord_fixed() +
  theme_bactmap(dark = TRUE)
```

**Demograph** (positions along the cell, cells ordered by length):

```r
ggplot(spots, aes(y = x_rel, length = length, cell = cell_id)) +
  stat_demograph() +
  geom_cell_poles()
```

**Kymograph** of the image pixels of one cell over time (the output of `extr_OriginalCells()`):

```r
load("TurnedCell4.rda")
pixels <- unique(TurnedCell4[c("frame", "pointN", "X_rot", "values", "max.length")])

ggplot(pixels, aes(X_rot, frame, fill = values, length = max.length)) +
  stat_kymograph(bins = 25) +
  scale_fill_bactmap("OrangeHot") +
  scale_y_reverse()
```

All layers:

| Layer | Use |
|---|---|
| `geom_cell_outline()` | cell or object outlines |
| `stat_mean_outline()` | the mean outline of a group of cells (map `length`) |
| `stat_cell_projection()` | positions scaled to the mean cell, as a density (map `length`, `width`) |
| `stat_demograph()`, `geom_cell_poles()` | positions against the rank of the cell by length (map `length`, `cell`) |
| `stat_kymograph()` | fluorescence binned along the cell, per frame or per cell |
| `geom_rotated_pixel()` | image pixels as squares turned with the cell (map `angle`) |
| `scale_fill_bactmap()`, `scale_colour_bactmap()` | the bactMAP palettes (`showCurrentPalettes()`) |
| `theme_bactmap()` | a plain theme; `dark = TRUE` for heatmaps |

See `?stat_cell_projection` etc. for the details, and the wiki page "Plotting with ggplot2 layers"
for more examples.

## 5. The old plot functions

`createPlotList()`, `plotOverlay()`, `plotTracks()`, `plotObjects()`, `plotRaw()`, `plotCellsTime()`,
`spotsInBox()` and `objectInBox()` accept a bactmap object, and still work with the old data frames:

```r
plots <- createPlotList(bm, groups = 3, showPlot = FALSE)
plots$plottotal
```

## 6. Combine experiments

`bm_bind()` combines bactmap objects (with the same pixel size) and adds a `condition` and/or
`channel` to the cells:

```r
# both <- bm_bind(bm_wildtype, bm_mutant, condition = c("WT", "mutant"))
# ggplot(...) + facet_wrap(~condition)
```

## 7. Save and load

```r
write_bactmap(bm, "dnax.rds")   # one file
bm <- read_bactmap("dnax.rds")
# write_bactmap(bm, "dnax_folder") saves one Parquet file per table (needs the arrow package)
```

## 8. Old code

Old code keeps working:

- `bm$mesh`, `bm$spots_relative`, `bm$object_relative` give the old tables, with a warning once per
  session.
- `as_legacy(bm)` gives the whole old list.
- `options(bactMAP.output = "legacy")` makes the import functions return the old list again.
