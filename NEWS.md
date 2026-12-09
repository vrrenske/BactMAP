## News

### Version 0.2.0.9000 (development)

#### New data model

* New `bactmap` object: the cells, cell outlines, spots, objects and object outlines of an experiment as separate tables linked by integer `cell_id` / `object_id`. Per-cell values (length, width, area, ...) are stored once per cell instead of on every outline point, relative coordinates are called `x_rel` / `y_rel` in every table, and all sizes are in one unit (micron when the pixel size is known, recorded in the metadata). For the DnaX example this takes 3x less memory.
* `as_bactmap()` converts the output of the `extr_*()` functions; `as_legacy()` converts back. Get the tables with `bm_cells()`, `bm_outlines()`, `bm_spots()`, `bm_objects()`, `bm_object_outlines()` and `bm_meta()`, or one flat table with `as.data.frame(x, table = "spots")` / `tibble::as_tibble()`.
* `write_bactmap()` / `read_bactmap()` save a bactmap as `.rds`, or as a folder of Parquet files (with the arrow package).
* `plotTracks()`, `plotOverlay()`, `createPlotList()`, `plotObjects()`, `plotRaw()`, `plotCellsTime()`, `extr_OriginalCells()`, `spotsInBox()` and `objectInBox()` accept a bactmap object instead of separate data frames.
* **Breaking:** the importers of cell outlines (`extr_Oufti()`, `extr_MicrobeJ()`, `extr_ObjectJ()`, `extr_Meshes()`, `extr_Morphometrics()`, `extr_SuperSeggerCells()`, `getFilesIlastik()`) now return a bactmap object. Old code keeps working: `out$mesh`, `out$spots_relative` etc. still give the old tables (with a warning once per session). Set `options(bactMAP.output = "legacy")` to get the old list, or convert with `as_legacy()`. Importers of spots only (`extr_Spots()`) and images are unchanged.
* Output that has no place in the model (e.g. ObjectJ's `cellList`, Ilastik's `midLines`) is kept in `x$extra` and listed by `print()`. Spots found outside any cell are kept with `cell_id = NA`. Ilastik's `class` is part of the cell key.
* `bm_bind()` combines bactmap objects, with an optional `condition` / `channel` per object; `combineDataframes()` does the same when given bactmap objects.
* Cells without spots now have `totalspot = 0` (was 1) after a round trip through `as_legacy()`.

#### Plots as ggplot2 layers

New ggplot2 layers that work on the flat tables of a bactmap (`as.data.frame(bm, table = "outlines")`, `"spots"`, ...), so plots can be combined, faceted and themed like any ggplot:

* `geom_cell_outline()`: cell outlines (map `group = cell_id`).
* `stat_mean_outline()`: the mean outline of a group of cells (as used by `plotOverlay()` and `createPlotList()`; gives the same outline).
* `stat_cell_projection()`: spot or object positions scaled to the mean cell of each panel, as a 2D density (the heatmaps of `createPlotList()` and `plotOverlay(type = "projection")`).
* `stat_demograph()` and `geom_cell_poles()`: positions along the cell against the rank of the cell by length, per panel (the length/width plots of `createPlotList()`).
* `stat_kymograph()`: fluorescence binned along the cell per frame or per cell (`prepForKymo()` + `bactKymo()`).
* `geom_rotated_pixel()`: image pixels as squares turned with the cell (as in `plotCellsTime()`).
* `scale_fill_bactmap()`, `scale_colour_bactmap()` (the bactMAP palettes, including ones added with `addPalette()`) and `theme_bactmap()`.

The old plot functions are unchanged and still work; for new plots the layers are recommended.

#### Import of segmentation masks

* New `extr_Mask()`: cell outlines, length, width and area straight from segmentation masks (Omnipose, Cellpose, MiSiC, ...), without MicrobeJ in between. It reads label masks (one number per cell) and binary masks (separate patches), as single TIFFs, multi-page stacks (one frame per page), several files or a folder, and returns a bactmap.
  * The length is measured along the midline: a smooth curve along the medial axis of the cell, extended to the outline at both poles, so curved cells get their real length (on synthetic straight and curved cells within 2% of the true length; on curved MiSiC cells up to twice the bounding-box length). The width is twice the distance from the midline to the outline: `width` the largest, `mean_width` the mean. The midlines are kept in `x$extra$midlines`.
  * Optionally links objects from a second mask (e.g. a segmentation of the fluorescence) and spots from a table (columns `x`, `y` in pixels and `frame`) to the cells.
  * Cells touching the image edge and specks under `min_area` pixels are left out.
* New `extr_Outlines()`: the same measurements from cell outlines instead of masks: the outline text files of Cellpose and Omnipose (`*_cp_outlines.txt`) and ImageJ ROIs (`.roi` files or a `RoiSet.zip` from the ROI Manager; polygon, freehand, traced, rectangle and oval ROIs, also with sub-pixel coordinates). Outlines through the boundary pixels (Cellpose, and ROIs made from its outlines) are filled in to the cell pixels, so the cells are measured exactly as from the mask: on an Omnipose image with 759 cells, mask, text file and ROIs gave the same 683 cells with identical length, width and area. The image size, needed to leave out cells at the right and bottom edges, is taken from the mask or image next to a `_cp_outlines.txt` file, or given with `image_size`.

#### Importers tested on real data

* `extr_Oufti()` reads MicrobeTracker `.mat` files (a cell list per frame) as well as Oufti ones. Spot fields are read by name, as MicrobeTracker stores them in another order (`l, magnitude, w, h, b, d, x, y, positions`); its extra fields are kept. MATLAB v7.3 (HDF5) files, which Oufti uses for large data sets, give a clear error that suggests the CSV export. `mean.signal` / `sd.signal` were never computed from `signal1`; they now are.
* `getFilesIlastik()`:
  * reads multi-page TIFF stacks, one frame per page (using the table's `timestep`), and several stacks in one folder;
  * pairs each `<name>_Object Predictions.tif(f)` with its own `<name>_table.csv`, and ignores other files (e.g. the `.h5` export);
  * takes the class of each object from the table. The mask values were assumed to be classes, which is not true for every export: in the test data all objects of the second class were lost. `name_classes` now defaults to the class names in the table, and renames them when given;
  * links an outline to the object whose centre lies inside it (was: whose bounding box held the outline's mean point). On a real 11-frame stack this keeps 3588 instead of 2800 of 3794 objects;
  * `area_um` is now in µm² (was multiplied by the pixel size once);
  * no longer needs the tiff package, and no longer stops on small or irregular objects for which the midline cannot be fitted.
* `extr_Morphometrics()` explains that a file has no fitted contours (older Morphometrics versions save only `Xperim`/`Yperim`) instead of failing with a data frame error.
* `extr_Morphometrics()`: when the file has no `length`, the cell length is the long side of the contour's minimal bounding box (as the width already was). It was the straight distance between Morphometrics' two pole points, which made about 10% of round cells wider than long.
* Removed two filters that left cells out without telling: `extr_Oufti()` (CSV) dropped the shortest 2% of the cells, and `getFilesIlastik()` dropped objects with a midline over 3 times the median length (in the test data 202 objects, 19% of one class).

#### Bug fixes

* Spots and objects outside a cell's width are now left out of `spots_relative` / `object_relative`. The filter compared the distance from the midline (in µm) with half the width in pixels, so it hardly ever removed anything; and it checked `Lmid` instead of `Dum` for missing values, which could add empty rows.
* `extr_MicrobeJ()`:
  * when contours are found to be in µm and are converted to pixels, the cell length and width are converted with them. The width stayed in µm, so `maxwum` was about 15x too small;
  * the spot table keeps the `cellID` (MicrobeJ's `PARENT`); it was always dropped. Spots whose parent is not a contour name are kept;
  * several spot or object files at once (a `list()` of paths) work: the spot files were read with the separator as pixel size and stored under the wrong name; the object files were read and then overwritten by the first.
* `extr_ObjectJ()`: the GFP columns of chains are kept when they have values (a misplaced bracket made the check always true).
* `extr_Oufti(phylo = TRUE)`: no longer fails on `spot_mesh[,,...]`, no longer replaces the genealogy with the spot table, keeps cells without spots, and works when there are no spots.
* `orientCells()`:
  * works (it failed on `"l" %>% colnames(...)` and on `missing()` of a local variable);
  * turns each cell to the side most of its spots are on, as documented (it only turned cells with all spots on one side);
  * no longer repeats the cell outline rows once per spot.
* `plotOverlay()`: `equal_groups = FALSE` makes bins of equal width as documented (all cells ended up in one group); object data alone works.
* `createPlotList()` works without `meshdata`.
* `bactKymo()` and the other image plots accept a vector of cell numbers in `cells` (`if (cells != "all")` is an error for vectors in R >= 4.2).
* `combineDataframes()` works with a list of one data frame.

Found by running the wiki tutorials on the example data sets:

* `plotOverlay()`:
  * with `by = "condition"`, the object outlines in the length and width plots are drawn per object (they were joined into one line across all cells);
  * objects and spots in cells without an outline are left out of the projection (they made an empty `NA` row of panels).
* `plotTreeBasic(yscalechange = TRUE)` puts the values on the y axis as numbers; adding any layer failed with "default method not implemented for type 'list'". The tree lines use `linewidth`.
* `createPlotList(viridis = TRUE)` works: the viridis option (e.g. `"magma"`) was used as a colour.
* `extr_ISBatch()` gives a clear error for a missing file or another file type, and reads `.TXT`/`.CSV` too; `objectInBox()` explains when the objects have already been linked to cells and lack `ob_x`/`ob_y`.
* `createPlotList(meshdata = NULL)` (e.g. `spotsInBox(...)$mesh` without `meshInOutput = TRUE`) gives a clear error instead of "replacement has 2 rows, data has 0".

#### Faster processing

* Turning cells (`meshTurn()`), finding spots in cells (`spotsInBox()`), object centres and pixel rotation are vectorised: the bounding box is computed once per cell, and the rotation for all rows at once. On the DnaX example `meshTurn()` and `spotsInBox()` are 3-4x faster; rotating raw image pixels is about 50x faster.
* Data frames are no longer grown row by row (`rbind()` in a loop) in the Oufti, Morphometrics and ObjectJ importers.
* Image pixel coordinates are stored as integers.
* Removed the unused function `spotrExtractSpotsObjectJ()`.

#### Dependencies

Dependency overhaul. Results are checked against the output of version 0.1.0.1 with a regression test suite (`tests/testthat`).

* Requires R >= 4.1 and ggplot2 >= 3.5.0 (also works with ggplot2 4.0).
* Removed dependencies: plyr, reshape2, stringr, methods, shotGroups, sp, raster, rgeos, MASS, mvtnorm, gridExtra, grid, pbapply, ggimage and tidyverse. Bounding boxes, point-in-polygon tests, polygon areas and minimum enclosing circles are now computed by internal functions with the same output.
* New hard dependencies: cli (progress bars), patchwork (combined plots), tidyselect.
* ggtree is no longer needed to load the package; it is only asked for (and installed via BiocManager) when `plotTreeBasic()` is used.
* Optional packages are now requested with `rlang::check_installed()` instead of an interactive yes/no prompt.
* Mask outlines (SuperSegger, Ilastik) are now made with terra instead of raster/rgeos. Outlines are identical but no longer contain extra vertices on straight edges. Holes in Ilastik masks are ignored.
* `createPlotList()` works again with current ggplot2. Its combined plots and `showCurrentPalettes()` are now patchwork objects. The midpoint of the density colour gradient is taken from ggplot's own density estimate instead of `MASS::kde2d()`.
* `onePerCell()` works again with current dplyr.
* `getFilesIlastik()` is now exported.
* Updated to current ggplot2/dplyr API (`aes()` with `.data`, `after_stat()`, `linewidth`).
* Continuous integration moved from Travis to GitHub Actions.


### Version 0.1.0.0

This is the first official version of BactMAP. For those who have been using the development versions for a while, there are a few changes:

1. Naming consistencies: *createPlotlist* was changed into *createPlotList* ; *plottreebasic* to *plotTreeBasic*.
2. All *extr*-functions now have a **_** (underscore) behind *extr*, instead of a **.** (dot).
3. The amount of dependencies for *BactMAP* grew. If it is not possible to immediately install *ggtree* during installation of *BactMAP*, manually install it via *BiocManager*. I'm working on a solution to make this package not mandatory.
4. Find a full manual, including tutorials, on https://github.com/vrrenske/BactMAP/wiki
5. Please report any issues on https://github.com/vrrenske/BactMAP/issues.

