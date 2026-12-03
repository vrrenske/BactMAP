## News

### Version 0.2.0.9000 (development)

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

