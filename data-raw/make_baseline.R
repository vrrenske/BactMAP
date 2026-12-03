# Records the reference output of every regression scenario.
# Run from the package root:  Rscript data-raw/make_baseline.R [regex]
# With a regex, only the matching scenarios are recorded.
#
# The baseline in tests/testthat/_baseline/ was recorded with the original code
# (commit c7992cb, before the dependency update), by running this script with
# the current tests/ folder in a checkout of that commit. Only re-run this after
# an intentional change in results, and review the diff.
#
# Exceptions: one_per_cell and create_plot_list failed with the original code
# under current dplyr/ggplot2, so their baseline was recorded after the fix.
# extr_oufti was re-recorded after removing the filter that left out the
# shortest 2% of the cells (one cell of the fixture).
# The MicrobeJ fixtures were corrected to micron (as MicrobeJ exports them; they
# held pixels), after which extr_microbej, extr_microbej_contours_only,
# create_plot_list, plot_overlay and plot_tracks were re-recorded. The results
# equal the old ones divided by the pixel size, except max.width/maxwum, which
# the old code did not rescale with the contours (a bug).

pkgload::load_all(".", quiet = TRUE)
source(file.path("tests", "testthat", "helper-scenarios.R"))

args <- commandArgs(trailingOnly = TRUE)
todo <- names(scenarios)
if (length(args)) todo <- grep(args[1], todo, value = TRUE)

dir.create(baseline_dir(), showWarnings = FALSE)
status <- character()
for (nm in todo) {
  res <- tryCatch(run_scenario(nm), error = function(e) e)
  if (inherits(res, "error")) {
    status[nm] <- paste("ERROR:", conditionMessage(res))
  } else {
    saveRDS(res, file.path(baseline_dir(), paste0(nm, ".rds")), version = 3)
    status[nm] <- "ok"
  }
}
print(data.frame(scenario = names(status), status = unname(status)), right = FALSE)
