# Compares every regression scenario (helper-scenarios.R) against the output
# recorded in tests/testthat/_baseline/ (see data-raw/make_baseline.R).

for (nm in names(scenarios)) {
  local({
    nm <- nm
    test_that(paste("baseline:", nm), {
      ref_file <- file.path(baseline_dir(), paste0(nm, ".rds"))
      skip_if_not(file.exists(ref_file), "no baseline recorded")
      expect_equal(run_scenario(nm), normalise(readRDS(ref_file)), tolerance = 1e-6)
    })
  })
}
