## Small internal utilities that replace plyr, reshape2, pbapply and the
## interactive install prompts.

# Ask to install missing optional packages (interactive) or fail with a clear
# message (scripts). Replaces the readline() install prompts.
need_pkgs <- function(pkgs, reason = NULL) {
  rlang::check_installed(pkgs, reason = reason)
}

# Same as plyr::rbind.fill(): row-bind data frames, filling missing columns
# with NA. Arguments may be data frames or NULL.
rbind_fill <- function(...) {
  dfs <- list(...)
  if (length(dfs) == 1L && is.list(dfs[[1]]) && !is.data.frame(dfs[[1]])) dfs <- dfs[[1]]
  dfs <- Filter(function(d) !is.null(d) && length(d) > 0, dfs)
  if (length(dfs) == 0L) return(NULL)
  cols <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(d) {
    for (n in setdiff(cols, names(d))) d[[n]] <- rep(NA, nrow(d))
    d[cols]
  })
  out <- do.call(rbind, dfs)
  rownames(out) <- NULL
  out
}

# Same as reshape2::melt() on a data frame with explicit measure columns: one
# block of rows per measure column; `variable` is a factor of the measure names.
melt_cols <- function(df, measure, value.name = "value", variable.name = "variable") {
  ids <- setdiff(names(df), measure)
  out <- do.call(rbind, lapply(measure, function(m) {
    d <- df[ids]
    d[[variable.name]] <- m
    d[[value.name]] <- df[[m]]
    d
  }))
  out[[variable.name]] <- factor(out[[variable.name]], levels = measure)
  rownames(out) <- NULL
  out
}

# lapply() with a cli progress bar (shown only for longer runs).
lapply_progress <- function(X, FUN, ..., label = NULL) {
  lapply(cli::cli_progress_along(X, name = label), function(i) FUN(X[[i]], ...))
}
