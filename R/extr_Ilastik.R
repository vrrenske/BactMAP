##8.25.2020
##Ilastik import of masks & information


#'@export
#'@title Function to take Ilastik cell information and cell masks
#'@description To be able to use this function, you need one directory with the Object Predictions (saved as TIFF) and Object Tables (saved as CSV).
#'Save them with the names the software gives them ("*_Object Predictions.TIFF" and "_table.csv").
#'
getFilesIlastik <- function(directory, name_classes = NULL, smoothing = TRUE, mag = "No_PixelCorrection"){
  need_pkgs(c("terra", "deldir", if (smoothing) "smoothr"), "to import Ilastik masks")

  #get the directory if missing.
  if(missing(directory)){
    directory <- getwd()
  }

  # each "<name>_Object Predictions.tif(f)" (a single image or a stack) goes with "<name>_table.csv"
  mask_pattern <- "_Object Predictions\\.tiff?$"
  masks <- list.files(directory, pattern = mask_pattern, ignore.case = TRUE)
  if (length(masks) == 0) {
    cli::cli_abort(c("No Ilastik object predictions found in {.path {directory}}.",
                     i = "Export them as TIFF with the default name ({.file <name>_Object Predictions.tiff})."))
  }
  table_files <- sub(mask_pattern, "_table.csv", masks, ignore.case = TRUE)
  no_table <- !file.exists(file.path(directory, table_files))
  if (any(no_table)) {
    cli::cli_abort("No object table {.file {table_files[no_table]}} found for {.file {masks[no_table]}}.")
  }

  tables <- list()
  pols <- list()
  offset <- 0L
  for (i in seq_along(masks)) {
    tab <- utils::read.csv(file.path(directory, table_files[i]), check.names = FALSE)
    # the class names in Ilastik's order, from the "Probability of <class>" columns
    classes <- sub("^Probability of ", "", grep("^Probability of ", names(tab), value = TRUE))
    if (length(classes) == 0) classes <- sort(unique(tab[["Predicted Class"]]))
    names(tab) <- make.names(names(tab))
    tab$User.Label <- NULL
    if (!is.null(name_classes) && !all(tab$Predicted.Class %in% name_classes)) {
      if (length(name_classes) != length(classes)) {
        cli::cli_abort(c("{.arg name_classes} has {length(name_classes)} name{?s}, but {.file {table_files[i]}} has {length(classes)} class{?es}: {.val {classes}}."))
      }
      tab$Predicted.Class <- name_classes[match(tab$Predicted.Class, classes)]
    }
    # frames are numbered over all files: the pages of the first stack, then the next, ...
    r <- suppressWarnings(terra::rast(file.path(directory, masks[i]))) # no georeference: pixel coordinates
    tab$frame <- offset + (if ("timestep" %in% names(tab)) tab$timestep else 0L) + 1L
    tables[[i]] <- tab
    for (k in seq_len(terra::nlyr(r))) {
      p <- r[[k]]
      p[p <= 0] <- NA
      pol <- terra::as.polygons(p, dissolve = TRUE)
      if (smoothing && nrow(pol) > 0) pol <- suppressWarnings(smoothr::smooth(pol, method = "ksmooth", smoothness = 4, n = 2))
      pols[[length(pols) + 1]] <- list(frame = offset + k, pol = pol, height = terra::nrow(r))
    }
    offset <- offset + terra::nlyr(r)
  }
  #change column names to standard bactmap names
  tables <- tables %>% dplyr::bind_rows() %>%
    dplyr::rename(cell = "object_id",
                  Xmid = "Center.of.the.object_0",
                  Ymid = "Center.of.the.object_1",
                  area = "Size.in.pixels",
                  class = "Predicted.Class")

  # one data frame with the outline points of every separate patch in the masks: X, Y, frame and
  # patch number. The mask values are not used: what they mean differs between Ilastik exports.
  # Raster y runs up from the bottom; image y runs down, so flip it.
  eachpol <- lapply(pols, function(p) {
    if (nrow(p$pol) == 0) return(NULL)
    rings <- unlist(lapply(seq_len(nrow(p$pol)), function(n) class_rings(p$pol, n)), recursive = FALSE)
    lapply(seq_along(rings), function(x) data.frame(X = rings[[x]][, "x"],
                                                   Y = p$height - rings[[x]][, "y"],
                                                   frame = p$frame,
                                                   cellIDpol = x))
  }) %>% unlist(recursive = FALSE) %>% dplyr::bind_rows()

  # link each outline to the object in the table whose centre lies inside it; the class comes from
  # the table. Outlines without an object are fragments Ilastik left out (e.g. by its size filter);
  # outlines with more than one object are skipped because they cannot be split.
  rings <- split(eachpol, group_index(paste(eachpol$frame, eachpol$cellIDpol, sep = "\r")))
  by_frame <- split(tables[c("frame", "class", "cell", "Xmid", "Ymid")], tables$frame)
  av <- lapply(rings, function(rg) {
    t <- by_frame[[as.character(rg$frame[1])]]
    if (is.null(t)) return(NULL)
    t <- t[t$Xmid >= min(rg$X) & t$Xmid <= max(rg$X) & t$Ymid >= min(rg$Y) & t$Ymid <= max(rg$Y), , drop = FALSE]
    if (nrow(t) == 0) return(NULL)
    inside <- point_in_polygon(t$Xmid, t$Ymid, rg$X, rg$Y) > 0
    if (sum(inside) != 1) return(NULL)
    data.frame(frame = rg$frame[1], cellIDpol = rg$cellIDpol[1], class = t$class[inside], cell = t$cell[inside])
  }) %>% dplyr::bind_rows()
  n_lost <- nrow(tables) - nrow(av)
  if (n_lost > 0) cli::cli_inform("{n_lost} of {nrow(tables)} object{?s} in the table{?s} had no outline of their own in the mask{?s} and {?was/were} left out.")

  #add cell identifier to original X/Y coordinate set
  eachpol <- eachpol %>%
    dplyr::inner_join(av, by = c("frame", "cellIDpol")) %>%
    dplyr::left_join(tables, by = c("frame", "class", "cell")) %>%
    dplyr::mutate(cellID = paste(.data$frame, .data$cell, .data$class, sep="_")) %>%
    dplyr::select(-"cellIDpol")


  #add length and width of the minimal bounding box. note: bbox-dimensions, to properly discern length and width a medial axis / real mesh calculation would be much better!!
  box <- group_boxes(eachpol$X, eachpol$Y, eachpol$cellID)
  MESH <- data.frame("cellID" = unique(eachpol$cellID),
                     "max.length" = pmax(box$width, box$height),
                     "max.width" = pmin(box$width, box$height)) %>%
    dplyr::right_join(eachpol, by = "cellID") %>%
    dplyr::arrange(.data$max.length) %>%
    dplyr::mutate(num = dplyr::row_number()) %>% meshTurn()

  midLine <- lapply(split(MESH, group_index(MESH$cellID)), make_Axis) %>% dplyr::bind_rows()

  MESH <- MESH %>% dplyr::select(-"max.length") %>%
    dplyr::left_join(dplyr::distinct(midLine[,c("cell","frame", "class", "max.length")]), by = c("cell", "frame", "class"))
  outlist <- list()
  outlist$mesh <- MESH
  outlist$midLines <- midLine

  outlist$mesh$Xrot_micron <- outlist$mesh$X_rot * unlist(get(magnificationList, envir=magEnv)[mag])
  outlist$mesh$Yrot_micron <- outlist$mesh$Y_rot * unlist(get(magnificationList, envir=magEnv)[mag])
  outlist$mesh$max_um <- outlist$mesh$max.length * unlist(get(magnificationList, envir=magEnv)[mag])
  outlist$mesh$maxwum <- outlist$mesh$max.width * unlist(get(magnificationList, envir=magEnv)[mag])
  outlist$mesh$area_um <- outlist$mesh$area * unlist(get(magnificationList, envir=magEnv)[mag])^2

  return(finish_import(outlist, "Ilastik"))

}

# Outer rings (matrices with columns x, y) of every separate polygon of class
# number `n` in a SpatVector with one feature per class value. Holes are skipped.
class_rings <- function(pols, n){
  if(n > nrow(pols)) return(list())
  g <- terra::geom(terra::disagg(pols[n]))
  g <- g[g[, "hole"]==0, , drop=FALSE]
  lapply(split(seq_len(nrow(g)), g[, "geom"]), function(i) g[i, c("x", "y"), drop=FALSE])
}










##make medial-axis line based on voronoi diagram (based on described method used in Microbetracker)
##This will work the best when the cells are already turned based on their minimal bounding box! So use this only later in the process.

#needs package 'deldir'


make_Axis <- function(oneCell){

  ##get coordinates of voronoi using the deldir function
  # deldir fails on some degenerate (e.g. duplicated or collinear) outlines: no inner vertices then
  pts <- unique(data.frame(x = round(oneCell$X_rot, 6), y = round(oneCell$Y_rot, 6)))
  vD <- tryCatch({
    utils::capture.output(d <- suppressMessages(suppressWarnings(deldir::deldir(pts$x, pts$y)))) # deldir prints its Fortran warnings
    d$dirsgs
  },
                 error = function(e) data.frame(x1 = numeric(0), y1 = numeric(0), bp2 = logical(0)))
  ##take only the vertices that are not on the edge of the diagram (in practice, the ones inside the cell)
  vD <- vD[vD$bp2==TRUE,] %>%
    dplyr::select("x1", "y1") %>%
    dplyr::distinct() %>%
    dplyr::filter(.data$x1>stats::quantile(.data$x1, c(0.25))) %>%
    dplyr::filter(.data$x1<stats::quantile(.data$x1, c(0.75)))

  xs <- seq(min(oneCell$X_rot), max(oneCell$X_rot), by = 0.4)
  # small objects have too few inner vertices for a spline: use the straight long axis
  straight <- list(x = xs, y = rep(0, length(xs)))
  axis <- if (length(unique(vD$x1)) >= 4) {
    tryCatch(stats::predict(stats::smooth.spline(vD$x1, vD$y1), xs), error = function(e) straight)
  } else straight
  vDp <- data.frame(axis) %>%
    dplyr::mutate(cell=unique(oneCell$cell),
                  frame= unique(oneCell$frame),
                  class=unique(oneCell$class),
                  dist = sqrt((.data$x-dplyr::lead(.data$x))^2+(.data$y-dplyr::lead(.data$y))^2),
                  max.length=sum(.data$dist, na.rm=T))
  return(vDp)

}
