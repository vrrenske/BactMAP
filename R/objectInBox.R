##ObjectInBox

#'@importFrom rlang .data
#'@export

objectInBox <- function(objectdata, meshdata, mag = "No_PixelCorrection"){
  meshdata <- legacy_mesh(meshdata)
  if(!all(c("ob_x", "ob_y") %in% colnames(objectdata))){
    if("ob_out_x" %in% colnames(objectdata)){
      cli::cli_abort(c("{.arg objectdata} is already linked to cells (it has {.field ob_out_x}/{.field ob_out_y}).",
                       i = "{.fn objectInBox} needs the object outlines as imported, with {.field ob_x}/{.field ob_y}."))
    }
    cli::cli_abort("{.arg objectdata} needs the columns {.field ob_x} and {.field ob_y} (the object outlines).")
  }
  pixel2um <- unlist(get(magnificationList, envir=magEnv)[mag])
  message("Matching Object with Cell..")

  object_rel <- spotsInBox(objectdata, meshdata, Xs="ob_x", Ys="ob_y")$spots_relative

  object_rel <- object_rel %>%
    dplyr::rename(ob_x = "x",
                  ob_y = "y") %>%
    dplyr::right_join(objectdata) %>%
    dplyr::mutate(obID = as.character(.data$obID)) %>%
    dplyr::group_by(.data$obID) %>%
    dplyr::mutate(pip=sum(.data$pip, na.rm=T)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(.data$pip)) %>%
    dplyr::filter(.data$pip>0) %>%
    dplyr::group_by(.data$obID) %>%
    dplyr::mutate(max.length = mean(.data$max.length, na.rm=T),
                  max.width = mean(.data$max.width, na.rm=T),
                  cell = mean(.data$cell, na.rm=T)
                  ) %>%
    dplyr::ungroup() %>%
    dplyr::select(-dplyr::all_of(c("l", "d"))) %>%
    dplyr::group_by(.data$cell) %>%
    dplyr::mutate(obnum = dplyr::dense_rank(.data$obID)) %>%
    dplyr::ungroup()

  message("Marking the Object centrepoints..")
  OM <- suppressWarnings(centrefun(object_rel))
  message("Putting the objects in the correct orientation..")
  OM <- suppressWarnings(midobject(meshdata, OM, pixel2um))
  OM <- OM %>% dplyr::left_join(objectdata)
  message("Done.")
  return(OM)
}
