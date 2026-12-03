##8-11-2017

##Renske van Raaphorst

##Extracting Morphometrics Data


##########################################################


##Dependencies: R.matlab (Suggests)


extr_Morphometrics_cellList <- function(morphpath){
  need_pkgs("R.matlab", "to read Morphometrics .mat files")
  morphdata <- read_mat(morphpath)
  framenum <- 2*(1:(length(morphdata$frame)/2))
  cellList <- lapply(framenum, function(u){
    cellListf <- data.frame(t(data.frame(morphdata$frame[u])))
    if(nrow(cellListf)==0) return(NULL)
    cellListf$frame <- u/2
    cellListf
  })
  cellList <- do.call(rbind, cellList)

  cellList <- cellList[cellList$area>24,]
  return(cellList)
}


spotrExtractMorphMESH <- function(cellList){

  if("length"%in%colnames(cellList)!=T){
      MESH <- do.call('rbind', lapply(c(1:nrow(cellList)), function(x) extrMorphCell(cellList[x,], l=FALSE) ))
      # length = long side of the minimal bounding box of the contour (the straight distance
      # between Morphometrics' pole points is unreliable, especially for round cells)
      key <- cell_key(MESH$frame, MESH$cell)
      box <- group_boxes(MESH$X, MESH$Y, key)
      MESH$max.length <- pmax(box$width, box$height)[group_index(key)]
  }else{MESH <- do.call('rbind', lapply(c(1:nrow(cellList)), function(x) extrMorphCell(cellList[x,], l=TRUE)))}
  return(MESH)

}

extrMorphCell <- function(cell, l = TRUE){
  meshcell <- data.frame(cell$Xcont, cell$Ycont, cell$cellID, cell$area, cell$pole1, cell$pole2, cell$frame)

  #meshcell <- data.frame(cell$Xcont[1], cell$Ycont[1], cell$cellID[1], cell$area[1],
                     #    cell$pole1[1], cell$pole2[1], cell$frame[1])
  colnames(meshcell) <- c("X", "Y", "cell", "area", "pole1", "pole2", "frame")
  if(l==TRUE){
    meshcell$max.length <- cell$length
    meshcell$max.width <- cell$width
  }
  meshcell$numpoint <- 1:nrow(meshcell)
  return(meshcell)
}



#' @export
extr_Morphometrics <- function(morphpath, mag, turncells = TRUE, cellList=FALSE){
  C <- extr_Morphometrics_cellList(morphpath)
  needed <- c("Xcont", "Ycont", "pole1", "pole2")
  if (!all(needed %in% colnames(C))) {
    cli::cli_abort(c("{.file {basename(morphpath)}} has no fitted cell contours (fields {.field {setdiff(needed, colnames(C))}} are missing).",
                     i = "Only the perimeters ({.field Xperim}/{.field Yperim}) are saved. Newer Morphometrics versions add the contour fit and poles; re-run the segmentation with one of those."))
  }
  M <- spotrExtractMorphMESH(C)
  listM <- list()
  if(cellList==TRUE){
    listM$cellList <- C
  }
  if(turncells==TRUE){
    listM$mesh <- meshTurn(M)
  }
  if(turncells==FALSE){
    listM$mesh <- M
  }

  if(!missing(mag)){
    if(is.numeric(unlist(get(magnificationList,envir=magEnv)[mag]))==FALSE){
      stop("Magnification conversion factor not recognized. Please use addPixels2um('pixelName', pixelsize) to add your conversion factor")
    }
    if(turncells==TRUE){
      listM$mesh$Xrot_micron <- listM$mesh$X_rot * unlist(get(magnificationList, envir=magEnv)[mag])
      listM$mesh$Yrot_micron <- listM$mesh$Y_rot * unlist(get(magnificationList, envir=magEnv)[mag])
      listM$mesh$maxwum <- listM$mesh$max.width * unlist(get(magnificationList, envir=magEnv)[mag])
    }
    listM$mesh$max_um <- listM$mesh$max.length * unlist(get(magnificationList, envir=magEnv)[mag])
    listM$mesh$area_um <- listM$mesh$area *  unlist(get(magnificationList, envir=magEnv)[mag])^2
    listM$pixel2um <- unlist(get(magnificationList, envir=magEnv)[mag])
  }
  listM$mesh$num <- listM$mesh$numpoint
  listM$mesh$numpoint <- NULL
  return(finish_import(listM, "Morphometrics"))
}

