##7/19/2017

##import functions when importing right from Matlab file.

##Renske van Raaphorst

##part of shinyspots package

############################################################

############################################################

##extract cellList as a data frame with lists of data for the mesh, spots, etc.
extr_OuftiCellList <- function(matfile){
  need_pkgs("R.matlab", "to read Oufti .mat files")
  matlist <- read_mat(matfile, "Export the data from Oufti as .csv instead and give that file to {.fn extr_Oufti}.")
  if (is.null(matlist$cellList)) stop("No 'cellList' found in ", matfile, ". Is this an Oufti or MicrobeTracker file?")
  if (is_oufti_celllist(matlist$cellList)) {
    # Oufti: struct with fields meshData (cells per frame) and cellId
    matcellList <- matlist$cellList[[1]]
    matcelnums <- matlist$cellList[[2]]
  } else {
    # MicrobeTracker: one list of cells per frame; the cell number is the position
    matcellList <- matlist$cellList
    matcelnums <- NULL
  }
  cellList <- list()
  for(n in 1:length(matcellList)){
    cellListN <- list()
    if(length(matcellList[[n]][[1]])!=0){
      for(y in 1:length(matcellList[[n]][[1]])){
        if (length(matcellList[[n]][[1]][[y]]) == 0 || length(matcellList[[n]][[1]][[y]][[1]]) == 0) next # removed cell
        cell <- if (is.null(matcelnums)) y else matcelnums[[n]][[1]][[y]]
        celldatas <- as.data.frame(matcellList[[n]][[1]][[y]][[1]])
        celldatas <- as.data.frame(t(celldatas))
        celldatas$cell <- cell
        celldatas$frame <- n
        cellListN[[y]] <- celldatas
      }

    }
    cellList[[n]] <- rbind_fill(cellListN)
  }
  cellList <- rbind_fill(cellList)
  return(cellList)
}

# Oufti saves cellList as a struct with fields meshData and cellId;
# MicrobeTracker as a cell array with one element per frame.
is_oufti_celllist <- function(cl) {
  fields <- dimnames(cl)[[1]]
  if (!is.null(fields)) return("meshData" %in% fields)
  # no field names: in Oufti the second element holds numeric cell IDs
  length(cl) == 2 && length(cl[[2]]) > 0 && length(cl[[2]][[1]]) > 0 && is.numeric(cl[[2]][[1]][[1]])
}

#make seperate data frame of the mesh - combined with parts of the meshturn function
extr_OuftiMat <- function(cellList){
  cells <- lapply(seq_len(nrow(cellList)), function(n){
    meshline <- as.data.frame(cellList$mesh[n])
    if(nrow(meshline)<=1) return(NULL)
    colnames(meshline) <- c("x0", "y0", "x1", "y1")
    meshline$cell <- cellList$cell[n]
    meshline$frame <- cellList$frame[n]
    meshline$num <- 0:(nrow(meshline)-1)
    xdist <- meshline$x0 - meshline$x1
    ydist <- meshline$y0 - meshline$y1
    meshline$max.width <- max(sqrt(xdist^2 + ydist^2))
    # step along the length axis between consecutive mesh lines
    z <- nrow(meshline)
    xdistL0 <- diff(meshline$x0)
    ydistL0 <- diff(meshline$y0)
    distL0 <- sqrt(xdistL0^2 + ydistL0^2)
    angL0 <- atan(ydistL0/xdistL0)
    angd <- atan(ydist[-1]/xdist[-1])
    steplength <- c(0, sin(pi-abs(angL0)-abs(angd))*distL0)
    # last step: towards the pole
    angK <- atan(xdist[z-1]/ydist[z-1])
    steplength[z] <- sin((pi/2)-abs(angL0[z-1]-abs(angK)))*distL0[z-1]
    meshline$length <- cumsum(steplength)
    meshline$steplength <- steplength
    meshline$max.length <- sum(steplength)
    meshline
  })
  MESH <- do.call(rbind, cells)
  return(MESH)
}

extr_OuftiSpots <- function(cellList){
  spots <- cellList$spots
  spottotal <- lapply(seq_along(spots), function(n){
    l <- spots[[n]][1]
    d <- spots[[n]][2]
    x <- spots[[n]][3]
    y <- spots[[n]][4]
    position <- spots[[n]][5]
    adj_Rsquared <- spots[[n]][6]
    CI_xy <- spots[[n]][7]
    spotframe <- data.frame("l"=t(l[[1]]), "d"=t(d[[1]]), "x"=t(x[[1]]), "y"=t(y[[1]]), "position" = t(position[[1]]), "adj_Rsquared" = t(adj_Rsquared[[1]]), "CI_xy" =paste(CI_xy[[1]]))
    if(nrow(spotframe)==0) return(NULL)
    spotframe$frame <- cellList$frame[n]
    spotframe$cell <- cellList$cell[n]
    spotframe
  })
  return(do.call(rbind, spottotal))
}

#' @export
extr_Oufti <- function(matfile, mag="No_PixelCorrection", phylo=FALSE, cellList=FALSE){
  CSV <- FALSE
  ##if CSV input; take cellList, matlab file & object file from there
  if(substr(matfile, nchar(matfile)-3, nchar(matfile))==".csv"|substr(matfile, nchar(matfile)-3, nchar(matfile))==".txt"){
    CSV <- TRUE
    message("Taking oufti information from .csv")
    outlist <- extr_OuftiCSV(matfile)
    Mesh <- outlist$mesh
    cellList1 <- outlist$cellList
    if("objectframe"%in%names(outlist)){
      OBJ <- outlist$objectframe
    }
  }
  ##original matlab file
  else{
    outlist <- list()
    message("Extracting original data from the matlab file... This step may take a while.")
    cellList1 <- extr_OuftiCellList(matfile)
    message("Finished extracting.")
    outlist$cellList <- cellList1
    message("Taking the x/y coordinates of the mesh outlines of each cell... This step may also take a while.")
    Mesh <- extr_OuftiMat(cellList1)
    message("Converting mesh file into standard BactMAP format...")
  }
  ##turn meshes to one x/y column
  if("signal1"%in%colnames(outlist$cellList)){
    if(length(unique(outlist$cellList$signal1))>1){
      outlist$cellList$mean.signal <- unlist(lapply(outlist$cellList$signal1, function(x) mean(x)))
      outlist$cellList$sd.signal <- unlist(lapply(outlist$cellList$signal1, function(x) stats::sd(x)))
    }
  }
  Mesh <- spotrXYMESH(Mesh)
  Mesh <- meshTurn(Mesh)
  ##pixel --> um
  outlist$pixel2um <- unlist(get(magnificationList, envir=magEnv)[mag])
  Mesh$max_um <- Mesh$max.length*outlist$pixel2um
  Mesh$maxwum <- Mesh$max.width*outlist$pixel2um
  Mesh$Xrot_micron <- Mesh$X_rot*outlist$pixel2um
  Mesh$Yrot_micron <- Mesh$Y_rot*outlist$pixel2um
  if("signal1"%in%colnames(outlist$cellList)){
    if(length(unique(outlist$cellList$signal1))>1){
      Mesh <- merge(Mesh, outlist$cellList[,c("cell", "frame", "mean.signal", "sd.signal")])
      meansignalList <- unique(Mesh[,c("cell", "frame", "max.width", "maxwum", "max.length", "max_um", "mean.signal", "sd.signal")])
      outlist$meansignalList <- meansignalList
    }
  }
  outlist$mesh <- Mesh
  if("objectframe"%in%names(outlist)){
    OM <- suppressWarnings(centrefun(OBJ))
    OM <- suppressWarnings(midobject(Mesh, OM, outlist$pixel2um))
    OM <- OM %>%
      dplyr::left_join(outlist$objectframe) %>%
      dplyr::mutate(obarea_um = .data$obarea * (outlist$pixel2um)^2,
                    oblength_um = .data$oblength * outlist$pixel2um,
                    obwidth_um = .data$obwidth * outlist$pixel2um)
    outlist$object_relative <- OM
  }
  ##then take the spots

  if(length(unique(cellList1$spots))>1){
    if(CSV==FALSE){
      message("Taking the spot coordinates and information per cell...")
      spotframe <- extr_OuftiSpots(cellList1)
      outlist$spotframe <- spotframe
    }
    message("Adding cell dimensions (length/width) to spot information...")
    if(missing(mag)){
      mag <- "No_PixelCorrection"
    }
    spot_mesh <- mergeframes(outlist$spotframe, Mesh, mag, ouf=TRUE)

    ##here are the spots put relative to mesh length/width
    outlist$spots_relative <- spot_mesh[!is.na(spot_mesh$cell),]
  }

  ##optional (default = OFF) add genealogy information as phylo objects.
  if(phylo == TRUE){
    if(length(cellList1$descendants)>1){
      need_pkgs("ape", "to build cell genealogies")
      message("Getting phylogenies from ancestor/descendants information...")
      cellList1$parent <- as.numeric(lapply(cellList1$ancestors, function(x) utils::tail(as.numeric(x), n=1)))
      cellList1$parent[is.na(cellList1$parent)] <- 0
      cellList1$child1 <- as.numeric(lapply(cellList1$descendants, function(x) as.numeric(x)[1]))
      cellList1$child2 <- as.numeric(lapply(cellList1$descendants, function(x) as.numeric(x)[2]))
      cellList1$death <- unlist(lapply(cellList1$cell, function(x) max(cellList1$frame[cellList1$cell==x])))
      cellList1$birthframe <- as.numeric(as.character(cellList1$birthframe))
      cellList1$edgelength <- cellList1$death-cellList1$birthframe
      cellList1$root <- 0
      CL <- cellList1[cellList1$frame==cellList1$death,]
      phylolist <- getphylolist_SupSeg(CL)
      if(ape::is.rooted.phylo(phylolist$generation_lists)!=T){
        u <-lapply(phylolist$generation_dataframes, function(x) is.data.frame(x))
        phylolist$generation_dataframes <- phylolist$generation_dataframes[c(1:length(u))[u==T]]
        phylolist$generation_lists <- phylolist$generation_lists[c(1:length(u))[u==T]]
      }
      if(length(cellList1$spots)>1){
        message("Saving the relative spot localizations per phylogeny...")
        if(is.data.frame(phylolist$generation_dataframes)==FALSE){
          phlist_allcells <- lapply(phylolist$generation_dataframes, function(x) x[,c("node", "cell", "frame", "parent", "child1", "child2", "death", "birthframe", "edgelength", "root", "nodelabel")])
          MRTlist <- lapply(phlist_allcells, function(x) merge(x, spot_mesh[,c("cell","frame", "max.length", "max.width", "spot", "totalspot", "Lmid", "pole1", "pole2", "Dum")]), all=T)
          phylolist$spot_relative_list <- MRTlist
        }
        if(is.data.frame(phylolist$generation_dataframes)==TRUE){
          ph <- phylolist$generation_dataframes[,c("node", "cell", "frame", "parent", "child1", "child2", "death", "birthframe", "edgelength", "root", "nodelabel")]
          phylolist <- merge(ph, spot_mesh[,,c("cell","frame", "max.length", "max.width", "spot", "totalspot", "Lmid", "pole1", "pole2", "Dum") ], all=T)
        }
      }
      message("Saving cell outlines per phylogeny...")
      if(is.data.frame(phylolist$generation_dataframes)==FALSE){
        Mlist <- lapply(phylolist$generation_dataframes, function(x) merge(x[,c("node", "cell", "frame", "parent", "child1", "child2", "death", "birthframe", "edgelength", "root", "nodelabel")], Mesh))
      }
      if(is.data.frame(phylolist$generation_dataframes)==TRUE){
        Mlist <- merge(phylolist$generation_dataframes[,c("node", "cell", "frame", "parent", "child1", "child2", "death", "birthframe", "edgelength", "root", "nodelabel")], Mesh)
      }
      phylolist$meshdata <- Mlist
      outlist$timelapsedata <- phylolist
    }
    if(length(cellList1$descendants)<1){
      warning("No genealogy information found. Please check your original data file.")
    }
  }
  message("Finished Oufti extraction.")
  if(cellList==FALSE){
    outlist$cellList <-NULL
  }
  return(finish_import(outlist, "Oufti"))
}

