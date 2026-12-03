####transformation of OUFTI into shape which works for MT#################

##################source file cellList####################################

sprOuftipickfile <- function(cellListfile){
#pick a file
  if(missing(cellListfile)){
  cellListfile = file.choose()
  }
  cellList <- utils::read.delim(cellListfile, header=FALSE)
  #listname=basename(cellListfile)
#find line where the relevant meshdata starts
  startnum <- which((substring(as.character(cellList$V1), 1, 5) == "frame"))
#get column names
  listcols <- as.character(cellList[startnum,])
#to get rid of the ";" in the end of the line and just in case of all of them..
  listcols <- gsub(";", "", listcols)
  listcols <- strsplit(listcols, ",", fixed=T)
#remove annoying bug of missing ", " in end when there is an object.
#if(U=="n"){
  #listcols <- listcols[[1]][-13]
#}else(
  listcols <- listcols[[1]]
#)

  cellList <- cellList[(startnum+1):nrow(cellList),]
  cellList <- data.frame(cellList)
  cellList <- suppressWarnings(data.frame(do.call("rbind", strsplit(as.character(cellList$cellList), ",", fixed=T))))
  colnames(cellList) <- listcols
#remove annoying bug of missing ", " in end when there is an object.
#needed with old version of OUFTI
  if("#1"%in%cellList$cellId){
    cellList$cellId[(as.character(cellList$cellId))==as.character(cellList$frameNumber)] <- NA
    cellList$cellId <- as.numeric(cellList$cellId)
    cellList$cellId[is.na(cellList$cellId)] <- cellList$objects[is.na(cellList$cellId)]
    cellList$objects[grepl(" ", cellList$objects)==FALSE] <- NA
  }
#get rid of hashtag.
  cellList$frameNumber <- cellList$frameNumber
  cellList$frameNumber <- gsub("#", "", cellList$frameNumber)
  cellList$frameNumber <- as.numeric(cellList$frameNumber)
  cellList <- cellList[cellList$cellId>0,]
  return(cellList)
  }

#######function to extract and reshape meshes out of .csv file; name .csv file = cellList

sprOuftimesh <- function(cellList){

  mesh <- cellList[c("frameNumber", "cellId", "length", "mesh")]
  mesh$frame <- mesh$frameNumber
  mesh$cell <- as.numeric(mesh$cellId)
  mesh$max.length <- as.numeric(mesh$length)
  mesh <- mesh[!is.na(mesh$max.length), , drop = FALSE]
  # one mesh string per cell: four ';'-separated coordinate vectors x0, y0, x1, y1
  cells <- lapply(seq_len(nrow(mesh)), function(n){
    cord <- strsplit(as.character(mesh$mesh[n]), ';', fixed=TRUE)[[1]]
    cord <- sub("^ ", "", cord)
    dat <- data.frame(t(do.call('rbind', strsplit(cord, ' ', fixed=TRUE))))
    colnames(dat) <- c("x0", "y0", "x1", "y1")
    dat$num <- 0:(nrow(dat)-1)
    dat$x0 <- as.numeric(dat$x0)
    dat$y0 <- as.numeric(dat$y0)
    dat$x1 <- as.numeric(dat$x1)
    dat$y1 <- as.numeric(dat$y1)
    dat$max.width <- max(sqrt((dat$x0 - dat$x1)^2 + (dat$y0 - dat$y1)^2))
    dat$frame <- mesh$frame[n]
    dat$cell <- mesh$cell[n]
    dat$max.length <- mesh$max.length[n]
    dat$length <- dat$max.length/max(dat$num)*dat$num
    dat
  })
  MESH <- do.call(rbind, rev(cells))
  minPointTwo <- stats::quantile(MESH$max.length, probs=seq(0, 0.02, 0.02))[[2]]
  return(MESH[MESH$max.length>minPointTwo,])
}


######################getting the meshfile "M"########################################################
sprOuftiM <- function(cellList, MESH){
  M <- cellList[c("frameNumber", "cellId", "ancestors", "descendants", "length", "area")]
  M$frame <- as.numeric(as.character(M$frameNumber))
  M$cell <- as.numeric(as.character(M$cellId))
  M$frameNumber <- NULL
  M$cellId <- NULL
  M$length <- as.numeric(as.character(M$length))
  M$area <- as.numeric(as.character(M$area))
  M <- merge(M, MESH[c("frame", "cell", "max.width")], all=T)
  M <- M[M$max.width>1&!is.na(M$frame),]
}



######################spot file  ######################################################
sprOuftispot <- function(cellList){
  REP <- cellList[c("frameNumber", "cellId", "spots")]
  REP$frame <- as.numeric(REP$frameNumber)
  REP$cell <- as.numeric(REP$cellId)
  REP <- REP[!is.na(REP$cell),]
  REP$frameNumber <- NULL
  REP$cellId <- NULL
  # spot string per cell: five ';'-separated vectors l, d, x, y, positions
  spots <- lapply(which(REP$spots != " "), function(n){
    sp <- strsplit(REP$spots[n], ';', fixed=TRUE)[[1]][1:5]
    sp <- gsub("-", " -", sp)
    sp <- ifelse(substring(sp, 1, 1)==" ", substring(sp, 2), sp)
    dat3 <- data.frame(t(do.call('rbind', strsplit(sp, " ", fixed=TRUE))))
    colnames(dat3) <- c("l", "d", "x", "y", "positions")
    dat3$frame <- REP$frame[n]
    dat3$cell <- REP$cell[n]
    dat3
  })
  repN <- do.call(rbind, spots)
  repN$l <- as.numeric(as.character(repN$l))
  repN$d <- as.numeric(as.character(repN$d))
  repN$x <- as.numeric(as.character(repN$x))
  repN$y <- as.numeric(as.character(repN$y))
  return(repN)
}



#
extr_OuftiCSV <- function(dataloc){
  if(missing(dataloc)){
    dataloc <- file.choose()
  }
  C <- sprOuftipickfile(dataloc)
  MESH <- sprOuftimesh(C)
  outlist <- list()
  outlist$cellList <- C
  outlist$mesh <- MESH
  if(length(unique(C$spots))>1){
    message("found spot data. saving as 'spotframe'.")
    SPOTS <- sprOuftispot(C)
    outlist$spotframe <- SPOTS
  }
  if(length(unique(C$objects))>1){
    message("found object data. saving as 'objectframe'.")
    OBJ <- suppressWarnings(sprOuftiobject2(C))
    outlist$objectframe <- OBJ
  }
  return(outlist)
}


sprOuftiobject2 <- function(cellList){
  OBJ <- cellList[c("frameNumber", "cellId", "objects")] %>%
    dplyr::transmute(frame = as.numeric(as.character(.data$frameNumber)),
                     cell = as.numeric(as.character(.data$cellId)),
                     objects = as.character(.data$objects)) %>%
    dplyr::filter(!is.na(.data$cell),
                  !is.na(.data$objects),
                  .data$objects != " ")

  OBJ <- lapply(c(1:nrow(OBJ)), function(x) perRowObject(OBJ[x,])) %>%
    dplyr::bind_rows()
  return(OBJ)
}


perRowObject <- function(obRow){
  dat3 <- data.frame(t(do.call('rbind', strsplit((obRow$objects), ';', fixed=TRUE))))
  colnames(dat3) <- "ob"
  dat3$cnt <- 1:nrow(dat3)
  dat3 <- dat3 %>%
    dplyr::filter(.data$ob != " ") %>%
    dplyr::mutate(ob = as.character(.data$ob))
  dat3 <- data.frame(t(do.call('rbind', strsplit((dat3$ob), " ", fixed=TRUE))))
  numobjects <- c(1:(ncol(dat3)/5))
  selectobj <- (numobjects*5)-4
  selectobj <- append(selectobj, selectobj+1)
  selectobj <- selectobj[order(selectobj)]
  dat3 <- dat3[,selectobj]
  colnames(dat3) <- rep(c("ob_x", "ob_y"), (ncol(dat3)/2))
  datfull <- lapply(numobjects, function(x) perObject(x, dat3)) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(frame = obRow$frame,
                  cell = obRow$cell,
                  obID = paste(.data$frame, .data$cell, .data$obnum, sep="_"))
  return(datfull)

}


perObject <- function(i, dat3){
  datpart <- dat3[,(2*i-1):(2*i)] %>%
    dplyr::distinct() %>%
    dplyr::mutate(ob_x = as.numeric(.data$ob_x),
                  ob_y = as.numeric(.data$ob_y)) %>%
    dplyr::filter(!is.na(.data$ob_x)) %>%
    dplyr::filter(!is.na(.data$ob_y)) %>%
    dplyr::mutate(obnum = i,
                  obpath = dplyr::row_number())
  bbox <- min_bbox(datpart$ob_x, datpart$ob_y)
  datpart <- datpart %>%
    dplyr::mutate(obwidth = min(c(bbox$height, bbox$width)),
           oblength = max(c(bbox$height, bbox$width)),
           obarea = polygon_area(datpart$ob_x, datpart$ob_y))
  return(datpart)
}



