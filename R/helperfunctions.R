##Renske van Raaphorst
##7/14/2017

##Helperfunctions: functions necessary to make other functions working properly.
##other package dependencies:

#merge data functions

#' @export
#'
#' @title Function to get a dataframe per cell out of your mesh, spots, object or tiff dataset.
#'
#' \code{onePerCell()} returns a dataframe with one table per cell, simplified especially for people who wish
#' to make their own plots (e.g. histograms, etc) based on the summarized cell data. Automatically, it groups
#' the input dataset by unique cell (cell & frame), but it is possible to use this function with other column names.
#'
#' @param inputframe the dataset (in form of a dataframe) to be summarized
#' @param by the grouping value. default = c("cell", "frame")
#' @return the function will return a dataframe (tibble) with the data summarized by the grouping value \code{by}.
#' it will do this by returning the common values per cell (mean intensity, etc), removing values that are useless
#' in one-column context (x/y coordinates of outlines), and calculating the mean, median and standard deviation of
#' numerical values it doesn't recognize. if there are character values with different values per grouped variable,
#' the function will take ONLY THE FIRST VARIABLE.
#'
#' @examples
#' \dontrun{
#' df <- data.frame("cell"= c(rep(1, 5), rep(2,5)), "frame"=rep(1, 10), "channel"="GFP", "intensity"=c(1,3,4,5,6,1,2,7,3,10))
#'
#' onePerCell(df)
#' }
onePerCell <- function(inputframe, by=c("cell","frame")){

  #remove columns with x/y coordinates
  cols <- colnames(inputframe)
  cols <- cols[!cols%in%c("X",
                          "Y",
                          "ob_out_x",
                          "ob_out_y",
                          "num",
                          "obpath",
                          "X_rot",
                          "Y_rot",
                          "Xrot_micron",
                          "Yrot_micron"
  )]

  inputframe <- inputframe %>% dplyr::select(dplyr::all_of(cols))

  inputframe <- inputframe %>% dplyr::group_by(dplyr::across(dplyr::all_of(by)))

  #summarize
  inputframe_num <- inputframe %>%
    dplyr::summarise(dplyr::across(tidyselect::where(is.double),
                                   list(mean = mean, sd = stats::sd)),
                     .groups = "drop")
  inputframe_num <- inputframe_num[,colSums(inputframe_num!=0)>0]

  inputframe_char <- inputframe %>%
    dplyr::mutate(dplyr::across(tidyselect::where(is.factor), as.character)) %>%
    dplyr::summarise(dplyr::across(tidyselect::where(is.character), dplyr::first),
                     .groups = "drop")
  inputframe_out <- dplyr::full_join(inputframe_num, inputframe_char, by = by)

  #check for ambiguous stuff
  chcar <- inputframe_char %>% dplyr::select(tidyselect::where(is.character)) %>% colnames()
  message(paste("Character columns : '", chcar, "' are not used to subset this dataset and instead only the first occuring
                variable of each column per group was kept. To subset by these columns, add them to the input parameter 'by'.",
                collapse = " "))
  return(inputframe_out)
}


#' @export
#'
#'
checkVersionCompatible <- function(oldDataFrame, returnDataFrame=TRUE){
  if("Xrotum"%in%colnames(oldDataFrame)){
    colnames(oldDataFrame)[colnames(oldDataFrame)=="Xrotum"] <- "Xrot_micron"
    colnames(oldDataFrame)[colnames(oldDataFrame)=="Yrotum"] <- "Yrot_micron"
    message("Found old variable names 'Xrotum' and 'Yrotum'.")
    if(returnDataFrame==TRUE){
      message("Changed old variables for new variables 'Xrot_micron' and 'Yrot_micron'")
      return(oldDataFrame)
    }
  }
  if("Xrotum"%in%colnames(oldDataFrame)==F){
    message("No compatibility problems found.")
    if(returnDataFrame==TRUE){
      return(oldDataFrame)
    }
  }
}


##Set the pixel to um conversion
#' @export
addPixels2um <- function(pixelName, pixels2um){

  if(missing(pixels2um)){
    pixels2um <- readline("Give the conversion factor from pixel to um:  ")
  }
  if(missing(pixelName)){
    pixelName <- readline("Give the name of your conversion factor um:  ")
  }

  newp <- c(as.numeric(pixels2um))
  names(newp) <- pixelName
  newML <- append(get(magnificationList, envir=magEnv), newp)
  assign(magnificationList, newML, envir=magEnv)
  print("Currently loaded magnification converters:")
  print(get(magnificationList, envir=magEnv))

}

#' @export
getPixels2um <- function(){
  print("Currently loaded magnification converters:")
  print(get(magnificationList, envir=magEnv))
}


##merge spotfiles with only raw coordinates with mesh file with only raw data. add mesh length/width while on it.
#' @export
spotsInBox <- function(spotdata, meshdata, Xs = "x", Ys = "y", Xm = "X", Ym = "Y", meshInOutput=FALSE){
  meshdata <- legacy_mesh(meshdata)
   #rewrite colnames if not the same as suggested
  if(Xs!="x"){
    colnames(spotdata)[colnames(spotdata)==Xs] <- "x"
  }
  if(Ys!="y"){
    colnames(spotdata)[colnames(spotdata)==Ys] <- "y"
  }
  if(Xm!="X"){
    colnames(meshdata)[colnames(meshdata)==Xm] <- "X"
  }
  if(Ym!="Y"){
    colnames(meshdata)[colnames(meshdata)==Ym] <- "Y"
  }
  if("max_length"%in%colnames(meshdata)){
    meshdata$max.length <- meshdata$max_length
    meshdata$max_length <- NULL
  }

  # cells in order: frames as they appear, cells as they appear within a frame
  key <- cell_key(meshdata$frame, meshdata$cell)
  meshdata <- meshdata[order(group_index(meshdata$frame), group_index(key)), , drop = FALSE]
  key <- cell_key(meshdata$frame, meshdata$cell)
  g <- group_index(key)
  box <- group_boxes(meshdata$X, meshdata$Y, key)

  #take length/width if not already defined
  if(!"max.width"%in%colnames(meshdata)){
    meshdata$max.width <- pmin(box$width, box$height)[g]
  }
  if(!"length"%in%colnames(meshdata)){
    meshdata$max.length <- pmax(box$width, box$height)[g]
  }

  #rotate cells around the centre of their bounding box to lay them flat on the x axis
  angle <- (-box$angle)*pi/180
  rot <- rotate_xy(meshdata$X - box$x_mid[g], meshdata$Y - box$y_mid[g], angle[g])
  meshdata$X_rot <- rot$x
  meshdata$Y_rot <- rot$y

  #find the spots inside each cell: only test spots of the same frame inside the cell's bounding box
  rows <- split(seq_len(nrow(meshdata)), g)
  spots_per_frame <- split(seq_len(nrow(spotdata)), as.character(spotdata$frame))
  hits <- lapply(seq_along(rows), function(k){
    i <- rows[[k]]
    s <- spots_per_frame[[as.character(meshdata$frame[i[1]])]]
    if(length(s)==0) return(NULL)
    px <- meshdata$X[i]
    py <- meshdata$Y[i]
    s <- s[which(spotdata$x[s]>=min(px) & spotdata$x[s]<=max(px) & spotdata$y[s]>=min(py) & spotdata$y[s]<=max(py))]
    if(length(s)==0) return(NULL)
    s[point_in_polygon(spotdata$x[s], spotdata$y[s], px, py)==1]
  })
  spot_row <- unlist(hits)
  cell_of_spot <- rep(seq_along(hits), lengths(hits))
  first <- box$first[cell_of_spot]

  #rotate spot points the same way as their cell
  rot <- rotate_xy(spotdata$x[spot_row] - box$x_mid[cell_of_spot],
                   spotdata$y[spot_row] - box$y_mid[cell_of_spot],
                   angle[cell_of_spot])
  pinps <- data.frame(x = spotdata$x[spot_row], y = spotdata$y[spot_row])
  if("trajectory"%in%colnames(spotdata)){
    for(n in intersect(c("trajectory", "displacement_sq", "trajectory_length"), colnames(spotdata))){
      pinps[[n]] <- spotdata[[n]][spot_row]
    }
  }
  pinps$pip <- rep(1L, length(spot_row))
  pinps$l <- -rot$x
  pinps$d <- -rot$y
  pinps$max.width <- meshdata$max.width[first]
  pinps$max.length <- meshdata$max.length[first]
  pinps$cell <- meshdata$cell[first]
  pinps$frame <- meshdata$frame[first]

  outs <- list(spots_relative = pinps)
  if(meshInOutput==TRUE){
    outs$mesh <- meshdata
  }
  return(outs) #return datasets as list of dataframes

}

meshTurn <- function(MESH, Xm="X", Ym="Y", rawdatafile){
  if(Xm!="X"){colnames(MESH)[colnames(MESH)==Xm] <- "X"}
  if(Ym!="Y"){colnames(MESH)[colnames(MESH)==Ym] <- "Y"}

  if("x0"%in%colnames(MESH)){
    MESH <- spotrXYMESH(MESH)
  }
  has_width <- "max.width"%in%colnames(MESH)
  has_length <- "max.length"%in%colnames(MESH)
  has_area <- "area"%in%colnames(MESH)

  # cells in order: frames as they appear, cells as they appear within a frame
  key <- cell_key(MESH$frame, MESH$cell)
  MESH <- MESH[order(group_index(MESH$frame), group_index(key)), , drop = FALSE]
  key <- cell_key(MESH$frame, MESH$cell)
  g <- group_index(key)
  box <- group_boxes(MESH$X, MESH$Y, key, area = !has_area)

  #if length, width and area are already defined, don't touch them.
  if(!has_area){
    MESH$area <- box$area[g]
  }
  if(!has_width){
    MESH$max.width <- pmin(box$width, box$height)[g]
  }
  if(!has_length){
    MESH$max.length <- pmax(box$width, box$height)[g]
  }

  #rotate around the centre of the bounding box to lay the cell flat on the x axis
  angle <- (180-box$angle)*pi/180
  xc <- MESH$X - box$x_mid[g]
  yc <- MESH$Y - box$y_mid[g]
  rot <- rotate_xy(xc, yc, angle[g])
  #turn the cell half a round when its first outline point ends up above the x axis
  flip <- rot$y[box$first] > 0
  MESH$angle <- (angle - pi*flip)[g]
  MESH$Xmid <- box$x_mid[g]
  MESH$Ymid <- box$y_mid[g]
  MESH$X_rot <- ifelse(flip[g], -rot$x, rot$x)
  MESH$Y_rot <- ifelse(flip[g], -rot$y, rot$y)

  if(missing(rawdatafile)){
    return(MESH)
  }
  rawdata_turned <- turnraws(rawdatafile, MESH, key, box, angle)
  return(list(mesh = MESH, rawdata_turned = rawdata_turned))
}

# Rotate the pixels belonging to each cell with the same (unflipped) angle as the
# cell outline, and add the 4 rotated pixel corners (xt, yt; one row per corner).
turnraws <- function(rawdatafile, MESH, key, box, angle){
  rkey <- cell_key(rawdatafile$frame, rawdatafile$cell)
  gr <- match(rkey, unique(key))
  keep <- which(!is.na(gr))
  keep <- keep[order(gr[keep])]
  rawr <- rawdatafile[keep, , drop = FALSE]
  gr <- gr[keep]

  xc <- rawr$x - box$x_mid[gr]
  yc <- rawr$y - box$y_mid[gr]
  rot <- rotate_xy(xc, yc, angle[gr])
  rawr$X_rot <- rot$x
  rawr$Y_rot <- rot$y
  rawr$pointN <- sequence(tabulate(gr, nbins = nrow(box)))

  # one row per pixel corner
  i <- rep(seq_len(nrow(rawr)), each = 4)
  corners <- rotate_xy(xc[i] + c(-0.5, -0.5, 0.5, 0.5),
                       yc[i] + c(-0.5, 0.5, 0.5, -0.5),
                       angle[gr][i])
  out <- rawr[i, , drop = FALSE]
  out$xt <- corners$x
  out$yt <- corners$y

  # add the cell dimensions
  first <- box$first[gr][i]
  for(n in c("max.length", "max.width", "area")){
    out[[n]] <- MESH[[n]][first]
  }
  front <- intersect(c("frame", "cell", "pointN"), colnames(out))
  out <- out[, c(front, setdiff(colnames(out), front)), drop = FALSE]
  out <- out[order(out$frame, out$cell, out$pointN), , drop = FALSE]
  rownames(out) <- NULL
  return(out)
}

spotrXYMESH <- function(MESH, x_1="x1", y_1="y1",x_0="x0", y_0="y0" ){
  u <- colnames(MESH)
  MESH <- MESH[!is.na(MESH$cell),]
  MESH0 <- MESH[,u[u!=x_1&u!=y_1]]
  MESH1 <- MESH[,u[u!=x_0&u!=y_0]]
  MESH1$xy <- 1
  MESH0$xy <- 0
  colnames(MESH1) <- gsub("1", "", colnames(MESH1))
  colnames(MESH0) <- gsub("0", "", colnames(MESH0))
  #second side of the cell: number the points backwards, after the first side
  maxnum <- stats::ave(MESH1$num, MESH1$cell, MESH1$frame, FUN = function(v) max(v, na.rm=TRUE))
  MESH1$num <- 1 + maxnum*2 - MESH1$num
  MESH <- merge(MESH0, MESH1, all=T)
  colnames(MESH)[colnames(MESH)=="x"] <- "X"
  colnames(MESH)[colnames(MESH)=="y"] <- "Y"
  MESH <- MESH[order(MESH$frame, MESH$cell, MESH$num),]
  return(MESH)
}

mergeframes <- function(REP, MESH, mag="No_PixelCorrection", cutoff=T, maxfactor=2, minfactor=0.5, remOut=T, ouf=F){

  #REP<- REP[(0<REP$l),]
  if("rel.l" %in% colnames(REP)){
    REP <-REP[(REP$rel.l<1),]
  }
  if("max.length"%in%colnames(MESH)!=T&"max_length"%in%colnames(MESH)!=T){
    MESH$max.length <- MESH$length
  }
  if("max_length"%in%colnames(MESH)){
    MESH$max.length <- MESH$max_length
  }
  if("area"%in%colnames(MESH)){
    M <- unique(MESH[,c("cell", "frame", "max.length", "max.width", "area")])
  }else{M <- unique(MESH[,c("cell", "frame", "max.length", "max.width")])}
  M <- M[order(M$max.length),]
  M$cellnum <- c(1:nrow(M))

  #merging
  MR <- merge(M,REP, all=T)

  #remove MR's cells which have NA's in the cell area
  MR <- MR[!is.na(MR$max.length),]
  #remove duplicated rows
  MR <- MR[!duplicated(MR$l)|is.na(MR$l)&!duplicated(MR$d)|is.na(MR$d),]

  MR <- spotMR(MR)
  MR$totalspot[is.na(MR$totalspot)] <- 0

  #if needed: remove smallest and largest ones (cutoff: smaller than 1/2 mean and larger than 2x mean)
  if(cutoff==T){
    MR <- MR[MR$max.length<(maxfactor*mean(MR$max.length)),]
    MR <- MR[MR$max.length>(minfactor*mean(MR$max.length)),]
  }

  MR <- MR[order(MR$max.length),]

  #make column with row numbers per cell length.
  MR$num <- c(1:nrow(MR))

  pix2um <- unlist(get(magnificationList, envir=magEnv)[mag])
  MR <- LimDum(MR, pix2um, ouf=ouf)
  return(MR)
}

#add spotnumbers!
spotMR <- function(dat){
  if("spot" %in% colnames(dat)){
    #NA in spots replaced by "0"
    dat$spot[is.na(dat$spot)] <- 0
  }else{
    dat <-dat[order(dat$frame, dat$cell,dat$max.length),]
    #number the spots of a cell: consecutive rows with the same cell length
    dat$spot <- sequence(rle(dat$max.length)$lengths)
    dat$spot[is.na(dat$spot)] <- 0 }
  if("totalspot"%in%colnames(dat)){
    dat$totalspot[is.na(dat$totalspot)] <- 0
  }else{dat$cellframe <- paste(dat$cell, dat$frame, sep=".")
  totals <- tapply(dat$spot, dat$cellframe, max)
  spotn <- data.frame(cellframe = unique(dat$cellframe), totalspot = as.vector(totals[unique(dat$cellframe)]))
  dat <- merge(dat, spotn)
  }
  return(dat)
}

centrefun <- function(dat, xie="ob_x", yie="ob_y"){
  dat <- dat[!is.na(dat$ob_x),]
  #objects in order of appearance; centre of the smallest circle around each object
  g <- group_index(dat$obID)
  dat <- dat[order(g), , drop = FALSE]
  g <- sort(g)
  idx <- split(seq_len(nrow(dat)), g)
  cen <- vapply(idx, function(i) min_circle_centre(dat[[xie]][i], dat[[yie]][i]), numeric(2))
  dat$centre_x <- cen[1, g]
  dat$centre_y <- cen[2, g]
  return(dat)
}

#add object centre to mesh file and turn accordingly
#' @importFrom dplyr %>%
midobject <- function(MESH, OBJ, p2um){
  OBJ$angle <- NULL
  OBJ$max.length <- NULL
  MESH <- MESH %>%
    dplyr::left_join(OBJ) %>%
    dplyr::mutate(xccor = .data$centre_x - .data$Xmid,
                  yccor = .data$centre_y - .data$Ymid,
                  xcorcor = .data$ob_x - .data$Xmid,
                  ycorcor = .data$ob_y - .data$Ymid,
                  Lmid = .data$xccor * cos(.data$angle)-.data$yccor*sin(.data$angle),
                  Dum = .data$xccor * sin(.data$angle)+.data$yccor*cos(.data$angle),
                  ob_out_x = .data$xcorcor * cos(.data$angle) - .data$ycorcor * sin(.data$angle),
                  ob_out_y = .data$xcorcor * sin(.data$angle) + .data$ycorcor * cos(.data$angle)) %>%
    dplyr::select(dplyr::all_of(c("frame", "cell", "obpath", "obnum", "obID", "max.length", "max.width", "Dum", "Lmid", "ob_out_x", "ob_out_y"))) %>%
    dplyr::distinct() %>%
    dplyr::mutate(num = dplyr::dense_rank(.data$max.length)) %>%
    LimDum(p2um) %>%
    dplyr::mutate(ob_out_x = .data$ob_out_x * p2um, ob_out_y = .data$ob_out_y * p2um)
  return(MESH)

  #MESH$xccor <- MESH$centre_x - MESH$Xmid
  #MESH$yccor <- MESH$centre_y - MESH$Ymid
  #MESH$xcorcor <- MESH$ob_x - MESH$Xmid
 # MESH$ycorcor <- MESH$ob_y - MESH$Ymid

 # MESH$Lmid <- MESH$xccor * cos(MESH$angle) - MESH$yccor * sin(MESH$angle)
 # MESH$Dum <- MESH$xccor * sin(MESH$angle) + MESH$yccor * cos(MESH$angle)
 # MESH$ob_out_x <- MESH$xcorcor * cos(MESH$angle) - MESH$ycorcor * sin(MESH$angle)
 # MESH$ob_out_y <- MESH$xcorcor * sin(MESH$angle) + MESH$ycorcor * cos(MESH$angle)
  #MO <- MESH[,c("frame", "cell", "obpath", "obnum", "obID", "max.length", "max.width", "Dum", "Lmid", "ob_out_x", "ob_out_y")]
#  MO <- unique(MO)

  #MOnum <- unique(MO[,c("frame", "cell", "max.length", "obnum")])
  #MOnum <- MOnum[order(MOnum$max.length),]
  #MOnum$num <- 1:nrow(MOnum)
  #MO <- merge(MOnum, MO)
  #MO <- LimDum(MO, p2um)
  #MO$ob_out_x <- MO$ob_out_x*p2um
  #MO$ob_out_y <- MO$ob_out_y*p2um
  #return(MO)
}

################################################################################################
#plot preparation
#quartiles, maxima, etc.
LimDum <- function(MR, pix2um, remOut=T, ouf=F){
  if("l"%in%colnames(MR)==TRUE&ouf==F){
    MR$Lmid<-MR$l*pix2um
  }
  if("l"%in%colnames(MR)==TRUE&ouf==T){
    MR$Lmid<-(MR$l-(MR$max.length/2))*pix2um
  }
  if("l"%in%colnames(MR)!=TRUE){
    MR$Lmid <- MR$Lmid*pix2um
    }
  MR$pole1<- -MR$max.length*0.5*pix2um
  MR$pole2<- -MR$pole1
  if("d"%in%colnames(MR)){MR$Dum <- MR$d*pix2um}
  if("d"%in%colnames(MR)==FALSE){MR$Dum <- MR$Dum*pix2um}
  MR$max_um <- MR$max.length*pix2um
  MR$maxwum <- MR$max.width*pix2um
  if(remOut==T){
    # leave out spots outside the cell's length or width (both in micron here)
    MR <- MR[is.na(MR$Lmid) | abs(MR$Lmid) < MR$pole2, , drop = FALSE]
    MR <- MR[is.na(MR$Dum) | abs(MR$Dum) < MR$maxwum/2, , drop = FALSE]
  }
  return(MR)
}

mL <- list("100x_TIRF" = 0.05204891, "100x_DVMolgen" = 0.0645500, "No_PixelCorrection" = 1, "100x_FRAP" = 0.0499548)
magnificationList <- "magnificationList"
magEnv <- new.env()
assign(magnificationList, mL, envir=magEnv)



#'@export
micron <- function(){
  return("\u00b5m")
}


#'@export
#' @title Orient your cells by the side in which your spots or objects (predominantly) are located
#'
#' \code{orientCells()} takes a \code{spots_relative} or \code{object_relative} dataset and uses the relative localization of each spot or mid-point of each object
#' to flip all related cells & content to one side based on this localization.
#'
#' @param dataTurn has to be a \code{spots_relative} or \code{object_relative} dataset
#' @param cellData a list of corresponding datasets that need to be turned as well. can be 1 dataset (for instance \code{mesh}) or a list of datasets (like \code{list(mesh, object_relative)})
#' @param removeNonOriented default is FALSE - if set to TRUE, in all datasets only the oriented cells will be kept.
#' @return the function will return a list of the datasets, where the relative X/Y coordinates of the cells and internal features are all oriented to one side.
#'
#' @examples
#' \dontrun{
#'
#' output <- orientCells(dataTurn = myData$spots_relative, cellData = list(myData$mesh, myData$object_relative))
#'}
#'
orientCells <- function(dataTurn, cellData, removeNonOriented = FALSE){
  #check if the dataset is relative
  if(!"Lmid"%in%colnames(dataTurn)){
    if(!"l"%in%colnames(dataTurn)){
      stop("No relative localizations found in the 'dataTurn' input. Please use a dataframe with relative spot or object locatizations.")
    }
    if("l"%in%colnames(dataTurn)){
      #rename l & d
      dataTurn <- dataTurn %>%
        dplyr::rename(Lmid = "l", Dum = "d")
    }
  }
  #in case of objects
  if("obID"%in%colnames(dataTurn)){
    dataTurn <- dataTurn %>%
      dplyr::group_by(.data$frame, .data$cell) %>%
      dplyr::mutate(totalspot = dplyr::n_distinct(.data$obID),
                    spot = .data$obID) %>%
      dplyr::ungroup()
  }

  #classify location of spot/object middle with variable 'pol' (handy if you have more than 1 spot)
  dataTurn <- dataTurn %>%
    dplyr::mutate(pol = dplyr::if_else(.data$Lmid<0, -1, 1, 0))

  if(max(dataTurn$totalspot)>1){
    message("More than one spot per cell detected. Function takes the side most spots are on (in case of a tie, cell is classified as 'non-polarized' by setting variable 'pol' to 0).")
    dataSmall <- dataTurn %>%
      dplyr::distinct(.data$frame, .data$cell, .data$spot, .data$pol) %>%
      dplyr::group_by(.data$frame, .data$cell) %>%
      dplyr::mutate(pol = sign(sum(.data$pol))) %>% # the side most spots are on; 0 for a tie
      dplyr::ungroup()
    dataTurn <- dataTurn %>%
      dplyr::select(-"pol") %>%
      dplyr::left_join(dataSmall, by = c("frame", "cell", "spot"))
  }

  if(removeNonOriented == TRUE){
    dataTurn <- dataTurn[dataTurn$pol!=0,]
  }

  # one row per cell (the cell data must not be repeated for each of its spots)
  listPol <- dataTurn %>%
    dplyr::distinct(.data$frame, .data$cell, .data$pol)

  dataTurn <- turnEach(dataTurn)

  if(is.data.frame(cellData)==FALSE){
    if(is.list(cellData)==FALSE){
      stop("Does not recognize the cellData input. Either provide one dataframe or a list() of dataframes.")
    }
    cellData <- lapply(cellData, function(x) turnEach(x, listPol))
  }else{
    cellData <- turnEach(cellData, listPol)
  }

  return(list(dataTurn = dataTurn, cellData = cellData))

}


turnEach <- function(partCD, listPol){
  dType <- NULL
  if("spot"%in%colnames(partCD)){
    dType <- "spot"
    if(!"Lmid"%in%colnames(partCD)){
      if(!"l"%in%colnames(partCD)){
        stop("The spot dataframe does not contain relative localizations. Please add a spots_relative dataframe.")
      }
      partCD <- partCD %>%
        dplyr::rename(Lmid = "l", Dum = "d")
    }
  }
  if("obID"%in%colnames(partCD)){
    dType <- "object"
  }
  if(is.null(dType) && any(c("Xmid", "X_rot")%in%colnames(partCD))){
    dType <- "mesh"
  }
  if(is.null(dType)){
    stop("Did not recognize the input dataframe in cellData.")
  }

  if(!missing(listPol)){
    partCD <- partCD %>%
      dplyr::right_join(listPol, by = c("frame", "cell"))
  }


  if(dType == "spot"){
    partCD <- partCD %>%
      dplyr::mutate(
        Lmid = dplyr::if_else(.data$pol!=0, .data$Lmid*.data$pol, .data$Lmid, .data$Lmid),
      )
  }
  if(dType == "object"){
    partCD <- partCD %>%
      dplyr::mutate(
        Lmid = dplyr::if_else(.data$pol!=0, .data$Lmid*.data$pol, .data$Lmid, .data$Lmid),
        ob_out_x = dplyr::if_else(.data$pol!=0, .data$ob_out_x*.data$pol, .data$ob_out_x, .data$ob_out_x)
      )
  }
  if(dType == "mesh"){
    partCD <- partCD %>%
      dplyr::mutate(
        X_rot = dplyr::if_else(.data$pol!=0, .data$X_rot*.data$pol, .data$X_rot, .data$X_rot),
        Xrot_micron = dplyr::if_else(.data$pol!=0, .data$Xrot_micron*.data$pol, .data$Xrot_micron, .data$Xrot_micron)
      )
    if("xt"%in%colnames(partCD)){
      partCD <- partCD %>%
        dplyr::mutate(
          xt = dplyr::if_else(.data$pol!=0, .data$xt*.data$pol, .data$xt, .data$xt)
        )
    }
  }

  return(partCD)

}

