\name{getFilesIlastik}
\alias{getFilesIlastik}
\title{Import Ilastik Object Classification Output}
\description{
Reads the object prediction masks (TIFF) and object tables (CSV) exported by Ilastik's object classification workflow and converts them to a bactMAP mesh data frame.
}
\usage{
getFilesIlastik(directory, name_classes = c("attack", "inside"),
                smoothing = TRUE, mag = "No_PixelCorrection")
}
\arguments{
  \item{directory}{Folder containing the files Ilastik exported, with their default names (\code{"*_Object Predictions.tiff"} and \code{"*_table.csv"}). Defaults to the working directory.}
  \item{name_classes}{Names of the predicted classes, in the order of their values in the masks.}
  \item{smoothing}{If \code{TRUE}, the outlines are smoothed with \code{smoothr::smooth()}.}
  \item{mag}{Name of the pixel to micron conversion factor (see \code{\link{addPixels2um}}).}
}
\details{
Needs the packages tiff, terra and deldir (and smoothr when \code{smoothing = TRUE}). Images are assumed to be square. Holes inside a mask are ignored.
}
\value{
A \code{bactmap} object (see \code{\link{new_bactmap}}) with the tables \code{cells}, \code{outlines},
\code{spots} and \code{objects}, and any other output in \code{extra}. Read the tables with \code{\link{bm_cells}()} etc.
The old element names below still work (\code{out$mesh}, \code{out$spots_relative}, ...) and give the old tables;
set \code{options(bactMAP.output = "legacy")} or use \code{\link{as_legacy}()} to get this list:

A list with
  \item{mesh}{cell outlines with rotated coordinates and dimensions per cell}
  \item{midLines}{the medial axis of each cell}
}
