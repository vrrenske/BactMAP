\name{getFilesIlastik}
\alias{getFilesIlastik}
\title{Import Ilastik Object Classification Output}
\description{
Reads the object prediction masks (TIFF) and object tables (CSV) exported by Ilastik's object classification workflow and converts them to a bactMAP mesh data frame.
}
\usage{
getFilesIlastik(directory, name_classes = NULL,
                smoothing = TRUE, mag = "No_PixelCorrection")
}
\arguments{
  \item{directory}{Folder containing the files Ilastik exported, with their default names: each \code{"<name>_Object Predictions.tiff"} (a single image or a stack) with its \code{"<name>_table.csv"}. Other files are ignored. Defaults to the working directory.}
  \item{name_classes}{New names for the predicted classes, in the order of the \code{Probability of ...} columns of the table. By default the class names from the table are used.}
  \item{smoothing}{If \code{TRUE}, the outlines are smoothed with \code{smoothr::smooth()}.}
  \item{mag}{Name of the pixel to micron conversion factor (see \code{\link{addPixels2um}}).}
}
\details{
Needs the packages terra and deldir (and smoothr when \code{smoothing = TRUE}). Each page of a stack is a frame (the \code{timestep} in the table); the frames of several stacks are numbered one after the other.

Each outline is linked to the object in the table whose centre lies inside it, and takes its class from the table. Outlines without an object (fragments Ilastik filtered out) are left out, with a message. Holes inside a mask are ignored.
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
