##load instructions


.onAttach <- function(libname, pkgname){
  packageStartupMessage("This is bactMAP ", utils::packageVersion(pkgname),
                        ". Report bugs and see documentation at https://veeninglab.com/bactmap")
}
