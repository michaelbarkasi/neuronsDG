# Installs any missing R packages needed to build, check, and install neuronsDG from source
# (run by build_install.sh). Keep in step with DESCRIPTION's Imports, LinkingTo, and Suggests.

packages <- c(
  # Imports / LinkingTo
  "Rcpp", "RcppEigen", "BH", "nloptr", "ggplot2", "R.matlab", "hdf5r", "reticulate",
  # Suggests (tests)
  "testthat", "mvtnorm", "Matrix", "MASS",
  # Build tools
  "roxygen2"
)

to_be_installed <- setdiff(packages, rownames(utils::installed.packages()))

if (length(to_be_installed) > 0L) {
  utils::install.packages(to_be_installed, repos = "https://cloud.r-project.org")
} else {
  message("All required packages already installed")
}
