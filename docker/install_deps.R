# Installs what the image needs before the package itself is copied in:
#   1. the packages listed under Depends and Imports of DESCRIPTION, from CRAN and Bioconductor;
#   2. shiny, bslib and DT, which pai_app() needs;
#   3. the companion package L1000PAIdata, from the source archive of its release tag.
# The Remotes field of DESCRIPTION is not used, so nothing here calls the GitHub API.
#
#   Rscript install_deps.R <path to DESCRIPTION> <L1000PAIdata tag>

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
description <- args[[1]]
data_tag <- args[[2]]

listed <- function(file, fields) {
  x <- read.dcf(file, fields = fields)
  x <- unlist(strsplit(x[!is.na(x)], ","))
  x <- trimws(sub("[(].*$", "", x))
  setdiff(x[nzchar(x)], c("R", rownames(installed.packages(priority = "base"))))
}

need <- function(pkgs) {
  missing <- setdiff(pkgs, rownames(installed.packages()))
  if (length(missing)) BiocManager::install(missing, update = FALSE, ask = FALSE)
  still <- setdiff(pkgs, rownames(installed.packages()))
  if (length(still)) stop("Not installed: ", paste(still, collapse = ", "), call. = FALSE)
  invisible(pkgs)
}

install.packages("BiocManager")
need(listed(description, c("Depends", "Imports")))
need(c("shiny", "bslib", "DT"))

url <- sprintf("https://github.com/yilin1107/L1000PAIdata/archive/refs/tags/%s.tar.gz", data_tag)
archive <- tempfile(fileext = ".tar.gz")
utils::download.file(url, archive, mode = "wb")
unpacked <- tempfile("L1000PAIdata")
utils::untar(archive, exdir = unpacked)
src <- list.dirs(unpacked, recursive = FALSE)
stopifnot(length(src) == 1L, file.exists(file.path(src, "DESCRIPTION")))
need(listed(file.path(src, "DESCRIPTION"), c("Depends", "Imports")))
install.packages(src, repos = NULL, type = "source")
stopifnot(requireNamespace("L1000PAIdata", quietly = TRUE),
          identical(as.character(utils::packageVersion("L1000PAIdata")), sub("^v", "", data_tag)))
