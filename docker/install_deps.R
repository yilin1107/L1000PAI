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

# The base image pins CRAN to a dated snapshot. Current Bioconductor packages can need CRAN packages that
# are newer than that snapshot (ggtree needs treelayout), so use the current repository of the same mirror.
cran <- getOption("repos")[["CRAN"]]
options(repos = c(CRAN = sub("/[0-9]{4}-[0-9]{2}-[0-9]{2}/?$", "/latest", cran)))
message("CRAN repository: ", getOption("repos")[["CRAN"]])

listed <- function(file, fields) {
  x <- read.dcf(file, fields = fields)
  x <- unlist(strsplit(x[!is.na(x)], ","))
  x <- trimws(sub("[(].*$", "", x))
  setdiff(x[nzchar(x)], c("R", rownames(installed.packages(priority = "base"))))
}

# Shared libraries that installed packages link to but the system does not provide. The binary packages
# of the CRAN mirror expect some system libraries at run time (for example libuv for fs).
# The packages that come with R are left out: the base image has no Tcl/Tk for tcltk, which nothing here uses.
unresolved <- function() {
  so <- list.files(.libPaths(), pattern = "[.]so$", recursive = TRUE, full.names = TRUE)
  so <- so[!basename(dirname(dirname(so))) %in% rownames(installed.packages(priority = "base"))]
  out <- lapply(so, function(f) {
    x <- suppressWarnings(system2("ldd", shQuote(f), stdout = TRUE, stderr = FALSE))
    x <- grep("not found", x, value = TRUE)
    if (length(x)) paste0(basename(dirname(dirname(f))), ": ", trimws(sub("=>.*$", "", x)))
  })
  sort(unique(unlist(out)))
}

need <- function(pkgs) {
  missing <- setdiff(pkgs, rownames(installed.packages()))
  if (length(missing)) BiocManager::install(missing, update = FALSE, ask = FALSE)
  still <- setdiff(pkgs, rownames(installed.packages()))
  if (length(still)) {
    lib <- unresolved()
    if (length(lib)) message("System libraries that are missing:\n", paste0("  ", lib, collapse = "\n"))
    stop("Not installed: ", paste(still, collapse = ", "), call. = FALSE)
  }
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

lib <- unresolved()
if (length(lib)) stop("System libraries that are missing:\n", paste0("  ", lib, collapse = "\n"), call. = FALSE)
