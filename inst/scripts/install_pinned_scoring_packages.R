# Install the scoring packages used for the published L1000PAI results: the Bioconductor 3.20 releases of
# fgsea (1.32.4), DOSE (4.0.1) and clusterProfiler (4.14.6). They go into a separate library, so the rest of the
# installation is unchanged; their dependencies are taken from the libraries already installed.
#
#   Rscript install_pinned_scoring_packages.R [library_folder]
#   in R:  source(system.file("scripts", "install_pinned_scoring_packages.R", package = "L1000PAI"))
#
# The library folder is the argument, else the environment variable PAI_SCORING_LIB, else ./pai_scoring_lib.
# To use it, put it first on the library path in a new R session, before loading L1000PAI:
#   .libPaths(c("pai_scoring_lib", .libPaths())); library(L1000PAI)
# The three packages are built from source: Windows needs Rtools, macOS the Xcode command-line tools.
# Dependencies of the three packages that are not installed yet are installed first with BiocManager, into the
# default library.
local({
  pinned <- c(fgsea = "1.32.4", DOSE = "4.0.1", clusterProfiler = "4.14.6")   # installation order
  base_url <- "https://bioconductor.org/packages/3.20/bioc/src/contrib"
  args <- commandArgs(trailingOnly = TRUE)
  lib <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("PAI_SCORING_LIB", "pai_scoring_lib")
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  lib <- normalizePath(lib, winslash = "/")

  tmp <- tempfile("pai_pinned_")
  dir.create(tmp)
  files <- file.path(tmp, sprintf("%s_%s.tar.gz", names(pinned), pinned))
  for (i in seq_along(pinned)) {
    utils::download.file(sprintf("%s/%s", base_url, basename(files[i])), files[i], mode = "wb", quiet = TRUE)
  }

  # dependencies declared by the three source packages
  fields <- c("Depends", "Imports", "LinkingTo")
  deps <- unlist(lapply(seq_along(pinned), function(i) {
    utils::untar(files[i], files = paste0(names(pinned)[i], "/DESCRIPTION"), exdir = tmp)
    d <- read.dcf(file.path(tmp, names(pinned)[i], "DESCRIPTION"), fields = fields)
    d <- d[, !is.na(d), drop = FALSE]
    trimws(sub("\\(.*", "", unlist(strsplit(gsub("\n", " ", d), ","))))
  }))
  have <- rownames(utils::installed.packages(lib.loc = c(lib, .libPaths())))
  missing <- setdiff(unique(deps), c("R", have, names(pinned)))
  if (length(missing)) {
    message("Installing missing dependencies: ", paste(missing, collapse = ", "))
    if (!requireNamespace("BiocManager", quietly = TRUE)) utils::install.packages("BiocManager")
    BiocManager::install(missing, update = FALSE, ask = FALSE)
  }

  utils::install.packages(files, lib = lib, repos = NULL, type = "source")
  got <- vapply(names(pinned), function(p) {
    tryCatch(as.character(utils::packageVersion(p, lib.loc = lib)), error = function(e) NA_character_)
  }, "")
  if (!identical(unname(got), unname(pinned))) {
    stop("Installation incomplete: ", paste(names(pinned), got, sep = " ", collapse = ", "))
  }
  message("Installed into ", lib, ": ", paste(names(pinned), pinned, collapse = ", "), ".\n",
          "Use it in a new R session before loading L1000PAI:\n",
          "  .libPaths(c(\"", lib, "\", .libPaths())); library(L1000PAI)")
})
