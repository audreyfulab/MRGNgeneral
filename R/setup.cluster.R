# Internal helper function to set up parallel clusters with proper library paths and packages
# This centralizes cluster setup logic to avoid code duplication
setup_cluster <- function(cl, packages = c("MRGN", "ppcor", "propagate"), seed = NULL) {
  if (is.null(cl)) return(NULL)

  # Set library paths on workers to match main session
  # Find where the required packages are actually installed
  dep_paths <- unique(dirname(find.package(packages, quiet = TRUE)))
  ## FIX (2026-12-22): the function is sent by NAME (".libPaths"), not as a closure.
  ## A closure defined here has the MRGNgeneral namespace as environment, so
  ## unserializing it made each worker load MRGNgeneral from the worker's DEFAULT
  ## library before the new paths were set -- i.e. possibly another (older)
  ## installed version of MRGNgeneral ran on the workers.
  parallel::clusterCall(cl, ".libPaths", unique(c(.libPaths(), dep_paths)))

  # Set random seed on workers for reproducibility (if provided)
  if (!is.null(seed)) {
    parallel::clusterSetRNGStream(cl, seed)
  }

  # Load required packages on cluster workers
  # Pass the package list to workers and load them dynamically
  parallel::clusterCall(cl, function(pkgs) {
    for (pkg in pkgs) {
      suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    }
  }, packages)

  ## NEW (2026-12-22): check that the workers run the same MRGNgeneral as the master
  ## (a worker that had already loaded another version keeps it).
  w <- unlist(parallel::clusterCall(cl, "find.package", "MRGNgeneral", quiet = TRUE))
  m <- find.package("MRGNgeneral", quiet = TRUE)
  if (length(m) && length(w) && any(normalizePath(w) != normalizePath(m)))
    warning("cluster workers use MRGNgeneral from '", w[normalizePath(w) != normalizePath(m)][1],
            "', not '", m, "' as the master session.", call. = FALSE)

  invisible(cl)
}
