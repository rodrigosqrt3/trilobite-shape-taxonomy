# 00_download_data.R -- downloads TriloMorph (CC BY 4.0) into ./trilomorph-main/ (run from the repository root)
# Source: https://github.com/balsedie/trilomorph  (Serra et al. 2023, doi:10.5281/zenodo.8033445)
#
# The database is under active development: the 'main' branch gains specimens and changes files over time, and the
# results in this repository were obtained with the snapshot below (commit of 2025-10-09; 1031 files, ~350 MB with images).
# Pinning the commit keeps the analysis reproducible. Later versions were not tested.
COMMIT <- "139e6aecb4876cd601846d9d1273834a71d9b9c1"
if (dir.exists("trilomorph-main")) {
  message("trilomorph-main/ already exists; nothing to do.")
} else {
  zip <- tempfile(fileext = ".zip")
  options(timeout = 1800)  # ~350 MB, includes the specimen images
  download.file(paste0("https://github.com/balsedie/trilomorph/archive/", COMMIT, ".zip"), zip, mode = "wb")
  unzip(zip, exdir = ".")
  extracted <- paste0("trilomorph-", COMMIT)
  stopifnot(dir.exists(extracted))
  file.rename(extracted, "trilomorph-main")
  message("TriloMorph (commit ", substr(COMMIT, 1, 10), ") downloaded to ./trilomorph-main/")
}
