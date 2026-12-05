# 00_download_data.R -- downloads TriloMorph (CC BY 4.0) into ./trilomorph-main/ (run from the repository root)
# Source: https://github.com/balsedie/trilomorph  (Serra et al. 2023, doi:10.5281/zenodo.8033445)
if (dir.exists("trilomorph-main")) {
  message("trilomorph-main/ already exists; nothing to do.")
} else {
  zip <- tempfile(fileext = ".zip")
  options(timeout = 1800)  # ~350 MB, includes the specimen images
  download.file("https://github.com/balsedie/trilomorph/archive/refs/heads/main.zip", zip, mode = "wb")
  unzip(zip, exdir = ".")
  stopifnot(dir.exists("trilomorph-main"))
  message("TriloMorph downloaded to ./trilomorph-main/")
}
