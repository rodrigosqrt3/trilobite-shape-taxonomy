# 35_landmarks_on_photos.R -- LOCAL ONLY: overlays landmarks and curves on the original TriloMorph photos for visual inspection.
# The photos are figures from third-party publications and collections (ref.pic in the metadata); therefore the output goes to analysis/local/ (git-ignored)
# and must NOT be published without checking each image's licence.
suppressPackageStartupMessages({ library(geomorph); library(StereoMorph) }); source("trilomorph-main/TriloMorph-funs.R")
stopifnot(requireNamespace("jpeg", quietly = TRUE), requireNamespace("png", quietly = TRUE))
ids <- c("AMNH_36647", "BM_It13732", "CPBA_866", "GSC_95876", "IRSNB_a12997", "NMW_79.35G.1", "Ar55100", "IRSNB_a13437")   # candidates; uses those with a photo + .txt file
raiz <- "trilomorph-main/Cephala"; imgs <- list.files(file.path(raiz, "images"))
meta <- readRDS("analysis/aligned.rds")$meta
ok <- Filter(function(i) file.exists(file.path(raiz, "landmarks", paste0(i, "_C.txt"))) && any(grepl(paste0("^", gsub("\\.", "\\\\.", i), "_C\\."), imgs)), ids)[1:6]; ok <- ok[!is.na(ok)]
dir.create("analysis/local", showWarnings = FALSE)
cols <- c(glabella = "#1b9e77", suture = "#d95f02", anterior = "#7570b3", posterior = "#e7298a")
png("analysis/local/landmarks_on_photos.png", width = 1800, height = 1200, res = 130); par(mfrow = c(2, 3), mar = c(.3, .3, 2, .3))
for (i in ok) {
  f <- imgs[grepl(paste0("^", gsub("\\.", "\\\\.", i), "_C\\."), imgs)][1]; p <- file.path(raiz, "images", f)
  im <- if (grepl("png$", f, ignore.case = TRUE)) png::readPNG(p) else jpeg::readJPEG(p); h <- dim(im)[1]; w <- dim(im)[2]
  s <- shapRead(i, sufix = "_C", subdir = file.path(raiz, "landmarks"))[[i]]
  plot(NA, xlim = c(0, w), ylim = c(h, 0), asp = 1, axes = FALSE, xlab = "", ylab = ""); rasterImage(im, 0, h, w, 0, interpolate = TRUE)
  for (n in names(s$cv.lm)) lines(s$cv.lm[[n]][, 1], s$cv.lm[[n]][, 2], col = cols[[n]], lwd = 3)
  points(s$lm[, 1], s$lm[, 2], pch = 21, bg = "yellow", col = "black", cex = 1.6)
  g <- meta$taxonomy.sp[meta$ID == i]; title(sprintf("%s (%s)", g, meta$ref.pic[meta$ID == i]), cex.main = .9)
}
dev.off(); cat("saved to analysis/local/landmarks_on_photos.png with", length(ok), "specimens\n")
