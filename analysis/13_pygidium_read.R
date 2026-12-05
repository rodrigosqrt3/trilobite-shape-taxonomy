# 13_pygidium_read.R -- reads pygidia (unaligned) and summarizes landmark/curve structure
suppressPackageStartupMessages({library(geomorph); library(StereoMorph); library(data.table)})
raiz <- "trilomorph-main"; dir <- "analysis/"
source(file.path(raiz, "TriloMorph-funs.R"))
meta <- yaml_read(file = file.path(raiz, "trilomorph.yaml"), flat = TRUE)
mp <- meta[which(meta$morphology.pygidium), ]
cat("pygidia in metadata:", nrow(mp), "\n")
lmks <- shapRead(mp$ID, sufix = "_P", subdir = file.path(raiz, "Pygidia/landmarks"))
cat("read:", length(lmks), "\n")
saveRDS(list(meta = mp, lmks = lmks), paste0(dir, "pygidia_raw.rds"))
str(lmks[1], max.level = 3)
# structure: number of landmarks and points per curve
est <- t(sapply(lmks, function(z) { if (is.list(z) && !is.null(z$landmarks.pixel)) c(nlm = nrow(z$landmarks.pixel), ncv = length(z$curves.pixel), npts = paste(sapply(z$curves.pixel, function(cc) if (is.list(cc)) length(cc) else nrow(cc)), collapse = "/")) else c(NA, NA, NA) }))
print(head(est, 8)); print(table(est[, "nlm"], est[, "ncv"], useNA = "a"))
