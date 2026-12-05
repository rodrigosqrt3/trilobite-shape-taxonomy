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
est <- t(sapply(lmks, function(z) c(plm = z$plm, z$cv.pts[c("axis", "border", "margin")])))
print(head(est, 8)); print(table(est[, "plm"], useNA = "a"))
