# 15_pygidium_gpa.R -- fits pygidia to the template, GPA, overlap with cephala
suppressPackageStartupMessages({library(geomorph); library(StereoMorph); library(data.table)})
raiz <- "trilomorph-main"; dir <- "analysis/"
source(file.path(raiz, "TriloMorph-funs.R"))
p <- readRDS(paste0(dir, "pygidia_raw.rds")); lmks <- p$lmks
cat("points per curve (summary):\n"); cp <- t(sapply(lmks, function(z) c(plm = z$plm, z$cv.pts[c("axis", "border", "margin")]))); print(summary(cp))
cat("with all 3 curves:", sum(complete.cases(cp)), "of", nrow(cp), "\n")
nl <- list(dim = 2, lm = 1:7, cv = c("axis", "border", "margin"), cvs.lm = c(10, 20, 20), curves.id = c("pygidium"))
ld <- shapFix(lmks, nl); cat("pygidia after shapFix:", dim(ld), "\n")
d <- readRDS(paste0(dir, "aligned.rds")); mc <- d$meta
ids_c <- rownames(mc); ids_p <- dimnames(ld)[[3]]
comum <- intersect(ids_c, ids_p); cat("specimens with cephalon AND pygidium:", length(comum), "\n")
curv <- list(8:17, 18:37, 38:57)
sl <- do.call(rbind, lapply(curv, function(i) cbind(before = i[-c(1, length(i))] - 1, slide = i[-c(1, length(i))], after = i[-c(1, length(i))] + 1)))
gp <- gpagen(ld, curves = sl, ProcD = TRUE, print.progress = FALSE)
saveRDS(list(coords = gp$coords, ids = ids_p, curv = curv, comum = comum), paste0(dir, "pygidia_gpa.rds"))
mm <- mc[comum, ]; cat("\nwith PBDB order among the paired:", sum(!is.na(mm$ordem)), "\n"); print(table(mm$ordem, useNA = "a"))
cat("family (>=6):\n"); print(table(mm$familia)[table(mm$familia) >= 6])
