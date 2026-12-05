# 01_load.R -- reads metadata + cephalon landmarks, runs GPA, saves a clean object
suppressPackageStartupMessages({library(geomorph); library(StereoMorph); library(data.table)})
raiz <- "trilomorph-main"
source(file.path(raiz, "TriloMorph-funs.R"))

meta <- yaml_read(file = file.path(raiz, "trilomorph.yaml"), flat = TRUE)
meta <- meta[which(meta$morphology.cephalon), ]
cat("cephala in metadata:", nrow(meta), "\n")
cat("columns:", paste(names(meta), collapse = ", "), "\n")

nlms <- list(dim = 2, lm = 1:16,
             cv = c("glabella","suture","anterior","posterior"),
             cvs.lm = c(12, 20, 20, 20),
             curves.id = c("cephalon"))

lmks <- shapRead(meta$ID, sufix = "_C", subdir = file.path(raiz, "Cephala/landmarks"))
cat("read:", length(lmks), "\n")
ldks <- shapFix(lmks, nlms)
cat("after shapFix:", dim(ldks), "\n")

saveRDS(list(meta = meta, ldks = ldks, nlms = nlms), "analysis/ldks.rds")
