# 16_learning_curve.R -- balanced accuracy (LDA, 12 PCs) as a function of training-set size
suppressPackageStartupMessages({library(geomorph); library(MASS)})
set.seed(16)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; S <- gm.prcomp(d$coords)$x[, 1:12]
curva <- function(idx, y, fr = c(.2, .35, .5, .65, .8, 1), reps = 20, K = 5) {
  y <- droplevels(y); lv <- levels(y); out <- sapply(fr, function(f) mean(replicate(reps, {
    fo <- integer(length(y)); for (l in lv) { i <- which(y == l); fo[i] <- sample(rep(1:K, length.out = length(i))) }; pr <- factor(rep(NA, length(y)), levels = lv)
    for (k in 1:K) { te <- fo == k; tr <- which(!te); keep <- unlist(lapply(lv, function(l) { j <- tr[y[tr] == l]; if (length(j) <= 3) j else sample(j, max(3, round(f * length(j)))) }))
      pr[te] <- tryCatch(predict(lda(S[idx[keep], , drop = FALSE], y[keep], prior = rep(1 / length(lv), length(lv))), S[idx[te], , drop = FALSE])$class, error = function(e) NA) }
    mean(sapply(lv, function(l) mean(pr[y == l] == l, na.rm = TRUE))) })))
  data.frame(frac_treino = fr, n_treino_medio = round(fr * length(y) * (K - 1) / K), bacc = round(out, 3)) }
i1 <- which(m$ordem %in% names(which(table(m$ordem) >= 8))); cat("ORDER\n"); print(curva(i1, factor(m$ordem[i1])), row.names = FALSE)
fo <- names(which(table(m$familia) >= 6)); i2 <- which(m$familia %in% fo); cat("\nFAMILY (12 classes)\n"); print(curva(i2, factor(m$familia[i2])), row.names = FALSE)
