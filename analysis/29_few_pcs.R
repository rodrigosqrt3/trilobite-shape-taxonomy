# 29_few_pcs.R -- Drage & Pates (2024) use only PC1-PC2 (86.5% of outline variance) in the LDA and conclude that order is not predicted.
# Here: balanced accuracy of order in TriloMorph as a function of the number of PCs used (whole shape) and outline only.
set.seed(29); source("analysis/00_models.R")
D <- carregar_dados(); m <- D$m; S <- D$S; Fr <- D$Fr
reg <- sub("_[0-9]+$", "", colnames(Fr))
bacc <- function(P, y) { cls <- colnames(P)[max.col(P, ties.method = "first")]; mean(sapply(levels(y), function(l) mean(cls[y == l] == l))) }
ok <- which(m$ordem %in% names(which(table(m$ordem) >= 8))); y <- droplevels(factor(m$ordem[ok]))
lda_k <- function(X, k, reps = 4) { X <- X[, 1:k, drop = FALSE]; r <- replicate(reps, bacc(oof_probs(X, y, reps = 1, K = 5, fit = function(a, b, c) fit_lda(a, b, c, ks = ncol(a))), y)); c(bacc = mean(r), sd = sd(r)) }
# outline: PCA of the margins only (anterior + posterior)
cont <- prcomp(Fr[, reg %in% c("CV3", "CV4")], scale. = FALSE)$x
cat("ORDER (", nlevels(y), "classes, n =", length(y), "; chance =", round(1 / nlevels(y), 2), "), LDA with 5-fold x4 cross-validation\n")
res <- rbind(
  cbind(dados = "whole shape (88 points)", k = c(2, 3, 5, 10, 20, 30), t(sapply(c(2, 3, 5, 10, 20, 30), function(k) lda_k(S[ok, ], k)))),
  cbind(dados = "outline only (margins)", k = c(2, 3, 5, 8, 10), t(sapply(c(2, 3, 5, 8, 10), function(k) lda_k(cont[ok, ], k)))))
res <- as.data.frame(res); res$bacc <- round(as.numeric(res$bacc), 3); res$sd <- round(as.numeric(res$sd), 3); print(res, row.names = FALSE)
saveRDS(res, "analysis/few_pcs.rds")
