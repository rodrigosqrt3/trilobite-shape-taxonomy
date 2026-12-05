# 23_region_signal.R -- which cephalon region carries the order/family signal? (outline vs glabella vs suture)
# Motivation: Drage & Pates (2024) use only outlines (Fourier) and report that order is not well predicted; here the landmarks include glabella and suture.
set.seed(23); source("analysis/00_models.R")
D <- carregar_dados(); m <- D$m; Fr <- D$Fr
reg <- sub("_[0-9]+$", "", colnames(Fr))
conj <- list(`fixed points (LM)` = "LM", glabella = "CV1", `facial suture` = "CV2", `anterior margin` = "CV3", `posterior margin` = "CV4",
             `OUTLINE (ant.+post.)` = c("CV3", "CV4"), `outline + fixed points` = c("CV3", "CV4", "LM"), `glabella + suture` = c("CV1", "CV2"), `ALL` = c("LM", "CV1", "CV2", "CV3", "CV4"))
bacc <- function(P, y) { cls <- colnames(P)[max.col(P, ties.method = "first")]; mean(sapply(levels(y), function(l) mean(cls[y == l] == l))) }
alvo <- function(nome, idx, y, reps = 4) { y <- droplevels(y); cat(sprintf("\n== %s | n=%d | %d classes | chance bacc = %.2f ==\n", nome, length(y), nlevels(y), 1 / nlevels(y)))
  out <- t(sapply(names(conj), function(k) { X <- Fr[idx, reg %in% conj[[k]], drop = FALSE]
    r <- replicate(reps, { P <- oof_probs(X, y, reps = 1, K = 5, fit = function(a, b, c) { l <- fit_lda(a, b, c, ks = c(3, 5, 8, 10, 15)); r <- tryCatch(fit_ridge(a, b, c), error = function(e) NULL); if (is.null(r)) l else (l + r) / 2 }); bacc(P, y) }); c(bacc = mean(r), sd = sd(r)) }))
  print(round(out[order(-out[, 1]), ], 3)) }
ok_ord <- which(m$ordem %in% names(which(table(m$ordem) >= 8))); alvo("ORDER", ok_ord, factor(m$ordem[ok_ord]))
fam <- names(which(table(m$familia) >= 6)); ok_fam <- which(m$familia %in% fam); alvo("FAMILY", ok_fam, factor(m$familia[ok_fam]))
