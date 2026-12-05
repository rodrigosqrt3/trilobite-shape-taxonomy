# 05_analysis.R -- first pass: variance partitioning, order classification (CV), morphological clock
suppressPackageStartupMessages({library(geomorph); library(MASS); library(randomForest)})
set.seed(42)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords
pc <- gm.prcomp(A); S <- pc$x
ve <- pc$d / sum(pc$d); cat("PCs for 80/90/95%:", sapply(c(.8, .9, .95), function(p) which(cumsum(ve) >= p)[1]), "\n\n")

# ---------- A. shape variance partitioning
ok <- complete.cases(m$ordem, m$age, m$logCS)
gdf <- geomorph.data.frame(shape = A[, , ok], ordem = factor(m$ordem[ok]), age = m$age[ok], logCS = m$logCS[ok])
cat("A. n =", sum(ok), "\n")
for (f in list(shape ~ ordem, shape ~ age, shape ~ logCS, shape ~ ordem + age, shape ~ ordem + age + logCS)) {
  r <- procD.lm(f, data = gdf, iter = 499, print.progress = FALSE, SS.type = "I")
  tb <- r$aov.table; cat(deparse(f), "\n"); print(round(tb[!is.na(tb$Rsq), c("Df", "Rsq", "F", "Pr(>F)")], 4))
}

# ---------- B. classify order from shape (LDA, LOO, equal priors)
ob <- which(!is.na(m$ordem) & m$ordem %in% names(which(table(m$ordem) >= 8)))
y <- factor(m$ordem[ob]); cat("\nB. n =", length(ob), "orders:", paste(levels(y), table(y), collapse = " | "), "\n")
loo <- function(k, y, idx) {
  X <- S[idx, 1:k, drop = FALSE]
  p <- lda(X, y, prior = rep(1 / nlevels(y), nlevels(y)), CV = TRUE)
  list(cls = p$class, post = p$posterior)
}
bal <- function(cls, y) mean(sapply(levels(y), function(l) mean(cls[y == l] == l)))
cat("k  acc  balanced_acc\n")
for (k in c(3, 5, 8, 10, 15, 20, 30, 40)) { r <- loo(k, y, ob); cat(sprintf("%2d  %.3f  %.3f\n", k, mean(r$cls == y), bal(r$cls, y))) }
k0 <- which(cumsum(ve) >= .9)[1]; r0 <- loo(k0, y, ob)
cat(sprintf("\nk a priori (90%% var) = %d: acc %.3f | balanced acc %.3f\n", k0, mean(r0$cls == y), bal(r0$cls, y)))
nul <- replicate(300, { yp <- sample(y); bal(loo(k0, yp, ob)$cls, yp) })
cat("permutation: null mean", round(mean(nul), 3), "| p =", mean(nul >= bal(r0$cls, y)), "\n")
print(table(real = y, predicted = r0$cls))
saveRDS(list(ob = ob, y = y, r0 = r0, k0 = k0), paste0(dir, "classif.rds"))

# ---------- C. morphological clock: age ~ shape
okc <- which(!is.na(m$age)); cat("\nC. morphological clock, n =", length(okc), "\n")
r2 <- function(obs, pr) 1 - sum((obs - pr)^2) / sum((obs - mean(obs))^2)
cvrf <- function(idx, folds) { pr <- rep(NA, length(idx)); for (f in unique(folds)) { te <- folds == f
  rf <- randomForest(S[idx[!te], 1:20], m$age[idx[!te]], ntree = 300); pr[te] <- predict(rf, S[idx[te], 1:20]) }; pr }
pr_rand <- cvrf(okc, sample(rep(1:10, length.out = length(okc))))
cat("RF, random 10-fold CV:   R2 =", round(r2(m$age[okc], pr_rand), 3), "| RMSE =", round(sqrt(mean((m$age[okc] - pr_rand)^2)), 1), "Ma\n")
pais <- m$geography.country[okc]; pais[pais %in% "USA"] <- "United States"; pais[is.na(pais)] <- "NA"
pr_pais <- cvrf(okc, pais)
cat("RF, leave-country-out:    R2 =", round(r2(m$age[okc], pr_pais), 3), "| RMSE =", round(sqrt(mean((m$age[okc] - pr_pais)^2)), 1), "Ma\n")
cat("within order (10-fold CV):\n")
for (o in c("Phacopida", "Proetida", "Olenida")) { i <- okc[m$ordem[okc] %in% o]; if (length(i) < 15) next
  pr <- cvrf(i, sample(rep(1:5, length.out = length(i)))); cat(sprintf("  %-10s n=%3d  R2=%.3f  age range=%.0f Ma\n", o, length(i), r2(m$age[i], pr), diff(range(m$age[i])))) }
m$age_pred <- NA; m$age_pred[okc] <- pr_rand; m$age_res <- m$age - m$age_pred
saveRDS(list(m = m, S = S), paste0(dir, "clock.rds"))
cat("\nlargest 'anachronisms' (shape of older/younger taxa than the true age):\n")
o <- order(m$age_res, na.last = NA); show <- m[c(head(o, 6), tail(o, 6)), c("taxonomy.genus", "ordem", "age", "age_pred")]; print(round_df <- transform(show, age_pred = round(age_pred)))
