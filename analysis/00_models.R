# 00_models.R -- shared functions: features and classifiers (return a probability matrix)
suppressPackageStartupMessages({library(geomorph); library(MASS); library(glmnet); library(e1071); library(ranger)})
dir <- "analysis/"
carregar_dados <- function() {
  d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords
  S <- gm.prcomp(A)$x[, 1:60]; X2 <- two.d.array(A)
  reg <- rep(c("LM", "CV1", "CV2", "CV3", "CV4"), c(16, 12, 20, 20, 20))
  Fr <- do.call(cbind, lapply(unique(reg), function(r) { j <- which(reg == r); prcomp(X2[, c(j, 88 + j)])$x[, 1:5] }))
  colnames(Fr) <- paste0(rep(unique(reg), each = 5), "_", 1:5)
  list(m = m, A = A, S = S, Fr = Fr, F_pc = S[, 1:30], F_pcreg = cbind(S[, 1:30], Fr))
}
bw <- function(y) { w <- 1 / table(y); as.numeric(w[as.character(y)]) / mean(w[as.character(y)]) }
pm <- function(P, lv) { P <- as.matrix(P); P[, lv, drop = FALSE] }
fit_lda <- function(Xtr, ytr, Xte, ks = c(5, 8, 12, 20, 30)) {
  ks <- ks[ks <= ncol(Xtr)]; lv <- levels(ytr); pr0 <- rep(1 / length(lv), length(lv))
  inner <- sample(rep(1:4, length.out = nrow(Xtr)))
  sc <- sapply(ks, function(k) { pr <- factor(rep(NA, nrow(Xtr)), levels = lv)
    for (f in 1:4) { te <- inner == f; pr[te] <- tryCatch(predict(lda(Xtr[!te, 1:k, drop = FALSE], ytr[!te], prior = pr0), Xtr[te, 1:k, drop = FALSE])$class, error = function(e) factor(NA, levels = lv)) }
    mean(sapply(lv, function(l) mean(pr[ytr == l] == l, na.rm = TRUE))) })
  k <- ks[which.max(sc)]; f <- lda(Xtr[, 1:k, drop = FALSE], ytr, prior = pr0)
  pm(predict(f, Xte[, 1:k, drop = FALSE])$posterior, lv) }
fit_ridge <- function(Xtr, ytr, Xte) { cv <- cv.glmnet(scale(Xtr), ytr, family = "multinomial", alpha = 0, weights = bw(ytr), nfolds = 4)
  sc <- attr(scale(Xtr), "scaled:center"); ss <- attr(scale(Xtr), "scaled:scale")
  pm(drop(predict(cv, scale(Xte, sc, ss), s = "lambda.min", type = "response")), levels(ytr)) }
fit_svm <- function(Xtr, ytr, Xte) { w <- 1 / table(ytr); f <- svm(Xtr, ytr, kernel = "radial", scale = TRUE, cost = 4, gamma = 1 / ncol(Xtr), probability = TRUE, class.weights = w / mean(w))
  pm(attr(predict(f, Xte, probability = TRUE), "probabilities"), levels(ytr)) }
fit_rf <- function(Xtr, ytr, Xte) { w <- 1 / table(ytr); f <- ranger(x = as.data.frame(Xtr), y = ytr, probability = TRUE, num.trees = 500, class.weights = as.numeric(w / mean(w)), mtry = max(2, floor(sqrt(ncol(Xtr)))))
  pm(predict(f, as.data.frame(Xte))$predictions, levels(ytr)) }
fit_ens <- function(Xtr, ytr, Xte) { ps <- lapply(list(fit_lda, fit_ridge, fit_svm, fit_rf), function(f) tryCatch(f(Xtr, ytr, Xte), error = function(e) NULL)); ps <- Filter(Negate(is.null), ps); Reduce(`+`, ps) / length(ps) }
strat_folds <- function(y, K) { f <- integer(length(y)); for (l in levels(y)) { i <- which(y == l); f[i] <- sample(rep(1:K, length.out = length(i))) }; f }
# out-of-sample probabilities averaged over 'reps' repeats of stratified CV
oof_probs <- function(X, y, reps = 5, K = 5, fit = fit_ens) { y <- droplevels(y); lv <- levels(y); Pm <- matrix(0, length(y), length(lv), dimnames = list(NULL, lv))
  for (r in 1:reps) { fo <- strat_folds(y, K); for (f in 1:K) { te <- fo == f; Pm[te, ] <- Pm[te, ] + fit(X[!te, , drop = FALSE], y[!te], X[te, , drop = FALSE]) } }
  Pm / reps }
