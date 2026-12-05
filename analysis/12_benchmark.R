# 12_benchmark.R -- where is a good classifier worth pursuing? targets x models x features, repeated stratified CV
suppressPackageStartupMessages({library(geomorph); library(MASS); library(glmnet); library(e1071); library(ranger)})
set.seed(2026)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords
pc <- gm.prcomp(A); S <- pc$x[, 1:60]
X2 <- two.d.array(A)  # n x 176 (x1..x88,y1..y88)
# regional features: separate PCA per region (modularity) -> 5 PCs each
reg <- rep(c("LM", "CV1", "CV2", "CV3", "CV4"), c(16, 12, 20, 20, 20))
Fr <- do.call(cbind, lapply(unique(reg), function(r) { j <- which(reg == r); Z <- X2[, c(j, 88 + j)]; prcomp(Z)$x[, 1:5] }))
colnames(Fr) <- paste0(rep(unique(reg), each = 5), "_", 1:5)
lcs <- m$logCS; lcs[is.na(lcs)] <- median(lcs, na.rm = TRUE)
FEAT <- list(PC30 = S[, 1:30], `PC30+tam` = cbind(S[, 1:30], logCS = lcs), regional = Fr, `PC30+regional` = cbind(S[, 1:30], Fr))

# ---------- models: return a probability matrix (n_te x K)
bw <- function(y) { w <- 1 / table(y); as.numeric(w[as.character(y)]) / mean(w[as.character(y)]) }
pm <- function(P, lv) { P <- as.matrix(P); P[, lv, drop = FALSE] }
fit_lda <- function(Xtr, ytr, Xte, ks = c(5, 8, 12, 20, 30)) {
  ks <- ks[ks <= ncol(Xtr)]; lv <- levels(ytr)
  inner <- sample(rep(1:4, length.out = nrow(Xtr))); sc <- sapply(ks, function(k) { pr <- factor(rep(NA, nrow(Xtr)), levels = lv)
    for (f in 1:4) { te <- inner == f; pr[te] <- tryCatch(predict(lda(Xtr[!te, 1:k, drop = FALSE], ytr[!te], prior = rep(1 / length(lv), length(lv))), Xtr[te, 1:k, drop = FALSE])$class, error = function(e) factor(NA, levels = lv)) }
    mean(sapply(lv, function(l) mean(pr[ytr == l] == l, na.rm = TRUE))) })
  k <- ks[which.max(sc)]; f <- lda(Xtr[, 1:k, drop = FALSE], ytr, prior = rep(1 / length(lv), length(lv)))
  pm(predict(f, Xte[, 1:k, drop = FALSE])$posterior, lv) }
fit_ridge <- function(Xtr, ytr, Xte) { cv <- cv.glmnet(scale(Xtr), ytr, family = "multinomial", alpha = 0, weights = bw(ytr), nfolds = 4)
  sc <- attr(scale(Xtr), "scaled:center"); ss <- attr(scale(Xtr), "scaled:scale")
  pm(drop(predict(cv, scale(Xte, sc, ss), s = "lambda.min", type = "response")), levels(ytr)) }
fit_svm <- function(Xtr, ytr, Xte) { w <- 1 / table(ytr); f <- svm(Xtr, ytr, kernel = "radial", scale = TRUE, cost = 4, gamma = 1 / ncol(Xtr), probability = TRUE, class.weights = w / mean(w))
  pm(attr(predict(f, Xte, probability = TRUE), "probabilities"), levels(ytr)) }
fit_rf <- function(Xtr, ytr, Xte) { w <- 1 / table(ytr); f <- ranger(x = as.data.frame(Xtr), y = ytr, probability = TRUE, num.trees = 500, class.weights = as.numeric(w / mean(w)), mtry = max(2, floor(sqrt(ncol(Xtr)))))
  pm(predict(f, as.data.frame(Xte))$predictions, levels(ytr)) }
fit_knn <- function(Xtr, ytr, Xte, k = 5) { sc <- colMeans(Xtr); ss <- apply(Xtr, 2, sd); Z <- scale(Xtr, sc, ss); Zt <- scale(Xte, sc, ss); lv <- levels(ytr); pri <- 1 / table(ytr)
  t(apply(Zt, 1, function(z) { dd <- sqrt(colSums((t(Z) - z)^2)); nn <- order(dd)[1:k]; v <- tapply(as.numeric(pri[as.character(ytr[nn])]), factor(ytr[nn], levels = lv), sum); v[is.na(v)] <- 0; (v + 1e-3) / sum(v + 1e-3) })) }
MODELS <- list(LDA = fit_lda, ridge = fit_ridge, SVM = fit_svm, RF = fit_rf, kNN = fit_knn)

metrics <- function(P, y) { lv <- levels(y); cls <- factor(lv[max.col(P, ties.method = "first")], levels = lv)
  rec <- sapply(lv, function(l) mean(cls[y == l] == l)); prec <- sapply(lv, function(l) { n <- sum(cls == l); if (n == 0) 0 else sum(cls == l & y == l) / n })
  f1 <- ifelse(rec + prec == 0, 0, 2 * rec * prec / (rec + prec)); pt <- P[cbind(seq_along(y), as.integer(y))]
  c(acc = mean(cls == y), bacc = mean(rec), f1 = mean(f1), logloss = -mean(log(pmax(pt, 1e-6)))) }
strat_folds <- function(y, K) { f <- integer(length(y)); for (l in levels(y)) { i <- which(y == l); f[i] <- sample(rep(1:K, length.out = length(i))) }; f }

run_target <- function(nome, idx, y, feats = names(FEAT), reps = 3, K = 5) {
  y <- droplevels(y); lv <- levels(y); cat(sprintf("\n########## %s | n=%d | classes=%d (%s) | chance bacc=%.3f | majority acc=%.3f\n", nome, length(y), length(lv), paste(lv, table(y), collapse = ", "), 1 / length(lv), max(table(y)) / length(y)))
  res <- list(); allP <- list()
  for (ft in feats) for (mn in c(names(MODELS), "ENSEMBLE")) {
    mt <- matrix(NA, reps, 4, dimnames = list(NULL, c("acc", "bacc", "f1", "logloss"))); Pbest <- NULL
    for (r in 1:reps) { fo <- strat_folds(y, K); P <- matrix(NA, length(y), length(lv), dimnames = list(NULL, lv)); Pm <- list()
      for (f in 1:K) { te <- fo == f; Xtr <- FEAT[[ft]][idx[!te], , drop = FALSE]; Xte <- FEAT[[ft]][idx[te], , drop = FALSE]
        if (mn == "ENSEMBLE") { ps <- lapply(c("LDA", "ridge", "SVM", "RF"), function(k) tryCatch(MODELS[[k]](Xtr, y[!te], Xte), error = function(e) NULL)); ps <- Filter(Negate(is.null), ps); P[te, ] <- Reduce(`+`, ps) / length(ps)
        } else P[te, ] <- tryCatch(MODELS[[mn]](Xtr, y[!te], Xte), error = function(e) matrix(1 / length(lv), sum(te), length(lv))) }
      mt[r, ] <- metrics(P, y); if (r == 1) Pbest <- P }
    res[[paste(ft, mn)]] <- c(colMeans(mt), bacc_sd = sd(mt[, 2])); allP[[paste(ft, mn)]] <- Pbest }
  tb <- as.data.frame(do.call(rbind, res)); tb$modelo <- sub("^\\S+ ", "", rownames(tb)); tb$atributos <- sub(" (LDA|ridge|SVM|RF|kNN|ENSEMBLE)$", "", rownames(tb)); rownames(tb) <- NULL
  tb <- tb[order(-tb$bacc), c("atributos", "modelo", "acc", "bacc", "bacc_sd", "f1", "logloss")]; print(head(tb, 10), digits = 3, row.names = FALSE)
  cat("\nbest by features (bacc):\n"); print(sapply(feats, function(ft) max(tb$bacc[tb$atributos == ft])), digits = 3)
  cat("best by model (bacc):\n"); print(tapply(tb$bacc, tb$modelo, max), digits = 3)
  invisible(list(tab = tb, P = allP, y = y))
}

ok_ord <- which(m$ordem %in% names(which(table(m$ordem) >= 8)))
T1 <- run_target("ORDER", ok_ord, factor(m$ordem[ok_ord]))
fam_ok <- names(which(table(m$familia) >= 6)); ok_fam <- which(m$familia %in% fam_ok)
T2 <- run_target("FAMILY (>=6 spec., all orders)", ok_fam, factor(m$familia[ok_fam]))
for (o in c("Phacopida", "Proetida")) { i <- which(m$ordem %in% o & !is.na(m$familia)); fo <- names(which(table(m$familia[i]) >= 5)); i <- i[m$familia[i] %in% fo]
  assign(paste0("T_", o), run_target(paste("FAMILY within", o), i, factor(m$familia[i]), feats = c("PC30", "regional", "PC30+regional"))) }
ok_per <- which(!is.na(m$periodo)); T5 <- run_target("PERIOD", ok_per, factor(as.character(m$periodo[ok_per])), feats = c("PC30", "PC30+regional"))
saveRDS(list(T1 = T1, T2 = T2, Tphac = T_Phacopida, Tproe = T_Proetida, T5 = T5), paste0(dir, "benchmark.rds"))
