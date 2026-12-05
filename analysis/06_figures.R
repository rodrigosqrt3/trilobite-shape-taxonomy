# 06_figures.R -- robustness check (leave-reference-out) + figures 1, 3 and 4 (TikZ output)
suppressPackageStartupMessages({library(geomorph); library(randomForest)})
source("analysis/00_figures.R")
set.seed(1)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); A <- d$coords; rl <- readRDS(paste0(dir, "clock.rds")); m <- rl$m; S <- rl$S
cl <- readRDS(paste0(dir, "classif.rds"))
cor_ord <- c(Asaphida = "#E69F00", Corynexochida = "#56B4E9", Lichida = "#999999", Odontopleurida = "#CC79A7", Olenida = "#009E73", Phacopida = "#0072B2", Proetida = "#D55E00")
r2 <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

# ---- robustness: leave the image REFERENCE out (the same paper is never in both training and test)
ref <- trimws(tolower(m$ref.pic)); ref[is.na(ref)] <- paste0("sem_ref", seq_len(sum(is.na(ref))))
cvref <- function(idx) { g <- ref[idx]; pr <- rep(NA, length(idx))
  for (f in unique(g)) { te <- g == f; if (all(te)) next
    rf <- randomForest(S[idx[!te], 1:20], m$age[idx[!te]], ntree = 300); pr[te] <- predict(rf, S[idx[te], 1:20]) }
  pr }
okc <- which(!is.na(m$age)); cat("distinct references:", length(unique(ref[okc])), "| largest reference:", max(table(ref[okc])), "specimens\n")
p <- cvref(okc); k <- !is.na(p); cat("overall, leave-ref-out: R2 =", round(r2(m$age[okc][k], p[k]), 3), "\n")
for (o in c("Phacopida", "Proetida")) { i <- okc[m$ordem[okc] %in% o]; pr <- cvref(i); k <- !is.na(pr)
  cat(sprintf("  %-10s leave-ref-out R2 = %.3f (n=%d, %d refs)\n", o, r2(m$age[i][k], pr[k]), sum(k), length(unique(ref[i])))) }

# ---- Fig 1: morphospace
fig_open("fig1_morphospace", 6.5, 3.4); par(mfrow = c(1, 2), mar = c(3.2, 3.2, 1.8, 0.5), mgp = c(2, 0.6, 0), cex.axis = 0.8, cex.lab = 0.9, cex.main = 0.9)
pcv <- apply(S, 2, var); pcv <- round(100 * pcv / sum(pcv), 1)
plot(S[, 1], S[, 2], asp = 1, pch = 21, bg = adjustcolor(cor_ord[m$ordem], .85), col = "white", cex = 0.9,
     xlab = paste0("PC1 (", pcv[1], "\\%)"), ylab = paste0("PC2 (", pcv[2], "\\%)"), main = "Cephalon morphospace by order")
points(S[is.na(m$ordem), 1:2], pch = 4, col = "grey60", cex = .5)
legend("bottomright", names(cor_ord), pt.bg = cor_ord, pch = 21, col = "white", cex = .65, pt.cex = 1, bty = "n")
cp <- c(Cambrian = "#440154", Ordovician = "#3B528B", Silurian = "#21908C", Devonian = "#5DC863", Carboniferous = "#FDE725")
plot(S[, 1], S[, 2], asp = 1, pch = 21, bg = cp[as.character(m$periodo)], col = "white", cex = 0.9, xlab = paste0("PC1 (", pcv[1], "\\%)"), ylab = paste0("PC2 (", pcv[2], "\\%)"), main = "Same space, by period")
legend("bottomright", c("Cambrian", "Ordovician", "Silurian", "Devonian", "Carboniferous"), pt.bg = cp, pch = 21, col = "white", cex = .65, pt.cex = 1, bty = "n"); fig_close()

# ---- Fig 3: confusion matrix (LOO-LDA, row-normalised)
tb <- table(real = cl$y, previsto = cl$r0$cls); tn <- tb / rowSums(tb)
fig_open("fig3_confusion", 4.6, 4.2); par(mar = c(6, 6.2, 2, 0.5), mgp = c(2, 0.6, 0))
image(1:ncol(tn), 1:nrow(tn), t(tn[nrow(tn):1, ]), col = hcl.colors(20, "Blues 3", rev = TRUE), axes = FALSE, xlab = "", ylab = "", main = "Order predicted from shape (LOO-LDA)", cex.main = 0.9)
axis(1, 1:ncol(tn), colnames(tn), las = 2, cex.axis = .8); axis(2, 1:nrow(tn), rev(rownames(tn)), las = 2, cex.axis = .8)
mtext("Predicted order", 1, 5, cex = 0.9); mtext("True order", 2, 5.2, cex = 0.9)
for (i in 1:nrow(tn)) for (j in 1:ncol(tn)) text(j, nrow(tn) - i + 1, tb[i, j], col = ifelse(tn[i, j] > .5, "white", "black"), cex = .8); fig_close()

# ---- Fig 4: temporal trend WITHIN order (predicted shape: young vs old)
fig_open("fig4_trend_within_order", 6.5, 2.6); par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
for (o in c("Proetida", "Phacopida")) {
  i <- which(m$ordem %in% o & !is.na(m$age)); sp <- shape.predictor(A[, , i], x = m$age[i], Intercept = TRUE,
        predmin = quantile(m$age[i], .1), predmax = quantile(m$age[i], .9))
  v <- rbind(sp$predmin, sp$predmax); lim <- range(v) * 1.1
  plot(NA, xlim = lim, ylim = lim, asp = 1, axes = FALSE, xlab = "", ylab = "", main = sprintf("%s: predicted shape, %.0f Ma (grey) vs %.0f Ma (colour)", o, quantile(m$age[i], .9), quantile(m$age[i], .1)), cex.main = .7)
  for (cvv in d$curvas) { lines(sp$predmax[cvv, ], col = "grey60", lwd = 1.5); lines(sp$predmin[cvv, ], col = cor_ord[o], lwd = 1.5) }
  points(sp$predmax[1:16, ], pch = 16, col = "grey60", cex = 0.7); points(sp$predmin[1:16, ], pch = 16, col = cor_ord[o], cex = 0.7)
  arrows(sp$predmax[1:16, 1], sp$predmax[1:16, 2], sp$predmin[1:16, 1], sp$predmin[1:16, 2], length = .04, col = "black")
}; fig_close()
cat("figures in", FIG_DIR, "\n")
