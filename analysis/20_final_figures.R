# 20_final_figures.R -- final figures 5-7 (TikZ output)
suppressPackageStartupMessages(library(geomorph))
source("analysis/00_figures.R")
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; S <- gm.prcomp(d$coords)$x; ap <- readRDS(paste0(dir, "applications.rds"))
cor_ord <- c(Asaphida = "#E69F00", Corynexochida = "#56B4E9", Lichida = "#999999", Odontopleurida = "#CC79A7", Olenida = "#009E73", Phacopida = "#0072B2", Proetida = "#D55E00")
g <- trimws(m$taxonomy.genus)
ital <- function(x) paste0("\\textit{", x, "}")

# Fig 5: genera without a label, predicted from shape
fig_open("fig5_predictions", 6.5, 5.2); par(mar = c(3.2, 3.2, 1.8, 0.5), mgp = c(2, 0.6, 0), cex.axis = 0.8, cex.lab = 0.9, cex.main = 0.9)
plot(S[, 1], S[, 2], asp = 1, pch = 16, col = adjustcolor(ifelse(is.na(m$ordem), NA, cor_ord[m$ordem]), .35), cex = 0.8, ylim = range(S[, 2]) + c(0, 0.07), xlab = "PC1", ylab = "PC2", main = "Genera without an order in the PBDB, predicted from shape")
res <- ap$res; k <- match(res$id, m$ID)
points(S[k, 1], S[k, 2], pch = ifelse(res$p_ordem >= .8 & !res$fora_dist, 24, 25), bg = cor_ord[res$ordem_prev], col = "black", cex = 1, lwd = 1)
conf <- res$p_ordem >= .8 & !res$fora_dist
label_repel(S[k[conf], 1], S[k[conf], 2], ital(res$genero[conf]), cex = .45)
legend("topright", c(names(cor_ord)[-3], "predicted ($p\\geq 0.8$)", "uncertain / out of range"), pch = c(rep(16, 6), 24, 25), col = c(cor_ord[-3], "black", "black"), pt.bg = NA, cex = .7, bty = "n"); fig_close()

# Fig 6: coverage x accuracy
curva <- function(P, y) { lv <- colnames(P); cls <- lv[max.col(P)]; conf <- apply(P, 1, max); ok <- cls == as.character(y); q <- seq(1, .3, by = -.05)
  data.frame(cob = q, acc = sapply(q, function(qq) mean(ok[conf >= quantile(conf, 1 - qq) - 1e-12]))) }
co <- curva(ap$P_ord, ap$y_ord); cf <- curva(ap$P_fam, ap$y_fam)
fig_open("fig6_coverage_accuracy", 4.6, 3.8); par(mar = c(3.4, 3.4, 1.8, 0.5), mgp = c(2, 0.6, 0), cex.axis = 0.8, cex.lab = 0.9, cex.main = 0.9)
plot(100 * co$cob, co$acc, type = "b", pch = 16, col = "#0072B2", ylim = c(.75, 1), xlab = "coverage (\\% of specimens with an answer)", ylab = "accuracy of the answers given", main = "Classification with abstention (out-of-sample CV)")
lines(100 * cf$cob, cf$acc, type = "b", pch = 17, col = "#D55E00"); abline(h = .95, lty = 3, col = "grey60")
legend("bottomleft", c("order (6 classes)", "family (12 classes)"), col = c("#0072B2", "#D55E00"), pch = c(16, 17), bty = "n", cex = 0.8); fig_close()

# Fig 7: Odontopleurida x Lichida dispute
tax <- ap$tax; ord_tx <- tax$ord_tx[match(g, tax$g)]
disp <- which(m$ordem %in% "Odontopleurida" & ord_tx %in% "Lichida"); lich <- which(m$ordem %in% "Lichida"); ole <- which(m$ordem %in% "Olenida")
fig_open("fig7_odonto_lichida", 5.4, 4.6); par(mar = c(3.2, 3.2, 1.8, 0.5), mgp = c(2, 0.6, 0), cex.axis = 0.8, cex.lab = 0.9, cex.main = 0.9)
plot(S[, 1], S[, 2], asp = 1, pch = 16, col = "grey85", cex = 0.8, xlab = "PC1", ylab = "PC2", main = "Odontopleurida $\\times$ Lichida dispute")
points(S[ole, 1:2], pch = 16, cex = 0.8, col = adjustcolor("#009E73", .5)); points(S[lich, 1], S[lich, 2], pch = 15, col = "#555555", cex = 1.2); points(S[disp, 1], S[disp, 2], pch = 17, col = "#CC79A7", cex = 1.2)
dl <- c(disp, lich); label_repel(S[dl, 1], S[dl, 2], ital(g[dl]), cex = .5)
legend("topright", c("Lichida (PBDB and Taxonomicon)", "disputed (PBDB: Odontopleurida; Tax.: Lichida)", "Olenida"), pch = c(15, 17, 16), col = c("#555555", "#CC79A7", adjustcolor("#009E73", .6)), bty = "n", cex = .65); fig_close()
cat("ok\n")
