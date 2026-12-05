# 30_selectivity_figures.R -- fig8 (representativeness + taxonomic selectivity), fig9 (number of PCs vs order accuracy)
source("analysis/00_figures.R")
dir <- "analysis/"; R <- readRDS(paste0(dir, "results_representativeness_selectivity.rds")); Rb <- readRDS(paste0(dir, "selectivity_robustness.rds")); pp <- readRDS(paste0(dir, "few_pcs.rds"))
cor_a <- "#1b6ca8"; cor_b <- "#d1495b"; cinza <- "grey55"
rot <- function(x) x  # stages in chronological order (oldest -> youngest), x axis = index
fig_open("fig8_selectivity", width = 6.5, height = 8)
par(mfrow = c(3, 1), mar = c(5.6, 3.6, 1.8, 3.6), mgp = c(2.3, .7, 0), xpd = FALSE, cex.axis = .75, cex.lab = .85, cex.main = .95)
# (a) representativeness
A <- R$A; x <- seq_len(nrow(A))
plot(x, A$NRI, type = "h", lwd = 4, lend = 1, col = ifelse(A$NRI > 2, cor_b, cinza), xaxt = "n", xlab = "", ylab = "NRI of TriloMorph vs PBDB pool", main = "(a) Taxonomic representativeness of TriloMorph")
abline(h = c(-2, 2), lty = 2, col = "grey70"); axis(1, x, A$estagio, las = 2, cex.axis = .6)
par(new = TRUE); plot(x, A$cobertura * 100, type = "b", pch = 19, cex = .7, col = cor_a, axes = FALSE, xlab = "", ylab = "", ylim = c(0, 60)); axis(4, col = cor_a, col.axis = cor_a); mtext("coverage (\\% of genera)", 4, 2.3, col = cor_a, cex = .75)
# (b) taxonomic selectivity
Bp <- Rb$path; x <- seq_len(nrow(Bp))
plot(x, Bp$NRI_livre, type = "n", ylim = range(c(Bp$NRI_livre, Bp$NRI_cond_ordem)), xaxt = "n", xlab = "", ylab = "NRI of victims ($>0$ = clustered)", main = "(b) Taxonomic selectivity of extinctions")
abline(h = 0, col = "grey70"); abline(h = c(-2, 2), lty = 2, col = "grey80")
segments(x, Bp$NRI_livre, x, Bp$NRI_cond_ordem, col = "grey80")
points(x, Bp$NRI_livre, pch = 19, col = cor_a, cex = ifelse(Bp$p_livre < .01, 1.3, .8)); points(x, Bp$NRI_cond_ordem, pch = 17, col = cor_b, cex = ifelse(Bp$p_cond_ordem < .01, 1.3, .8))
axis(1, x, Bp$estagio, las = 2, cex.axis = .6); legend("topright", c("free (stage genus pool)", "conditioned on order composition"), pch = c(19, 17), col = c(cor_a, cor_b), bty = "n", cex = .7, title = "large symbols: $p<0.01$", title.adj = 1)
# (c) morphological
C <- R$C; x <- seq_len(nrow(C))
plot(x, C$z_desloc_livre, type = "n", ylim = range(c(C$z_desloc_livre, C$z_desloc_ordem, C$z_desloc_fam)), xaxt = "n", xlab = "", ylab = "shape displacement $z$", main = "(c) Morphological selectivity of victims")
abline(h = 0, col = "grey70"); abline(h = c(-2, 2), lty = 2, col = "grey80")
points(x - .15, C$z_desloc_livre, pch = 19, col = cor_a, cex = .9); points(x, C$z_desloc_ordem, pch = 17, col = cor_b, cex = .9); points(x + .15, C$z_desloc_fam, pch = 15, col = "#edae49", cex = .9)
axis(1, x, paste0(C$estagio, " (", C$n_vit, ")"), las = 2, cex.axis = .6); legend("topleft", c("free", "conditioned on order", "conditioned on family"), pch = c(19, 17, 15), col = c(cor_a, cor_b, "#edae49"), bty = "n", cex = .7)
fig_close()

fig_open("fig9_npcs", width = 6.5, height = 4.3); par(mar = c(3.6, 3.8, 2.2, .8), mgp = c(2.4, .7, 0), cex.axis = .8, cex.lab = .9, cex.main = .95)
a <- pp[pp$dados == "whole shape (88 points)", ]; b <- pp[pp$dados == "outline only (margins)", ]
plot(as.numeric(a$k), a$bacc, type = "b", pch = 19, col = cor_a, ylim = c(0, 1), xlab = "number of PCs in the LDA", ylab = "balanced accuracy (order, 6 classes)", main = "Order signal depends on how many PCs are retained")
lines(as.numeric(b$k), b$bacc, type = "b", pch = 17, col = cor_b); abline(h = 1 / 6, lty = 2, col = "grey60"); text(25, 1 / 6 + .04, "chance", col = "grey50", cex = .8)
abline(v = 2, lty = 3, col = "grey60"); text(2.4, .93, "Drage \\& Pates:\nPC1--2 only", adj = 0, cex = .75, col = "grey30")
legend("bottomright", c("whole shape (landmarks + 4 curves)", "outline only (margins)"), pch = c(19, 17), col = c(cor_a, cor_b), bty = "n", cex = .8); fig_close()
