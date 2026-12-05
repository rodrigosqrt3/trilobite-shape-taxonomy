# 34_data_figures.R -- figures that show the DATA (from the coordinates only; no third-party photos):
# fig10 landmark/semilandmark template, fig11 mean cephalon per order, fig12 gallery of shapes in morphospace
set.seed(34); source("analysis/00_models.R"); source("analysis/00_figures.R"); D <- carregar_dados(); A <- D$A; m <- D$m; S <- D$S
reg <- rep(c("LM", "CV1", "CV2", "CV3", "CV4"), c(16, 12, 20, 20, 20))
col_reg <- c(LM = "#222222", CV1 = "#1b9e77", CV2 = "#d95f02", CV3 = "#7570b3", CV4 = "#e7298a")
nom_reg <- c(LM = "16 landmarks", CV1 = "glabella (12)", CV2 = "facial suture (20)", CV3 = "anterior margin (20)", CV4 = "posterior margin (20)")
cores_ord <- c(Phacopida = "#1b6ca8", Proetida = "#d1495b", Olenida = "#edae49", Corynexochida = "#2a9d8f", Odontopleurida = "#7b4ea3", Asaphida = "#6c757d", Lichida = "#8c564b")
# orientation: Procrustes leaves rotation arbitrary; rotate everything so the sagittal axis (LM1 anterior -> LM4 posterior) is vertical, anterior at the top.
# The landmarks cover only half of the cephalon; for display, mirror about each specimen's axis (the analysis uses only the digitised half).
M0 <- apply(A, c(1, 2), mean); v <- M0[4, ] - M0[1, ]; fi <- -pi / 2 - atan2(v[2], v[1]); Rot <- matrix(c(cos(fi), -sin(fi), sin(fi), cos(fi)), 2)   # X %*% Rot rotates the points by +fi
for (i in seq_len(dim(A)[3])) A[, , i] <- A[, , i] %*% Rot
if (mean(A[5:16, 1, ]) < mean(A[1:4, 1, ])) A[, 1, ] <- -A[, 1, ]          # digitised half always on the right of the axis
espelha <- function(X) { x0 <- mean(X[1:4, 1]); Y <- X; Y[, 1] <- 2 * x0 - X[, 1]; Y }
outras <- setdiff(unique(na.omit(m$ordem)), names(cores_ord)); cores_ord <- c(cores_ord, setNames(rep("grey50", length(outras)), outras))
desenha <- function(X, lw = 1.6, pt = 0.8, rotulos = FALSE, cor = NULL, espelho = TRUE) {
  if (espelho) { Y <- espelha(X); for (r in c("CV4", "CV3", "CV2", "CV1")) { j <- which(reg == r); lines(Y[j, 1], Y[j, 2], col = adjustcolor(if (is.null(cor)) col_reg[[r]] else cor, .35), lwd = lw, lty = 1) } }
  for (r in c("CV4", "CV3", "CV2", "CV1")) { j <- which(reg == r); lines(X[j, 1], X[j, 2], col = if (is.null(cor)) col_reg[[r]] else cor, lwd = lw) }
  points(X[reg == "LM", 1], X[reg == "LM", 2], pch = 19, cex = pt, col = if (is.null(cor)) "black" else cor)
  if (rotulos) text(X[1:16, 1], X[1:16, 2], 1:16, pos = 3, cex = .6, offset = .35) }
media <- function(idx) apply(A[, , idx, drop = FALSE], c(1, 2), mean)
lim <- function(X, f = 1.12) { r <- apply(X, 2, range); c(mean(r[, 1]) + c(-1, 1) * diff(r[, 1]) / 2 * f, mean(r[, 2]) + c(-1, 1) * diff(r[, 2]) / 2 * f) }

# ---- fig10: template
X <- media(which(m$ordem == "Phacopida")); l <- lim(rbind(X, espelha(X)), 1.12)
fig_open("fig10_template", width = 5.2, height = 4.2); par(mar = c(1.2, .5, 2.2, .5), cex.main = .95)
plot(NA, xlim = l[1:2], ylim = l[3:4], asp = 1, axes = FALSE, xlab = "", ylab = "", main = "Cephalon template: 16 landmarks + 4 curves (88 points)")
desenha(X, lw = 2, pt = 1, rotulos = TRUE); for (r in c("CV1", "CV2", "CV3", "CV4")) { j <- which(reg == r); points(X[j, 1], X[j, 2], pch = 21, bg = "white", col = col_reg[[r]], cex = .45) }
legend("topright", nom_reg, col = col_reg, lwd = c(NA, 2, 2, 2, 2), pch = c(19, 21, 21, 21, 21), pt.bg = "white", bty = "n", cex = .75)
mtext("mean shape of Phacopida ($n=115$), after Procrustes with sliding semilandmarks", 1, 0, cex = .65); fig_close()

# ---- fig11: mean cephalon per order
ord <- names(which(table(m$ordem) >= 4)); ord <- ord[order(-table(m$ordem)[ord])]
fig_open("fig11_order_means", width = 6.5, height = 3.4); par(mfrow = c(2, 4), mar = c(.3, .3, 1.8, .3), cex.main = .9)
Xall <- lapply(ord, function(o) media(which(m$ordem == o))); l <- lim(do.call(rbind, c(Xall, lapply(Xall, espelha))), 1.08)
for (k in seq_along(ord)) { plot(NA, xlim = l[1:2], ylim = l[3:4], asp = 1, axes = FALSE, xlab = "", ylab = "", main = sprintf("%s ($n=%d$)", ord[k], sum(m$ordem == ord[k], na.rm = TRUE)), col.main = cores_ord[[ord[k]]])
  desenha(Xall[[k]], lw = 2, pt = .8, cor = cores_ord[[ord[k]]]) }
plot.new(); text(.5, .5, "mean shape per order\n(same scale)", cex = .9, col = "grey40"); fig_close()

# ---- fig12: gallery of shapes in morphospace (PC1 x PC2)
ok <- !is.na(m$ordem); pc <- S[, 1:2]; km <- kmeans(pc[ok, ], 15, nstart = 20); idx <- which(ok)
med <- sapply(1:15, function(k) idx[which.min(rowSums((pc[ok, , drop = FALSE] - matrix(km$centers[k, ], sum(ok), 2, byrow = TRUE))^2))])
med <- unique(med); esc <- 0.55 * min(diff(range(pc[, 1])), diff(range(pc[, 2]))) / 4   # drawing size
fig_open("fig12_morphospace_gallery", width = 6.5, height = 5); par(mar = c(3.2, 3.4, 2.2, .8), mgp = c(2.1, .7, 0), cex.axis = .8, cex.lab = .9, cex.main = .95)
plot(pc[ok, ], pch = 19, col = adjustcolor(cores_ord[m$ordem[ok]], .35), cex = .6, xlab = "shape PC1", ylab = "shape PC2", asp = 1, main = "Gallery of shapes in morphospace (each drawing is a real cephalon)")
rg <- max(apply(A[, , med], 3, function(X) max(apply(X, 2, function(v) diff(range(v))))))
for (i in med) { X <- A[, , i]; Y <- espelha(X); ctr <- colMeans(rbind(X, Y)); f <- 0.16 * diff(range(pc[, 1])) / (2 * rg)
  X <- sweep(sweep(X, 2, ctr) * f, 2, pc[i, ], "+"); Y <- sweep(sweep(Y, 2, ctr) * f, 2, pc[i, ], "+")
  for (r in c("CV4", "CV3", "CV2", "CV1")) { j <- which(reg == r); lines(X[j, 1], X[j, 2], col = cores_ord[[m$ordem[i]]], lwd = 1.1); lines(Y[j, 1], Y[j, 2], col = adjustcolor(cores_ord[[m$ordem[i]]], .5), lwd = 1.1) } }
legend("bottomright", names(cores_ord)[names(cores_ord) %in% m$ordem], col = cores_ord[names(cores_ord) %in% m$ordem], pch = 19, bty = "n", cex = .75); fig_close()
cat("ok; specimens in the gallery:", length(med), "\n")
