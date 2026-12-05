# 19_odonto_lichida.R -- does shape settle the Odontopleurida (PBDB) vs Lichida (Taxonomicon) dispute?
suppressPackageStartupMessages({library(geomorph)})
set.seed(19); dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords; ap <- readRDS(paste0(dir, "applications.rds")); tax <- ap$tax
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
ord_tx <- tax$ord_tx[match(g, tax$g)]
disp <- which(m$ordem %in% "Odontopleurida" & ord_tx %in% "Lichida"); lich <- which(m$ordem %in% "Lichida"); odo_o <- setdiff(which(m$ordem %in% "Odontopleurida"), disp)
cat("disputed (PBDB Odontopleurida / Taxonomicon Lichida):", length(disp), "|", paste(g[disp], collapse = ", "), "\n")
cat("Lichida (PBDB):", length(lich), "|", paste(g[lich], collapse = ", "), " | Taxonomicon order of these:", paste(ord_tx[lich], collapse = ", "), "\n")
cat("Odontopleurida not disputed:", length(odo_o), "|", paste(g[odo_o], collapse = ", "), "\n\n")
X <- two.d.array(A); dist2 <- function(a, b) sqrt(sum((a - b)^2)); cen <- function(i) colMeans(X[i, , drop = FALSE])
# 1. distance between means: disputed x Lichida vs. pairs of established orders
ords <- split(seq_len(nrow(X)), m$ordem); ords <- ords[sapply(ords, length) >= 8 | names(ords) == "Lichida"]
cat("Procrustes distance between group means:\n"); cat(sprintf("  disputed x Lichida:            %.4f\n", dist2(cen(disp), cen(lich))))
for (p in list(c("Proetida", "Phacopida"), c("Olenida", "Phacopida"), c("Olenida", "Proetida"), c("Asaphida", "Proetida"))) cat(sprintf("  %-9s x %-9s:        %.4f\n", p[1], p[2], dist2(cen(ords[[p[1]]]), cen(ords[[p[2]]]))))
# 2. Procrustes ANOVA disputed vs Lichida
i <- c(disp, lich); gdf <- geomorph.data.frame(shape = A[, , i], grp = factor(c(rep("disputed", length(disp)), rep("Lichida", length(lich)))))
f <- procD.lm(shape ~ grp, data = gdf, iter = 9999, print.progress = FALSE); tb <- f$aov.table; cat(sprintf("\nProcD: disputed vs Lichida  R2 = %.3f, p = %.4f (n=%d)\n", tb["grp", "Rsq"], tb["grp", "Pr(>F)"], length(i)))
# 3. cohesion: mean distance within disputed vs between disputed and Lichida (label permutation)
Dm <- as.matrix(dist(X[i, ])); lab <- c(rep(1, length(disp)), rep(2, length(lich)))
stat <- function(l) mean(Dm[l == 1, l == 2]) / mean(Dm[l == 1, l == 1][upper.tri(Dm[l == 1, l == 1])]); obs <- stat(lab); nul <- replicate(9999, stat(sample(lab)))
cat(sprintf("ratio (dist. disputed-Lichida)/(dist. within disputed) = %.2f | null: mean %.2f | p(>=obs) = %.4f\n", obs, mean(nul), mean(nul >= obs)))
# 4. which established order is each disputed genus closest to? (centroids excluding disputed)
cens <- lapply(ords[setdiff(names(ords), "Odontopleurida")], cen); cens$Odontopleurida_undisputed <- if (length(odo_o)) cen(odo_o) else NULL
cat("\nclosest order (by centroid, excluding disputed), per genus:\n")
pr <- sapply(disp, function(k) { dd <- sapply(cens, function(cc) dist2(X[k, ], cc)); names(which.min(dd)) }); print(data.frame(genero = g[disp], mais_proxima = pr, row.names = NULL)); print(table(pr))
# 5. nearest neighbour (1-NN) among ALL labeled excluding the disputed themselves
rest <- setdiff(which(!is.na(m$ordem)), disp); nn <- sapply(disp, function(k) { dd <- sqrt(rowSums((X[rest, ] - matrix(X[k, ], length(rest), ncol(X), byrow = TRUE))^2)); paste(m$ordem[rest][which.min(dd)], g[rest][which.min(dd)]) })
cat("\n1-NN of the disputed (excluding the other disputed):\n"); print(nn)
