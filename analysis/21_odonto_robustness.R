# 21_odonto_robustness.R -- tougher check: Lichida is heterogeneous; are the disputed genera closer to Lichida than a random group?
suppressPackageStartupMessages(library(geomorph))
set.seed(21); dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords; ap <- readRDS(paste0(dir, "applications.rds")); tax <- ap$tax
g <- trimws(m$taxonomy.genus); ord_tx <- tax$ord_tx[match(g, tax$g)]
disp <- which(m$ordem %in% "Odontopleurida" & ord_tx %in% "Lichida"); lich <- which(m$ordem %in% "Lichida")
X <- two.d.array(A); D <- as.matrix(dist(X)); diag(D) <- Inf
cat("1) nearest neighbour of each Lichida (among all other specimens):\n")
for (k in lich) { o <- order(D[k, ])[1:3]; cat(sprintf("  %-12s -> %s\n", g[k], paste(sprintf("%s [%s]", g[o], ifelse(o %in% disp, "DISPUTED", m$ordem[o])), collapse = ", "))) }
cat("\n2) mean distance of each disputed genus to its nearest Lichida, vs. random groups of 8 from the same pool (labeled, no Lichida):\n")
dl <- function(idx) mean(sapply(idx, function(k) min(D[k, lich])))
pool <- setdiff(which(!is.na(m$ordem)), c(lich, disp)); obs <- dl(disp); nul <- replicate(5000, dl(sample(pool, length(disp))))
cat(sprintf("  disputed: %.4f | random: mean %.4f [95%% CI %.4f-%.4f] | p(<=obs) = %.3f\n", obs, mean(nul), quantile(nul, .025), quantile(nul, .975), mean(nul <= obs)))
cat("\n3) same, but random groups restricted to specimens of similar AGE (Silurian-Devonian, 380-440 Ma) -- controls for temporal confounding:\n")
pool2 <- pool[!is.na(m$age[pool]) & m$age[pool] >= 380 & m$age[pool] <= 440]; nul2 <- replicate(5000, dl(sample(pool2, length(disp))))
cat(sprintf("  pool n=%d | random: mean %.4f [95%% CI %.4f-%.4f] | p(<=obs) = %.3f\n", length(pool2), mean(nul2), quantile(nul2, .025), quantile(nul2, .975), mean(nul2 <= obs)))
cat("\n4) rank: for each disputed genus, position of the nearest Lichida among all neighbours:\n")
print(data.frame(genero = g[disp], rank_lichida = sapply(disp, function(k) min(rank(D[k, ])[lich])), n_outros = nrow(D) - 1, row.names = NULL))
