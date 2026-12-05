# 22_convergence_modularity.R
suppressPackageStartupMessages(library(geomorph))
set.seed(22); dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords; X <- two.d.array(A)
od <- which(m$ordem %in% "Odontopleurida"); pool <- which(!is.na(m$ordem) & !(m$ordem %in% "Odontopleurida"))
cat("== A. CONVERGENCE: odontopleurids (n=", length(od), ") x olenids ==\n", sep = "")
D <- as.matrix(dist(X)); nnord <- function(lab) sapply(od, function(k) lab[pool][which.min(D[k, pool])])
obs <- sum(nnord(m$ordem) == "Olenida"); nul <- replicate(9999, { lab <- m$ordem; lab[pool] <- sample(lab[pool]); sum(nnord(lab) == "Olenida") })
cat(sprintf("odontopleurids whose nearest neighbour (excluding Odontopleurida) is Olenida: %d of %d | null (shuffled labels): mean %.2f | p(>=obs) = %.4f\n", obs, length(od), mean(nul), mean(nul >= obs)))
cat("nearest neighbour by order:\n"); print(table(nnord(m$ordem)))
cat(sprintf("median age: Odontopleurida %.0f Ma | Olenida %.0f Ma | difference %.0f Ma (no overlap: youngest Olenida %.0f Ma, oldest Odontopleurida %.0f Ma)\n",
  median(m$age[od], na.rm = TRUE), median(m$age[m$ordem %in% "Olenida"], na.rm = TRUE), median(m$age[m$ordem %in% "Olenida"], na.rm = TRUE) - median(m$age[od], na.rm = TRUE),
  min(m$age[m$ordem %in% "Olenida"], na.rm = TRUE), max(m$age[od], na.rm = TRUE)))
# where is the similarity? distance (per region) from the odontopleurid centroid to each order's centroid
reg <- rep(c("fixed points", "glabella", "suture", "ant. margin", "post. margin"), c(16, 12, 20, 20, 20)); ords <- c("Asaphida", "Corynexochida", "Olenida", "Phacopida", "Proetida")
cat("\ndistance from the Odontopleurida centroid to each order's centroid, by region (smaller = more similar):\n")
tb <- sapply(unique(reg), function(r) { j <- which(reg == r); cols <- c(j, 88 + j); co <- colMeans(X[od, cols]); sapply(ords, function(o) sqrt(sum((co - colMeans(X[m$ordem %in% o, cols, drop = FALSE]))^2))) })
print(round(tb, 3)); cat("closest order by region:", paste(colnames(tb), apply(tb, 2, function(v) names(which.min(v))), sep = "=", collapse = " | "), "\n")

cat("\n== B. MODULARITY: glabella (semilandmarks 17-28) vs periphery (29-88) ==\n")
part <- c(rep("glabella", 12), rep("periphery", 60)); res <- list()
for (o in c("Phacopida", "Proetida", "Olenida")) { i <- which(m$ordem %in% o); mt <- modularity.test(A[17:88, , i], partition.gp = part, CI = FALSE, iter = 999, print.progress = FALSE)
  res[[o]] <- mt; cat(sprintf("%-10s n=%3d  CR = %.3f  p = %.3f\n", o, length(i), mt$CR, mt$P.value)) }
i <- which(!is.na(m$ordem)); mt <- modularity.test(A[17:88, , i], partition.gp = part, CI = FALSE, iter = 999, print.progress = FALSE); cat(sprintf("%-10s n=%3d  CR = %.3f  p = %.3f (all orders pooled: 'between-order' modularity inflated by taxonomy)\n", "all", length(i), mt$CR, mt$P.value))
cmp <- compare.CR(res[["Phacopida"]], res[["Proetida"]], res[["Olenida"]], CR.null = TRUE); print(summary(cmp))
