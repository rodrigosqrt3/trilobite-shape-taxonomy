# 11_trend_within.R -- does the within-order trend survive taxonomic control (taxodist, family/superfamily)?
suppressPackageStartupMessages({library(geomorph); library(vegan)})
set.seed(11)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords
dp <- as.matrix(readRDS(paste0(dir, "lineages.rds"))$dp)
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
for (o in c("Phacopida", "Proetida")) {
  i <- which(m$ordem %in% o & g %in% rownames(dp) & !is.na(m$age))
  X <- two.d.array(A[, , i]); gg <- g[i]; Dsh <- dist(X); Dag <- dist(m$age[i]); Dtx <- as.dist(dp[gg, gg])
  cat(sprintf("\n%s (n=%d, %d families, %d taxonomic distance values)\n", o, length(i), length(unique(m$familia[i])), length(unique(round(as.vector(Dtx), 4)))))
  a <- mantel(Dsh, Dag, method = "spearman", permutations = 999)
  b <- mantel(Dsh, Dtx, method = "spearman", permutations = 999)
  p <- mantel.partial(Dsh, Dag, Dtx, method = "spearman", permutations = 999)
  cat(sprintf("  shape~age: r=%.3f (p=%.3f) | shape~taxonomy: r=%.3f (p=%.3f) | shape~age|taxonomy: r=%.3f (p=%.3f)\n", a$statistic, a$signif, b$statistic, b$signif, p$statistic, p$signif))
  # alternative: family as a factor (procD.lm, age last, type I)
  fam <- factor(m$familia[i]); keep <- fam %in% names(which(table(fam) >= 3)); gdf <- geomorph.data.frame(shape = A[, , i][, , keep], fam = droplevels(fam[keep]), age = m$age[i][keep] / 100)
  f <- procD.lm(shape ~ fam + age, data = gdf, iter = 999, print.progress = FALSE, SS.type = "I"); tb <- f$aov.table
  cat(sprintf("  procD.lm shape ~ family + age (families with >=3 genera, n=%d): R2 family=%.3f | R2 age=%.3f, p=%.3f\n", sum(keep), tb["fam", "Rsq"], tb["age", "Rsq"], tb["age", "Pr(>F)"]))
}
