# 10_trend.R -- evolutionary trend of the cephalon controlling for taxonomic relatedness (taxodist)
suppressPackageStartupMessages({library(geomorph); library(vegan); library(taxodist)})
set.seed(7)
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta; A <- d$coords
lin <- readRDS(paste0(dir, "lineages.rds")); dp <- as.matrix(lin$dp)
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
ok <- which(g %in% rownames(dp) & !is.na(m$age) & !is.na(m$ordem))
cat("specimens with lineage, age and order:", length(ok), "\n")
X <- two.d.array(A[, , ok]); gg <- g[ok]; age <- m$age[ok]; ord <- factor(m$ordem[ok]); logCS <- m$logCS[ok]
Dsh <- dist(X); Dtx <- as.dist(dp[gg, gg]); Dag <- dist(age)

cat("\n== 1. Mantel (Spearman, 999 perm) ==\n")
r1 <- mantel(Dsh, Dtx, method = "spearman", permutations = 999); cat(sprintf("shape ~ taxonomic distance (taxodist):   r = %.3f, p = %.3f\n", r1$statistic, r1$signif))
r2 <- mantel(Dsh, Dag, method = "spearman", permutations = 999); cat(sprintf("shape ~ age difference:                  r = %.3f, p = %.3f\n", r2$statistic, r2$signif))
r3 <- mantel.partial(Dsh, Dag, Dtx, method = "spearman", permutations = 999); cat(sprintf("shape ~ age | taxonomy (partial):        r = %.3f, p = %.3f\n", r3$statistic, r3$signif))
r4 <- mantel.partial(Dsh, Dtx, Dag, method = "spearman", permutations = 999); cat(sprintf("shape ~ taxonomy | age (partial):        r = %.3f, p = %.3f\n", r4$statistic, r4$signif))

cat("\n== 2. Trend within each order (procD.lm shape ~ logCS + age, 999 perm) ==\n")
ords <- c("Phacopida", "Proetida"); slope <- list()
for (o in ords) { i <- which(ord == o & !is.na(logCS)); gdf <- geomorph.data.frame(shape = A[, , ok][, , i], age = age[i] / 100, logCS = logCS[i])
  f <- procD.lm(shape ~ logCS + age, data = gdf, iter = 999, print.progress = FALSE, SS.type = "I"); tb <- f$aov.table
  cat(sprintf("%-10s n=%3d  R2(age | size) = %.3f  p = %.3f\n", o, length(i), tb["age", "Rsq"], tb["age", "Pr(>F)"]))
  Y <- two.d.array(gdf$shape); cs <- gdf$logCS; ag <- gdf$age
  slope[[o]] <- coef(lm(Y ~ cs + ag))["ag", ] }
cosn <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
obs <- cosn(slope$Phacopida, slope$Proetida)
# null: shuffle age within each order (independent trends)
nul <- replicate(499, { s <- lapply(ords, function(o) { i <- which(ord == o & !is.na(logCS)); a2 <- sample(age[i] / 100)
  coef(lm(X[i, ] ~ logCS[i] + a2))[3, ] }); cosn(s[[1]], s[[2]]) })
cat(sprintf("\ncosine between trend vectors Phacopida x Proetida = %.3f | null: mean %.3f, 95%% CI [%.3f, %.3f] | p(>=obs) = %.3f\n",
            obs, mean(nul), quantile(nul, .025), quantile(nul, .975), mean(nul >= obs)))

cat("\n== 3. Where is the trend? fraction of the vector's squared norm by region ==\n")
reg <- rep(c("fixed points", "glabella", "suture", "ant. margin", "post. margin"), c(16, 12, 20, 20, 20))
for (o in ords) { s <- slope[[o]]; e <- matrix(s, ncol = 2)  # two.d.array: x1..xp,y1..yp -> reshape
  e <- cbind(s[1:88], s[89:176]); n2 <- rowSums(e^2); cat(sprintf("%-10s", o)); print(round(tapply(n2, reg, sum) / sum(n2), 2)) }
saveRDS(list(slope = slope, obs = obs, nul = nul, ok = ok), paste0(dir, "trend.rds"))
