# 27_representativeness_selectivity.R
# (A) is TriloMorph a representative sample of PBDB taxonomic diversity in each stage?
# (B) are extinctions at each stage boundary selective on the taxonomic hierarchy (NRI/NTI via taxodist distances)?
# (C) ... and on shape (TriloMorph), beyond what taxonomy already explains?
suppressPackageStartupMessages(library(taxodist)); set.seed(27); dir <- "analysis/"
B <- readRDS(paste0(dir, "pbdb_prepared.rds")); rng <- B$rng; st <- B$estagios; Dm <- as.matrix(B$D_path); L <- B$L
rr <- rng[rng$genus %in% rownames(Dm), ]

# ---- functions: taxonomic-structure statistics (equivalent to taxo_ses; validated below)
mpd  <- function(ix) { w <- Dm[ix, ix, drop = FALSE]; mean(w[lower.tri(w)]) }
mntd <- function(ix) { w <- Dm[ix, ix, drop = FALSE]; diag(w) <- Inf; mean(apply(w, 1, min)) }
ses <- function(obs_ix, pool_ix, fun, n = 2000) { k <- length(obs_ix); o <- fun(obs_ix)
  nul <- replicate(n, fun(pool_ix[sample.int(length(pool_ix), k)])); c(obs = o, nulo = mean(nul), z = (o - mean(nul)) / sd(nul), p_agrup = (1 + sum(nul <= o)) / (n + 1), p_disp = (1 + sum(nul >= o)) / (n + 1)) }

# ---- validation against the package's taxo_ses() (any one stage)
s0 <- which(st$interval_name == "Katian"); pool0 <- rr$genus[rr$fad <= s0 & rr$lad >= s0]; vit0 <- rr$genus[rr$lad == s0]
set.seed(1); r_pkg <- taxo_ses(vit0, d = B$D_path, pool = pool0, n_iter = 999, progress = FALSE)
set.seed(1); r_meu <- ses(match(vit0, rownames(Dm)), match(pool0, rownames(Dm)), mpd, 999)
cat("Katian validation (n victims =", length(vit0), "): taxo_ses NRI =", round(r_pkg$NRI, 2), "| my NRI =", round(-r_meu["z"], 2), "\n")

# ---- (A) representativeness of TriloMorph
dd <- readRDS(paste0(dir, "aligned.rds")); m <- dd$meta
gen_m <- trimws(m$taxonomy.genus); gen_m[gen_m == "Parabolina (Neoparabolina)"] <- "Parabolina"
tm <- unique(gen_m[!is.na(m$ordem)]); tm <- tm[tm %in% rr$genus]
ord_pbdb <- setNames(sub("^$", NA, B$oc$order[match(rr$genus, B$oc$genus)]), rr$genus)
ordem_tm <- tapply(m$ordem, gen_m, function(x) x[1])
A <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) {
  pool <- rr$genus[rr$fad <= s & rr$lad >= s]; a <- intersect(pool, tm)
  if (length(a) < 10) return(NULL)
  pi <- match(pool, rownames(Dm)); ai <- match(a, rownames(Dm))
  r1 <- ses(ai, pi, mpd, 1000); r2 <- ses(ai, pi, mntd, 1000)
  # composition by order: total variation distance between the sample and the pool
  op <- table(factor(ord_pbdb[pool], levels = unique(na.omit(ord_pbdb)))) / sum(!is.na(ord_pbdb[pool])); oa <- table(factor(ord_pbdb[a], levels = names(op))) / sum(!is.na(ord_pbdb[a]))
  tvd <- 0.5 * sum(abs(op - oa))
  nul <- replicate(1000, { x <- sample(pool, length(a)); 0.5 * sum(abs(op - table(factor(ord_pbdb[x], levels = names(op))) / sum(!is.na(ord_pbdb[x])))) })
  data.frame(estagio = st$interval_name[s], t_ma = st$t_age[s], pool = length(pool), n_tm = length(a), cobertura = round(length(a) / length(pool), 2),
             NRI = round(-r1["z"], 2), p_NRI_menor = r1["p_disp"], NTI = round(-r2["z"], 2), TVD_ordem = round(tvd, 3), TVD_nulo = round(mean(nul), 3), p_TVD = (1 + sum(nul >= tvd)) / 1001)
}))
rownames(A) <- NULL; cat("\n== (A) Representativeness of TriloMorph (NRI>0: sample more clustered than the pool; TVD: deviation in composition by order) ==\n"); print(A, row.names = FALSE)

# ---- (B) taxonomic selectivity of extinctions
sel_tax <- function(filtro) do.call(rbind, lapply(seq_len(nrow(st)), function(s) {
  d0 <- rr[filtro(rr), ]; pool <- d0$genus[d0$fad <= s & d0$lad >= s]; vit <- d0$genus[d0$lad == s]
  if (length(vit) < 12 || length(pool) < 30) return(NULL)
  pi <- match(pool, rownames(Dm)); vi <- match(vit, rownames(Dm))
  r1 <- ses(vi, pi, mpd, 2000); r2 <- ses(vi, pi, mntd, 2000)
  data.frame(estagio = st$interval_name[s], t_ma = st$t_age[s], pool = length(pool), vitimas = length(vit), perda = round(length(vit) / length(pool), 2),
             NRI = round(-r1["z"], 2), p_agrup = r1["p_agrup"], NTI = round(-r2["z"], 2), p_agrup_nti = r2["p_agrup"])
}))
Bt_all <- sel_tax(function(d) rep(TRUE, nrow(d)))
Bt_n2  <- sel_tax(function(d) d$n_est >= 2)
for (nm in c("Bt_all", "Bt_n2")) { x <- get(nm); x$q_BH <- p.adjust(x$p_agrup, "BH"); assign(nm, x) }
cat("\n== (B) Taxonomic selectivity: ALL genera ==\n"); print(Bt_all, row.names = FALSE)
cat("\n== (B') same, only genera with >= 2 stages (reduces singleton effect) ==\n"); print(Bt_n2, row.names = FALSE)

# which orders lose most at each boundary with a signal (observed/expected)
ord_of <- ord_pbdb
oe <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) { pool <- rr$genus[rr$fad <= s & rr$lad >= s]; vit <- rr$genus[rr$lad == s]; if (length(vit) < 12) return(NULL)
  tp <- table(ord_of[pool]); tv <- table(factor(ord_of[vit], levels = names(tp))); e <- tp / sum(tp) * sum(tv)
  data.frame(estagio = st$interval_name[s], ordem = names(tp), n_pool = as.integer(tp), vit_obs = as.integer(tv), vit_esp = round(as.numeric(e), 1), razao = round(as.numeric(tv / e), 2)) }))
saveRDS(oe, paste0(dir, "selectivity_orders.rds"))

# ---- (C) morphological selectivity (TriloMorph), conditioned on taxonomy
source("analysis/00_models.R"); D <- carregar_dados(); S <- D$S[, 1:30]
gm <- gen_m[match(rownames(S), rownames(D$m))]; if (any(is.na(gm))) gm <- gen_m
G <- rowsum(S, gm) / as.vector(table(gm)[rownames(rowsum(S, gm))]); G <- G[rownames(G) %in% rr$genus, ]
og <- ordem_tm[rownames(G)]; fg <- tapply(m$familia, gen_m, function(x) x[1])[rownames(G)]
DG <- as.matrix(dist(G))
r_g <- rr[match(rownames(G), rr$genus), ]
estat <- function(v, ix) { vi <- which(v); si <- which(!v)
  c(m1 = mean(DG[vi, vi][lower.tri(DG[vi, vi])]), m2 = sqrt(sum((colMeans(G[vi, , drop = FALSE]) - colMeans(G[si, , drop = FALSE]))^2))) }
perm_estrato <- function(v, estrato) { out <- v; for (e in unique(estrato)) { ii <- which(estrato == e); out[ii] <- sample(v[ii]) }; out }
C <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) {
  ok <- r_g$fad <= s & r_g$lad >= s; ok[is.na(ok)] <- FALSE; v <- (r_g$lad == s)[ok]; v[is.na(v)] <- FALSE
  if (sum(v) < 6 || sum(!v) < 6) return(NULL)
  Gs <- G[ok, , drop = FALSE]; ds <- as.matrix(dist(Gs)); o <- fg[ok]; od <- og[ok]
  f <- function(vv) { vi <- which(vv); si <- which(!vv); c(mean(ds[vi, vi][lower.tri(ds[vi, vi])]), sqrt(sum((colMeans(Gs[vi, , drop = FALSE]) - colMeans(Gs[si, , drop = FALSE]))^2))) }
  ob <- f(v)
  nulo <- function(estr) { sims <- t(replicate(2000, f(if (is.null(estr)) sample(v) else perm_estrato(v, estr)))); z <- (ob - colMeans(sims)) / apply(sims, 2, sd)
    c(z, (1 + sum(sims[, 1] <= ob[1])) / 2001, (1 + sum(sims[, 2] >= ob[2])) / 2001) }
  a <- nulo(NULL); b <- nulo(od); cc <- nulo(o)
  data.frame(estagio = st$interval_name[s], n_vit = sum(v), n_pool = sum(ok), z_agrup_livre = round(a[1], 2), p_agrup_livre = a[3], z_desloc_livre = round(a[2], 2), p_desloc_livre = a[4],
             z_agrup_ordem = round(b[1], 2), p_agrup_ordem = b[3], z_desloc_ordem = round(b[2], 2), p_desloc_ordem = b[4], z_agrup_fam = round(cc[1], 2), p_agrup_fam = cc[3], z_desloc_fam = round(cc[2], 2), p_desloc_fam = cc[4])
}))
cat("\n== (C) Morphological selectivity (m1: clustering of victims in shape; m2: centroid displacement). free | conditioned on order | on family ==\n"); print(C, row.names = FALSE)
st_comb <- function(z) { z <- z[is.finite(z)]; z <- ifelse(z > 3.5, 3.5, ifelse(z < -3.5, -3.5, z)); c(z_comb = sum(z) / sqrt(length(z)), p = pnorm(sum(z) / sqrt(length(z)), lower.tail = FALSE), n_eventos = length(z)) }
cat("\nCombined (Stouffer) clustering: free", round(st_comb(-C$z_agrup_livre), 2), "| order", round(st_comb(-C$z_agrup_ordem), 2), "| family", round(st_comb(-C$z_agrup_fam), 2), "\n")
cat("Combined (Stouffer) displacement: free", round(st_comb(C$z_desloc_livre), 2), "| order", round(st_comb(C$z_desloc_ordem), 2), "| family", round(st_comb(C$z_desloc_fam), 2), "\n")
saveRDS(list(A = A, Bt_all = Bt_all, Bt_n2 = Bt_n2, C = C, oe = oe), paste0(dir, "results_representativeness_selectivity.rds"))
