# 28_selectivity_robustness.R -- is the taxonomic clustering of victims (i) just composition by order, or is there clustering WITHIN orders?
# Is it robust to (ii) another taxodist metric (reciprocal) and (iii) age/sampling error (genera with >= 3 occurrences)?
suppressPackageStartupMessages(library(taxodist)); set.seed(28); dir <- "analysis/"
B <- readRDS(paste0(dir, "pbdb_prepared.rds")); rng <- B$rng; st <- B$estagios
Dp <- as.matrix(B$D_path); Dr <- as.matrix(B$D_rec)
rr <- rng[rng$genus %in% rownames(Dp), ]
ord <- setNames(B$oc$order[match(rr$genus, B$oc$genus)], rr$genus); ord[ord == "" | is.na(ord)] <- "no_order"
fam <- setNames(B$oc$family[match(rr$genus, B$oc$genus)], rr$genus); fam[fam == "" | is.na(fam)] <- "no_family"
mpd <- function(D, ix) { w <- D[ix, ix, drop = FALSE]; mean(w[lower.tri(w)]) }
amostra_estrato <- function(pool, vit, estr) { out <- character(0)   # draws, in each stratum, the same number of genera as the victims have in it
  tv <- table(estr[vit]); for (e in names(tv)) { cand <- pool[estr[pool] == e]; out <- c(out, cand[sample.int(length(cand), min(tv[[e]], length(cand)))]) }; out }
one <- function(s, D, filtro, n = 1500) {
  d0 <- rr[filtro(rr), ]; pool <- d0$genus[d0$fad <= s & d0$lad >= s]; vit <- d0$genus[d0$lad == s]
  if (length(vit) < 12 || length(pool) < 30) return(NULL)
  o <- mpd(D, match(vit, rownames(D)))
  z <- function(nul) (o - mean(nul)) / sd(nul)
  n1 <- replicate(n, mpd(D, match(pool[sample.int(length(pool), length(vit))], rownames(D))))
  n2 <- replicate(n, mpd(D, match(amostra_estrato(pool, vit, ord), rownames(D))))
  n3 <- replicate(n, mpd(D, match(amostra_estrato(pool, vit, fam), rownames(D))))
  data.frame(estagio = st$interval_name[s], vitimas = length(vit), NRI_livre = round(-z(n1), 2), p_livre = (1 + sum(n1 <= o)) / (n + 1),
             NRI_cond_ordem = round(-z(n2), 2), p_cond_ordem = (1 + sum(n2 <= o)) / (n + 1), NRI_cond_familia = round(-z(n3), 2), p_cond_familia = (1 + sum(n3 <= o)) / (n + 1))
}
run <- function(D, filtro) { r <- do.call(rbind, lapply(seq_len(nrow(st)), one, D = D, filtro = filtro)); rownames(r) <- NULL; r }
cat("== PATH metric (default), all genera ==\n"); R1 <- run(Dp, function(d) rep(TRUE, nrow(d))); print(R1, row.names = FALSE)
cat("\n== RECIPROCAL metric, all genera ==\n"); R2 <- run(Dr, function(d) rep(TRUE, nrow(d))); print(R2[, c("estagio", "vitimas", "NRI_livre", "p_livre", "NRI_cond_ordem", "p_cond_ordem")], row.names = FALSE)
cat("\n== PATH metric, only genera with >= 3 occurrences ==\n"); R3 <- run(Dp, function(d) d$n_occ >= 3); print(R3, row.names = FALSE)
saveRDS(list(path = R1, reciprocal = R2, occ3 = R3), paste0(dir, "selectivity_robustness.rds"))
