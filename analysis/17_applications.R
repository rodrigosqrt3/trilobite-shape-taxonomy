# 17_applications.R -- (1) predicts order/family of unlabeled genera; (3) genera whose shape differs from their own family
suppressPackageStartupMessages(library(taxodist))
set.seed(17); source("analysis/00_models.R")
D <- carregar_dados(); m <- D$m
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"; m$g <- g

# ---------------- targets
ok_ord <- which(m$ordem %in% names(which(table(m$ordem) >= 8)))
fam_cls <- names(which(table(m$familia) >= 6)); ok_fam <- which(m$familia %in% fam_cls)
y_ord <- factor(m$ordem[ok_ord]); y_fam <- factor(m$familia[ok_fam])
cat("OOF order...\n"); P_ord <- oof_probs(D$F_pc[ok_ord, ], y_ord)
cat("OOF family...\n"); P_fam <- oof_probs(D$F_pcreg[ok_fam, ], y_fam)
cat(sprintf("OOF acc order %.3f | family %.3f\n", mean(colnames(P_ord)[max.col(P_ord)] == y_ord), mean(colnames(P_fam)[max.col(P_fam)] == y_fam)))

# ---------------- (1) genera with no order in PBDB: final model trained on all labeled
un <- which(is.na(m$ordem))
Po <- fit_ens(D$F_pc[ok_ord, ], y_ord, D$F_pc[un, ]); Pf <- fit_ens(D$F_pcreg[ok_fam, ], y_fam, D$F_pcreg[un, ])
# out-of-distribution: Mahalanobis (PC12, pooled covariance) to the nearest centroid vs. distribution of labeled
Z <- D$S[, 1:12]; cen <- do.call(rbind, lapply(split(as.data.frame(Z[ok_ord, ]), y_ord), colMeans)); Sg <- cov(Z[ok_ord, ] - cen[as.character(y_ord), ])
mah <- function(z) min(mahalanobis(cen, z, Sg)); dl <- apply(Z[ok_ord, ], 1, mah); du <- apply(Z[un, , drop = FALSE], 1, mah); lim <- quantile(dl, .95)
res <- data.frame(genero = m$g[un], id = m$ID[un], idade = m$age[un], pais = m$geography.country[un],
  ordem_prev = colnames(Po)[max.col(Po)], p_ordem = round(apply(Po, 1, max), 2), fam_prev = colnames(Pf)[max.col(Pf)], p_fam = round(apply(Pf, 1, max), 2),
  fora_dist = du > lim, row.names = NULL)
res <- res[order(-res$p_ordem), ]; cat("\n== (1) 25 specimens with no order in PBDB ==\n"); print(res, row.names = FALSE)
cat(sprintf("\nconfident (p_ordem>=0.8 and within distribution): %d of %d\n", sum(res$p_ordem >= .8 & !res$fora_dist), nrow(res)))
write.csv(res, paste0(dir, "predictions_unlabeled.csv"), row.names = FALSE)

# ---------------- (3) outliers: low out-of-sample probability for own family
pk <- P_fam[cbind(seq_along(y_fam), as.integer(y_fam))]; top <- colnames(P_fam)[max.col(P_fam)]; ptop <- apply(P_fam, 1, max)
dd <- data.frame(genero = m$g[ok_fam], id = m$ID[ok_fam], idade = m$age[ok_fam], familia_PBDB = as.character(y_fam), p_propria = round(pk, 3), forma_sugere = top, p_sugerida = round(ptop, 2), row.names = NULL)
dd <- dd[order(dd$p_propria), ]; cat("\n== (3) 20 genera whose shape least resembles their own family (CV) ==\n"); print(head(dd, 20), row.names = FALSE)
write.csv(dd, paste0(dir, "family_outliers.csv"), row.names = FALSE)

# ---------------- Taxonomicon: family/order by rank
rt <- readRDS(paste0(dir, "lineages.rds"))$rt
pega <- function(i, rk) { l <- rt$lineage[[i]]; r <- rt$ranks[[i]]; if (is.null(l) || is.null(r) || length(l) != length(r)) return(NA); k <- which(tolower(r) == rk); if (length(k)) l[max(k)] else NA }
tax <- data.frame(g = rt$input, ord_tx = sapply(seq_len(nrow(rt)), pega, rk = "order"), fam_tx = sapply(seq_len(nrow(rt)), pega, rk = "family"), status = rt$status, stringsAsFactors = FALSE)
cat("\nTaxonomicon: order given for", sum(!is.na(tax$ord_tx)), "of", nrow(tax), "| family for", sum(!is.na(tax$fam_tx)), "\n")
saveRDS(list(tax = tax, P_fam = P_fam, y_fam = y_fam, ok_fam = ok_fam, P_ord = P_ord, y_ord = y_ord, ok_ord = ok_ord, res = res, dd = dd), paste0(dir, "applications.rds"))
mm <- merge(unique(data.frame(g = m$g, ord_pb = m$ordem, fam_pb = m$familia)), tax, by = "g"); mm <- mm[!is.na(mm$ord_pb), ]
cat("ORDER agreement (where Taxonomicon gives one):", round(mean(mm$ord_pb[!is.na(mm$ord_tx)] == mm$ord_tx[!is.na(mm$ord_tx)]), 3), " n =", sum(!is.na(mm$ord_tx)), "\n")
cat("FAMILY agreement (where Taxonomicon gives one):", round(mean(mm$fam_pb[!is.na(mm$fam_tx)] == mm$fam_tx[!is.na(mm$fam_tx)]), 3), " n =", sum(!is.na(mm$fam_tx)), "\n")
print(head(sort(table(paste(mm$ord_pb, "(PBDB) vs", mm$ord_tx, "(Tax.)")[!is.na(mm$ord_tx) & mm$ord_pb != mm$ord_tx]), decreasing = TRUE), 12))
