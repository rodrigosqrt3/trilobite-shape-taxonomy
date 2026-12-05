# 14_selective_taxodist.R -- selective classification (abstention) + error severity measured with taxodist
suppressPackageStartupMessages(library(taxodist))
set.seed(14)
dir <- "analysis/"
B <- readRDS(paste0(dir, "benchmark.rds")); lin <- readRDS(paste0(dir, "lineages.rds")); L <- lin$L
tx <- read.csv(paste0(dir, "pbdb_taxonomy.csv"), stringsAsFactors = FALSE)

# ---- family-level lineages (cut the genus chain at the family) and distances via taxodist
fam_lin <- list()
for (gn in names(L)) { f <- tx$family[match(gn, tx$taxon_name)]; ch <- L[[gn]]; if (!is.na(f) && f %in% ch && is.null(fam_lin[[f]])) fam_lin[[f]] <- ch[seq_len(match(f, ch))] }
tf <- taxo_from_lineages(fam_lin, source = "PBDB (all_parents), family level"); Df <- as.matrix(distance_matrix(tf, progress = FALSE))
cat("families with lineage:", nrow(Df), "| distinct distance values:", paste(sort(unique(round(Df[upper.tri(Df)], 4))), collapse = " "), "\n")

sel <- function(P, y, nome, Dm = NULL) {
  lv <- levels(y); cls <- factor(lv[max.col(P, ties.method = "first")], levels = lv); conf <- apply(P, 1, max); ok <- cls == y
  cat(sprintf("\n=== %s (n=%d) | acc total %.3f ===\n", nome, length(y), mean(ok)))
  cat("coverage  acc_accepted  bacc_accepted\n")
  for (q in c(1, .9, .8, .7, .6, .5)) { th <- quantile(conf, 1 - q); a <- conf >= th - 1e-12
    bacc <- mean(sapply(lv, function(l) if (any(a & y == l)) mean(cls[a & y == l] == l) else NA), na.rm = TRUE)
    cat(sprintf("  %.0f%%       %.3f        %.3f\n", 100 * mean(a), mean(ok[a]), bacc)) }
  # calibration: mean confidence vs accuracy
  br <- cut(conf, c(0, .4, .6, .8, .95, 1), include.lowest = TRUE); cat("calibration (mean conf. -> accuracy):\n"); print(round(rbind(conf = tapply(conf, br, mean), acc = tapply(ok, br, mean), n = table(br)), 2))
  if (!is.null(Dm)) { er <- which(!ok & as.character(y) %in% rownames(Dm) & as.character(cls) %in% rownames(Dm)); dr <- mapply(function(a, b) Dm[a, b], as.character(y[er]), as.character(cls[er]))
    # null: random error (draws another family proportional to frequency)
    pr <- table(y) / length(y); nul <- replicate(2000, mean(sapply(as.character(y[er]), function(a) { o <- setdiff(names(pr), a); o <- o[o %in% rownames(Dm)]; Dm[a, sample(o, 1, prob = pr[o])] })))
    cat(sprintf("error severity (taxodist distance true vs predicted): mean %.4f | null (random error) %.4f [95%% CI %.4f-%.4f] | p(<=obs) = %.3f | %d errors\n", mean(dr), mean(nul), quantile(nul, .025), quantile(nul, .975), mean(nul <= mean(dr)), length(er)))
    mx <- max(Dm[upper.tri(Dm)]) # max distance = common ancestor only at Trilobita (different orders)
    mesma <- mean(dr < mx - 1e-9); nulm <- replicate(2000, mean(sapply(as.character(y[er]), function(a) { o <- setdiff(names(pr), a); o <- o[o %in% rownames(Dm)]; Dm[a, sample(o, 1, prob = pr[o])] }) < mx - 1e-9))
    cat(sprintf("fraction of errors within the SAME order: %.2f | null (random error) %.2f [95%% CI %.2f-%.2f]\n", mesma, mean(nulm), quantile(nulm, .025), quantile(nulm, .975))) }
}
P2 <- B$T2$P[["PC30+regional ENSEMBLE"]]; sel(P2, B$T2$y, "FAMILY, ensemble PC30+regional", Df)
P1 <- B$T1$P[["PC30 ENSEMBLE"]]; sel(P1, B$T1$y, "ORDER, ensemble PC30")
Pp <- B$Tphac$P[["regional ENSEMBLE"]]; sel(Pp, B$Tphac$y, "FAMILY within Phacopida, ensemble regional", Df)
