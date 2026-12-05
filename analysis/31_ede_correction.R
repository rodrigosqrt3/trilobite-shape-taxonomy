# 31_ede_correction.R -- corrects the Signor-Lipps effect in genus extinction dates with the EDE package (Strauss & Sadler 1989)
# and redoes the taxonomic selectivity (NRI) using the stage of the ESTIMATED extinction instead of the last observed record.
# Sensitivity to the minimum number of dated horizons per genus (3, 4, 5).
suppressPackageStartupMessages({ library(EDE); library(taxodist) }); set.seed(31); dir <- "analysis/"
P <- readRDS(paste0(dir, "pbdb_full.rds")); B <- readRDS(paste0(dir, "pbdb_prepared.rds")); st <- B$estagios; Dp <- as.matrix(B$D_path)

# ---- 1. finds = dated horizons (distinct ages) of each genus, with interval <= 5 Ma; time = -Ma (younger = larger)
oc <- P$occ; oc <- oc[oc$accepted_rank %in% c("genus", "species", "subgenus") & oc$genus %in% rownames(Dp) & !is.na(oc$max_ma) & (oc$max_ma - oc$min_ma) <= 5, ]
oc$mid <- (oc$max_ma + oc$min_ma) / 2
fin <- split(oc$mid, oc$genus)
corrige <- function(ma, alpha = 0.05) { t <- sort(unique(round(ma, 2))); n <- length(t); na <- c(n = n, ult = NA, pri = NA, est = NA, lim = NA); if (n < 2) return(na)
  r <- tryCatch(strauss1989(sighting_data(data.frame(time = -t, count = 1)), alpha = alpha), error = function(e) NULL); if (is.null(r)) return(na)
  c(n = n, ult = min(t), pri = max(t), est = -r$estimate, lim = -r$upper) }
E0 <- as.data.frame(t(sapply(fin, corrige))); E0$genus <- names(fin)
cat("genera with >= 1 well-dated horizon:", nrow(E0), "| n distinct horizons (quantiles 25/50/75/90):", quantile(E0$n, c(.25, .5, .75, .9)), "\n")
est_de <- function(ma) vapply(ma, function(x) { k <- which(st$b_age >= x & st$t_age < x); if (length(k)) k[1] else NA_integer_ }, 1L)
ordem_de <- function(g) { o <- oc$order[match(g, oc$genus)]; o[o == "" | is.na(o)] <- "no_order"; setNames(o, g) }

mpd <- function(ix) { w <- Dp[ix, ix, drop = FALSE]; mean(w[lower.tri(w)]) }
amostra_estrato <- function(pool, vit, estr) { out <- character(0); tv <- table(estr[vit]); for (e in names(tv)) { cand <- pool[estr[pool] == e]; out <- c(out, cand[sample.int(length(cand), min(tv[[e]], length(cand)))]) }; out }
analisa <- function(nmin, minvit = 8, minpool = 20, n_perm = 1000, mostrar = FALSE) {
  E <- E0[E0$n >= nmin & is.finite(E0$est), ]
  E$lad_obs <- est_de(E$ult); E$lad_est <- est_de(E$est); E$fad <- est_de(E$pri); E <- E[!is.na(E$lad_obs) & !is.na(E$lad_est) & !is.na(E$fad), ]; E$lad_est <- pmax(E$lad_est, E$lad_obs)
  ord <- ordem_de(E$genus)
  cat(sprintf("\n######## >= %d horizons: %d genera | median extinction shift: %.1f Ma (IQR %.1f-%.1f) | %.0f%% change stage\n", nmin, nrow(E), median(E$ult - E$est), quantile(E$ult - E$est, .25), quantile(E$ult - E$est, .75), 100 * mean(E$lad_est > E$lad_obs)))
  nri <- function(lad, s) { pool <- E$genus[E$fad <= s & lad >= s]; vit <- E$genus[lad == s]; v <- c(vit = length(vit), pool = length(pool), NRI = NA, p = NA, NRI_ord = NA, p_ord = NA)
    if (length(vit) < minvit || length(pool) < minpool) return(v)
    o <- mpd(match(vit, rownames(Dp))); n1 <- replicate(n_perm, mpd(match(pool[sample.int(length(pool), length(vit))], rownames(Dp)))); n2 <- replicate(n_perm, mpd(match(amostra_estrato(pool, vit, ord), rownames(Dp))))
    v[3:6] <- c(-(o - mean(n1)) / sd(n1), (1 + sum(n1 <= o)) / (n_perm + 1), -(o - mean(n2)) / sd(n2), (1 + sum(n2 <= o)) / (n_perm + 1)); v }
  R <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) { a <- nri(E$lad_obs, s); b <- nri(E$lad_est, s); if (is.na(a[3]) && is.na(b[3])) return(NULL)
    data.frame(nmin = nmin, estagio = st$interval_name[s], vit_obs = a[[1]], NRI_obs = round(a[[3]], 2), p_obs = round(a[[4]], 4), NRIord_obs = round(a[[5]], 2), vit_est = b[[1]], NRI_est = round(b[[3]], 2), p_est = round(b[[4]], 4), NRIord_est = round(b[[5]], 2), p_ord_est = round(b[[6]], 4)) }))
  rownames(R) <- NULL; if (mostrar) print(R, row.names = FALSE)
  ok <- complete.cases(R[, c("NRI_obs", "NRI_est")])
  cat(sprintf("boundaries with NRI in both (obs and est): %d | cor(NRI_obs, NRI_est) = %.2f | p<0.01: obs %d, est %d | mean NRI: obs %.2f, est %.2f\n", sum(ok), if (sum(ok) > 2) cor(R$NRI_obs[ok], R$NRI_est[ok]) else NA, sum(R$p_obs < .01, na.rm = TRUE), sum(R$p_est < .01, na.rm = TRUE), mean(R$NRI_obs, na.rm = TRUE), mean(R$NRI_est, na.rm = TRUE)))
  list(E = E, R = R) }
res <- lapply(c(5, 4, 3), analisa, mostrar = TRUE)
names(res) <- paste0("n", c(5, 4, 3))
saveRDS(res, paste0(dir, "ede_correction.rds"))
write.csv(res$n3$E[, c("genus", "n", "ult", "est", "lim", "lad_obs", "lad_est")], paste0(dir, "ede_estimated_extinction.csv"), row.names = FALSE)
