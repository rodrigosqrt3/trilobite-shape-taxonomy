# 33_solow_families.R -- common endpoint test (Solow 1996) with A PRIORI grouping (PBDB family), independent of the dates:
# do the genera of a family all end at the same time (pulse) or staggered? (the stage grouping in script 32 selects on the very variable being tested)
suppressPackageStartupMessages(library(EDE)); stopifnot("solow1996" %in% getNamespaceExports("EDE")); set.seed(33); dir <- "analysis/"
Rr <- readRDS(paste0(dir, "ede_correction.rds")); E <- Rr$n3$E; P <- readRDS(paste0(dir, "pbdb_full.rds"))
fam <- P$occ$family[match(E$genus, P$occ$genus)]; ord <- P$occ$order[match(E$genus, P$occ$genus)]
d <- data.frame(genus = E$genus, fam = fam, ord = ord, n = E$n, lowest = -E$pri, highest = -E$ult)
d <- d[d$fam != "" & !is.na(d$fam), ]
tab <- table(d$fam); fam_ok <- names(tab)[tab >= 5]
res <- do.call(rbind, lapply(fam_ok, function(f) { x <- d[d$fam == f, ]; r <- suppressWarnings(solow1996(x[, c("n", "lowest", "highest")]))
  # power within the family: true common endpoint (pulse) vs uniform staggered extinction over the observed range of the last finds (gradual)
  amp <- range(x$highest); pw <- mean(replicate(300, { U <- runif(nrow(x), amp[1], amp[2] + diff(amp)); U <- pmax(U, x$lowest + .01); H <- mapply(function(n, L, u) max(runif(n - 1, L, u)), x$n, x$lowest, U)
    suppressWarnings(solow1996(data.frame(n = x$n, lowest = x$lowest, highest = pmax(H, x$lowest + 1e-6)))$p_value) < .05 }))
  data.frame(familia = f, ordem = x$ord[1], k = nrow(x), ultimo_registro_Ma = round(-r$lower, 1), limite95_Ma = round(-r$upper, 1), largura_Ma = round(r$upper - r$lower, 1), amplitude_ultimos_Ma = round(diff(range(x$highest)), 1),
             p_ponto_comum = signif(r$p_value, 3), poder_vs_escalonada = round(pw, 2)) }))
res <- res[order(-res$ultimo_registro_Ma), ]; rownames(res) <- NULL
cat("== Common endpoint by family (>= 5 genera with >= 3 dated horizons) ==\n"); print(res, row.names = FALSE)
cat("\nfamilies:", nrow(res), "| common point rejected (p<0.05):", sum(res$p_ponto_comum < .05), "| p<0.05 with power >= 0.8:", sum(res$p_ponto_comum < .05 & res$poder_vs_escalonada >= .8), "| not rejected WITH power >= 0.8:", sum(res$p_ponto_comum >= .05 & res$poder_vs_escalonada >= .8), "\n")
saveRDS(res, paste0(dir, "solow_families.rds"))
