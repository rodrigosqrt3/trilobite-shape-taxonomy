# 32_solow_pulse.R -- do the victims of a stage boundary share a common endpoint (pulse) or are they spread out in time (gradual)?
# solow1996() from EDE >= 0.5.0 (Solow 1996 likelihood-ratio test for a common upper endpoint).
suppressPackageStartupMessages(library(EDE)); stopifnot("solow1996" %in% getNamespaceExports("EDE")); set.seed(32); dir <- "analysis/"
Rr <- readRDS(paste0(dir, "ede_correction.rds")); E <- Rr$n3$E; B <- readRDS(paste0(dir, "pbdb_prepared.rds")); st <- B$estagios
rob <- readRDS(paste0(dir, "selectivity_robustness.rds"))$path
# time = -Ma (younger = larger); finds = distinct dated horizons (E$n), oldest = E$pri, youngest = E$ult
d <- data.frame(genus = E$genus, n = E$n, lowest = -E$pri, highest = -E$ult, lad = E$lad_obs)
res <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) { x <- d[d$lad == s, ]; if (nrow(x) < 5) return(NULL)
  r <- suppressWarnings(solow1996(x[, c("n", "lowest", "highest")]))
  data.frame(estagio = st$interval_name[s], topo_Ma = st$t_age[s], base_Ma = st$b_age[s], k = nrow(x), mais_novo_Ma = round(-r$lower, 2), limite95_Ma = round(-r$upper, 2),
             topo_no_IC = (-r$upper) <= st$t_age[s], largura_IC_Ma = round(r$upper - r$lower, 2), p_ponto_comum = signif(r$p_value, 3)) }))
rownames(res) <- NULL
res$NRI_cond_ordem <- round(rob$NRI_cond_ordem[match(res$estagio, rob$estagio)], 2)
cat("== Solow (1996): common endpoint among the victims of each boundary (genera with >= 3 horizons; stages with >= 5 victims) ==\n"); print(res, row.names = FALSE)
cat("\nboundaries tested:", nrow(res), "| common point rejected (p<0.05):", sum(res$p_ponto_comum < .05), "| stage top within the 95% CI:", sum(res$topo_no_IC), "\n")

# calibration control: sets of the same size k drawn from genera with LAD in the 3 neighbouring stages (diffuse extinction by construction).
# If the test rejected equally in both cases, it would not distinguish pulse from gradual with these data.
ctrl <- do.call(rbind, lapply(seq_len(nrow(res)), function(a) { s <- which(st$interval_name == res$estagio[a]); jan <- d[d$lad %in% (s - 1):(s + 1), ]; k <- res$k[a]
  if (nrow(jan) < k + 2) return(NULL)
  p <- replicate(300, { x <- jan[sample(nrow(jan), k), ]; suppressWarnings(solow1996(x[, c("n", "lowest", "highest")]))$p_value })
  data.frame(estagio = res$estagio[a], k = k, p_obs = res$p_ponto_comum[a], p_mediano_difuso = signif(median(p), 3), rejeita_difuso = round(mean(p < .05), 2), frac_difuso_mais_extremo = round(mean(p <= res$p_ponto_comum[a]), 3)) }))
cat("\n== Calibration: same k, but diffuse extinction (3 neighbouring stages) ==\n"); print(ctrl, row.names = FALSE)
# power within the stage: does the test separate PULSE (all end at the top of the stage) from GRADUAL (each genus ends at a uniform point in the stage)?
# simulation with the observed n and first finds; finds = L + (n-1) uniform points in (L, U)
sim <- function(x, topo, base, modo, n_sim = 300) { sapply(seq_len(n_sim), function(i) {
  U <- if (modo == "pulse") rep(-topo, nrow(x)) else runif(nrow(x), pmax(-base, x$lowest + 0.01), -topo)   # gradual: uniform endpoint in the stage, always after the first find
  H <- mapply(function(n, L, u) if (n > 1) max(runif(n - 1, L, u)) else L, x$n, x$lowest, U); H <- pmax(H, x$lowest + 1e-6)
  suppressWarnings(solow1996(data.frame(n = x$n, lowest = x$lowest, highest = H))$p_value) }) }
pw <- do.call(rbind, lapply(seq_len(nrow(res)), function(a) { s <- which(st$interval_name == res$estagio[a]); x <- d[d$lad == s, ]
  pp <- sim(x, st$t_age[s], st$b_age[s], "pulse"); pg <- sim(x, st$t_age[s], st$b_age[s], "gradual")
  data.frame(estagio = res$estagio[a], k = nrow(x), dur_Ma = round(st$b_age[s] - st$t_age[s], 1), rejeita_se_pulso = round(mean(pp < .05), 2), rejeita_se_gradual = round(mean(pg < .05), 2), p_obs = res$p_ponto_comum[a]) }))
cat("\n== Test power within the stage (simulated): pulse vs gradual ==\n"); print(pw, row.names = FALSE)
saveRDS(list(res = res, ctrl = ctrl, poder = pw), paste0(dir, "solow_pulse.rds"))
