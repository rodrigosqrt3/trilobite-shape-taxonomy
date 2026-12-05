# 26_feasibility.R -- how many victims per stage boundary (PBDB) and how many of them are in TriloMorph?
suppressPackageStartupMessages(library(taxodist)); dir <- "analysis/"
B <- readRDS(paste0(dir, "pbdb_prepared.rds")); rng <- B$rng; st <- B$estagios
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
tm <- unique(g[!is.na(m$ordem)]); cat("TriloMorph genera (with order):", length(tm), "| with PBDB stage:", sum(tm %in% rng$genus), "| with PBDB lineage:", sum(tm %in% names(B$L)), "\n")
out <- do.call(rbind, lapply(seq_len(nrow(st)), function(s) {
  pool <- rng$genus[rng$fad <= s & rng$lad >= s]; vit <- rng$genus[rng$lad == s]
  vit2 <- rng$genus[rng$lad == s & rng$n_est >= 2]
  data.frame(s, estagio = st$interval_name[s], t_ma = st$t_age[s], pool = length(pool), vitimas = length(vit), vit_n2 = length(vit2), frac = round(length(vit) / max(length(pool), 1), 2),
             pool_tm = sum(pool %in% tm), vit_tm = sum(vit %in% tm))
}))
print(out, row.names = FALSE)
