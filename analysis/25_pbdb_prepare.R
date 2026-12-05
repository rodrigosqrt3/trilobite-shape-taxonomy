# 25_pbdb_prepare.R -- prepares: (1) PBDB lineages of all trilobite genera, (2) taxonomic distance matrix (taxodist),
# (3) genus presence per ICS stage from the occurrences. Output: analysis/pbdb_prepared.rds
suppressPackageStartupMessages(library(taxodist))
dir <- "analysis/"; P <- readRDS(paste0(dir, "pbdb_full.rds")); tx <- P$taxa; oc <- P$occ; iv <- P$intervals

# ---------- (1) lineages: chain of parents up to Trilobita
ac <- tx[!duplicated(tx$taxon_no), ]; idx <- setNames(seq_len(nrow(ac)), ac$taxon_no)
cadeia <- function(no) { ch <- character(); cur <- no; it <- 0
  while (!is.na(cur) && as.character(cur) %in% names(idx) && it < 40) { r <- ac[idx[[as.character(cur)]], ]; ch <- c(r$taxon_name, ch); cur <- r$parent_no; it <- it + 1 }
  ch }
g <- ac[ac$taxon_rank == "genus", ]
L <- setNames(lapply(g$taxon_no, cadeia), g$taxon_name)
L <- L[!duplicated(names(L))]
ok <- vapply(L, function(x) length(x) >= 2 && x[1] == "Trilobita", NA)
cat("genera:", length(L), "| chain starting at Trilobita:", sum(ok), "\n"); print(table(lengths(L[ok])))
L <- L[ok]
# explicit common root (taxodist requires a single root)
L <- lapply(L, function(x) c("Arthropoda", x));
tb <- taxo_from_lineages(L, source = "PBDB (parent_no, complete)")
t0 <- Sys.time(); D_path <- distance_matrix(tb, metric = "path", progress = FALSE); cat("distance_matrix path:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
D_rec <- distance_matrix(tb, metric = "reciprocal", progress = FALSE)
v <- as.vector(D_path); cat("path: distinct values:", length(unique(v)), "| maximum:", max(v, na.rm = TRUE), "| NA:", sum(is.na(v)), "\n")

# ---------- (3) presence per ICS stage
st <- iv[iv$type == "age" & iv$b_age <= 540 & iv$t_age >= 250, ]
# the Pridoli (422.7-419.62 Ma, ICS) is an epoch without stages in the PBDB scale; it enters as its own bin
st <- rbind(st[, c("interval_name", "b_age", "t_age")], data.frame(interval_name = "Pridoli", b_age = 422.7, t_age = 419.62))
st <- st[order(-st$b_age), ]; rownames(st) <- NULL
cat("\nPalaeozoic stages:", nrow(st), "\n"); print(st[, c("interval_name", "b_age", "t_age")], row.names = FALSE)
oc <- oc[oc$accepted_rank == "genus" | oc$accepted_rank == "species" | oc$accepted_rank == "subgenus", ]
oc <- oc[oc$genus != "" & oc$genus %in% names(L) & !is.na(oc$max_ma), ]
mid <- (oc$max_ma + oc$min_ma) / 2; tol <- 1
oc$estagio <- NA_integer_
for (k in seq_len(nrow(st))) { sel <- is.na(oc$estagio) & mid <= st$b_age[k] & mid > st$t_age[k] & oc$max_ma <= st$b_age[k] + tol & oc$min_ma >= st$t_age[k] - tol; oc$estagio[sel] <- k }
cat("occurrences with known genus:", nrow(oc), "| assigned to a single stage:", sum(!is.na(oc$estagio)), "\n")
oc <- oc[!is.na(oc$estagio), ]
pres <- unique(oc[, c("genus", "estagio")]); pres$nome <- st$interval_name[pres$estagio]
rng <- do.call(rbind, lapply(split(pres$estagio, pres$genus), function(e) data.frame(fad = min(e), lad = max(e), n_est = length(unique(e)))))
rng$genus <- rownames(rng); rng$n_occ <- as.integer(table(oc$genus)[rng$genus])
cat("genera with an assigned stage:", nrow(rng), "\n")
saveRDS(list(L = L, D_path = D_path, D_rec = D_rec, estagios = st, pres = pres, rng = rng, oc = oc[, c("genus", "family", "order", "estagio", "max_ma", "min_ma", "paleolat", "paleolng", "collection_no")]),
        paste0(dir, "pbdb_prepared.rds"))
