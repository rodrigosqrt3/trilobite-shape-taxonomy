# 08_lineages.R -- (a) coverage/resolution of the Taxonomicon via taxodist; (b) deep PBDB lineages -> taxo_from_lineages
suppressPackageStartupMessages(library(taxodist))
dir <- "analysis/"
d <- readRDS(paste0(dir, "aligned.rds")); m <- d$meta
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
gen <- sort(unique(g[!is.na(m$ordem)]))
cat("genera with PBDB order:", length(gen), "\n")

# ---------- (a) Taxonomicon
if (file.exists(paste0(dir, "taxonomicon_res.rds"))) rt <- readRDS(paste0(dir, "taxonomicon_res.rds")) else {
  rt <- taxo_resolve(gen, within = "Animalia", progress = FALSE); saveRDS(rt, paste0(dir, "taxonomicon_res.rds")) }
st <- as.data.frame(rt); cat("\nTaxonomicon: status\n"); print(table(st$status))
ok <- st$input[st$status == "resolved"]
dt <- distance_matrix(rt[rt$status == "resolved", ], progress = FALSE)
v <- as.vector(dt); tb <- sort(table(round(v, 4)), decreasing = TRUE)
cat("pairs:", length(v), "| distinct distance values:", length(tb), "| fraction at modal value:", round(tb[1] / length(v), 3), "(value", names(tb)[1], ")\n")
cat("mean lineage depth:", round(mean(st$lineage_depth, na.rm = TRUE), 1), "\n")

# ---------- (b) PBDB: ancestor chain
parse_pbdb <- function(u) { l <- tryCatch(readLines(u, warn = FALSE, encoding = "UTF-8"), error = function(e) NULL); Sys.sleep(1)
  i <- grep('^"orig_no"', l); if (!length(i)) return(NULL); read.csv(text = l[i[1]:length(l)], stringsAsFactors = FALSE) }
lotes <- split(gen, ceiling(seq_along(gen) / 25)); recs <- list()
for (b in lotes) { u <- paste0("https://paleobiodb.org/data1.2/taxa/list.csv?name=", paste(utils::URLencode(b), collapse = ","), "&rel=all_parents&show=class")
  r <- parse_pbdb(u); if (!is.null(r)) recs[[length(recs) + 1]] <- r[, c("taxon_no", "parent_no", "taxon_rank", "taxon_name", "class")] }
R <- do.call(rbind, recs); R <- R[!duplicated(R$taxon_no), ]
cat("\nPBDB records (genus + ancestors):", nrow(R), "\n")
# genus -> chain
tx <- read.csv(paste0(dir, "pbdb_taxonomy.csv"), stringsAsFactors = FALSE)
cadeia <- function(nome) { cand <- R[R$taxon_name == nome & R$taxon_rank == "genus", ]; if (!nrow(cand)) return(NULL)
  best <- NULL
  for (k in seq_len(nrow(cand))) { ch <- character(); cur <- cand$taxon_no[k]; it <- 0
    while (!is.na(cur) && cur %in% R$taxon_no && it < 60) { rr <- R[R$taxon_no == cur, ][1, ]; ch <- c(rr$taxon_name, ch); cur <- rr$parent_no; it <- it + 1 }
    if ("Trilobita" %in% ch) { best <- ch; break } }
  best }
L <- setNames(lapply(gen, cadeia), gen); L <- L[!vapply(L, is.null, NA)]
cat("genera with PBDB chain:", length(L), "| mean depth:", round(mean(lengths(L)), 1), "\n")
cat("example Phacops:", paste(L$Phacops, collapse = " > "), "\n"); cat("example Olenus:", paste(L$Olenus, collapse = " > "), "\n")
tp <- taxo_from_lineages(L, source = "PBDB (all_parents)")
dp <- distance_matrix(tp, progress = FALSE)
v2 <- as.vector(dp); tb2 <- sort(table(round(v2, 4)), decreasing = TRUE)
cat("PBDB: distinct values:", length(tb2), "| fraction at modal value:", round(tb2[1] / length(v2), 3), "\n")
saveRDS(list(L = L, dp = dp, dt = dt, rt = rt), paste0(dir, "lineages.rds"))
