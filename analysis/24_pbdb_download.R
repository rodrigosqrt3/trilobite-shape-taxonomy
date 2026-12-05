# 24_pbdb_download.R -- downloads from the PBDB (a) the whole hierarchy under Trilobita, (b) all trilobite occurrences with age, (c) the ICS stage scale
# Output: analysis/pbdb_full.rds (regenerable; gitignored). Run from the repository root.
dir <- "analysis/"
base <- "https://paleobiodb.org/data1.2/"
ler <- function(u) { l <- readLines(u, warn = FALSE, encoding = "UTF-8"); i <- grep('^"?(orig_no|occurrence_no|interval_no)"?,', l)
  stopifnot(length(i) > 0); read.csv(text = l[i[1]:length(l)], stringsAsFactors = FALSE) }
options(timeout = 600)

# (a) hierarchy: all taxa under Trilobita (all ranks) with parent and first/last appearance
tx <- ler(paste0(base, "taxa/list.csv?base_name=Trilobita&rel=all_children&show=parent,app,class&taxon_status=valid"))
cat("taxa:", nrow(tx), "| ranks:\n"); print(table(tx$taxon_rank))
cat("columns:", paste(names(tx), collapse = ", "), "\n")

# (b) occurrences
oc <- ler(paste0(base, "occs/list.csv?base_name=Trilobita&show=class,ident,coords,paleoloc,time,loc&idreso=genus"))
cat("occurrences:", nrow(oc), "\ncolumns:", paste(names(oc), collapse = ", "), "\n")

# (c) ICS stages (scale 1, rank 5 = stage)
iv <- ler(paste0(base, "intervals/list.csv?scale=1&min_ma=0&max_ma=541"))
cat("intervals:", nrow(iv), "\n"); print(table(iv$scale_level))
saveRDS(list(taxa = tx, occ = oc, intervals = iv, baixado_em = Sys.time()), paste0(dir, "pbdb_full.rds"))
