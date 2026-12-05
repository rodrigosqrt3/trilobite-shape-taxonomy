# 03_pbdb_labels.R -- fetches order/family of each genus from the Paleobiology Database (only genus names are sent)
x <- readRDS("analysis/ldks.rds")
m <- x$meta[match(dimnames(x$ldks)[[3]], x$meta$ID), ]
gen <- sort(unique(trimws(m$taxonomy.genus)))
lotes <- split(gen, ceiling(seq_along(gen) / 40))
res <- lapply(lotes, function(g) {
  u <- paste0("https://paleobiodb.org/data1.2/taxa/list.csv?name=", paste(utils::URLencode(g), collapse = ","), "&show=class")
  l <- tryCatch(readLines(u, warn = FALSE, encoding = "UTF-8"), error = function(e) NULL)
  Sys.sleep(1)
  i <- grep('^"orig_no"', l)
  if (!length(i)) return(NULL)
  read.csv(text = l[i[1]:length(l)], stringsAsFactors = FALSE)
})
tx <- do.call(rbind, res)
tx <- tx[tx$class %in% "Trilobita" & tx$taxon_rank == "genus", c("taxon_name", "order", "family", "n_occs")]
tx <- tx[order(-tx$n_occs), ]; tx <- tx[!duplicated(tx$taxon_name), ]
cat("genera queried:", length(gen), " | resolved as Trilobita:", nrow(tx), "\n")
cat("missing:", paste(setdiff(gen, tx$taxon_name), collapse = ", "), "\n")
print(table(tx$order, useNA = "a"))
write.csv(tx, "analysis/pbdb_taxonomy.csv", row.names = FALSE)
