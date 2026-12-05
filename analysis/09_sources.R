suppressPackageStartupMessages(library(taxodist))
dir <- "analysis/"
set.seed(3)
L <- readRDS(paste0(dir, "lineages.rds"))$L
amostra <- sample(names(L), 30)
for (s in c("ott", "ncbi")) {
  r <- tryCatch(taxo_resolve(amostra, source = s, progress = FALSE), error = function(e) { cat(s, "error:", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  st <- as.data.frame(r); cat("\n== ", s, ": ", paste(names(table(st$status)), table(st$status), collapse = " | "), "\n", sep = "")
  ok <- r[r$status == "resolved", ]
  if (nrow(ok) > 2) { dd <- distance_matrix(ok, progress = FALSE); v <- as.vector(dd); tb <- sort(table(round(v, 4)), decreasing = TRUE)
    cat("resolved:", nrow(ok), "| distinct values:", length(tb), "| fraction at modal value:", round(tb[1] / length(v), 2), "| mean depth:", round(mean(st$lineage_depth[st$status == "resolved"]), 1), "\n") }
}
