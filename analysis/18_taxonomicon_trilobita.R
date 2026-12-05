# 18_taxonomicon_trilobita.R -- redoes the Taxonomicon resolution restricted to Trilobita (avoids homonyms: Orthoptera, Cingulata)
suppressPackageStartupMessages(library(taxodist))
dir <- "analysis/"
old <- readRDS(paste0(dir, "lineages.rds"))$rt; gen <- old$input
rt <- taxo_resolve(gen, within = "Trilobita", progress = FALSE)
saveRDS(rt, paste0(dir, "taxonomicon_res_trilobita.rds"))
st <- as.data.frame(rt); cat("status (within=Trilobita):\n"); print(table(st$status)); cat("before (within=Animalia):\n"); print(table(old$status))
ok <- rt[rt$status == "resolved", ]; dd <- distance_matrix(ok, progress = FALSE); v <- as.vector(dd); tb <- sort(table(round(v, 4)), decreasing = TRUE)
cat("resolved:", nrow(ok), "| distinct values:", length(tb), "| fraction at modal value:", round(tb[1] / length(v), 3), "(", names(tb)[1], ")\n")
