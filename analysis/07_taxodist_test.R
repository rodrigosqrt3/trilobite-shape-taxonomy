if (!"taxodist" %in% rownames(installed.packages())) {
  for (p in c("httr", "rvest", "stringr", "cli", "xml2")) if (!p %in% rownames(installed.packages())) install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE)
  install.packages("taxodist", repos = "https://cloud.r-project.org", quiet = TRUE)
}
library(taxodist)
cat("taxodist", as.character(packageVersion("taxodist")), "| taxonomicon accessible:", taxonomicon_available(), "\n")
g <- c("Phacops", "Proetus", "Olenus", "Ogygiocaris", "Dalmanites", "Parabolina")
r <- taxo_resolve(g, within = "Animalia")
print(r)
for (x in c("Phacops", "Olenus")) { cat("\n", x, ":\n"); print(get_lineage(x)) }
print(round(as.matrix(distance_matrix(r)), 3))
