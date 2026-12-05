suppressPackageStartupMessages(library(geomorph))
x <- readRDS("analysis/ldks.rds")
m <- x$meta; a <- x$ldks
m <- m[match(dimnames(a)[[3]], m$ID), ]
cat("n =", nrow(m), "\n\nontogeny:\n"); print(table(m$morphology.ontogeny, useNA="a"))
cat("\ngenera:", length(unique(m$taxonomy.genus)), " | species:", length(unique(m$taxonomy.sp)), "\n")
tg <- sort(table(m$taxonomy.genus), decreasing=TRUE); cat("genera with >=3 specimens:", sum(tg>=3), "\n"); print(head(tg, 12))
cat("\nmin age:\n"); print(table(m$stratigraphy.min_age, useNA="a"))
cat("\nmin==max:", mean(m$stratigraphy.min_age==m$stratigraphy.max_age, na.rm=TRUE), "\n")
cat("\nenvironment:\n"); print(table(m$stratigraphy.environment, useNA="a"))
cat("\nlat/long NA:", sum(is.na(as.numeric(m$geography.lat))), "\n")
cat("countries:\n"); print(sort(table(m$geography.country), decreasing=TRUE)[1:12])
cat("\neyes:\n"); print(table(m$morphology.eyes, useNA="a"))
cat("\ntaxonomic columns above genus? ", any(grepl("family|order", names(m))), "\n")
