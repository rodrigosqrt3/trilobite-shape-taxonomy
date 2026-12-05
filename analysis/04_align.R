# 04_align.R -- GPA (with sliding semilandmarks), ages in Ma, PBDB taxonomy, size
suppressPackageStartupMessages(library(geomorph))
dir <- "analysis/"
x <- readRDS(paste0(dir, "ldks.rds")); a <- x$ldks
m <- x$meta[match(dimnames(a)[[3]], x$meta$ID), ]; rownames(m) <- m$ID

# ---- ages: midpoint (Ma) of the ICS intervals; min_age and max_age are mapped and averaged
ics <- c(
  "stage 10"=487.5, "jiangshanian"=491.8, "paibian"=495.5, "guzhangian"=498.8, "furongian"=491,
  "tremadocian"=481.5, "floian"=473.9, "dapingian"=468.7, "darriwilian"=462.9, "katian"=449.1, "hirnantian"=444.5,
  "llandovery"=438.6, "rhuddanian"=442.3, "telychian"=436, "wenlock"=430.4, "sheinwoodian"=431.9, "homerian"=428.9,
  "ludlow"=425.2, "gorstian"=426.5, "ludfordian"=424.3, "pridoli"=421.1, "wenlock ludlow"=427.4,
  "lochkovian"=415, "pragian"=409.2, "emsian"=400.5, "eifelian"=390.5, "givetian"=385.2, "frasnian"=377.5, "famennian"=365.6,
  "lower devonian"=406.3, "middle devonian"=388,
  "tournaisian"=352.8, "tournasian"=352.8, "late tournasian"=349, "lower mississippian"=352.8,
  "visean"=338.8, "middle visean"=338, "upper visean"=334, "serpukhovian"=327, "gzhelian"=301.3)
mp <- function(v) unname(ics[tolower(trimws(v))])
amin <- mp(m$stratigraphy.min_age); amax <- mp(m$stratigraphy.max_age)
m$age <- rowMeans(cbind(amin, amax), na.rm = TRUE); m$age[is.nan(m$age)] <- NA
m$amp <- abs(amin - amax) # uncertainty range (approx.)
m$periodo <- cut(m$age, c(0, 358.9, 419.2, 443.8, 485.4, 541), labels = c("Carboniferous", "Devonian", "Silurian", "Ordovician", "Cambrian"))
m$lat <- suppressWarnings(as.numeric(m$geography.lat)); m$lon <- suppressWarnings(as.numeric(m$geography.long))
env <- tolower(m$stratigraphy.environment); env[env == "silicoclastic"] <- "siliciclastic"; m$amb <- env

# ---- PBDB taxonomy
tx <- read.csv(paste0(dir, "pbdb_taxonomy.csv"), stringsAsFactors = FALSE)
g <- trimws(m$taxonomy.genus); g[g == "Parabolina (Neoparabolina)"] <- "Parabolina"
m$ordem <- tx$order[match(g, tx$taxon_name)]; m$familia <- tx$family[match(g, tx$taxon_name)]
m$ordem[m$ordem %in% "NO_ORDER_SPECIFIED"] <- NA

# ---- GPA with semilandmark sliding (curve endpoints stay fixed)
curv <- list(17:28, 29:48, 49:68, 69:88)
sl <- do.call(rbind, lapply(curv, function(i) cbind(before = i[-c(1, length(i))] - 1, slide = i[-c(1, length(i))], after = i[-c(1, length(i))] + 1)))
gp <- gpagen(a, curves = sl, ProcD = TRUE, print.progress = FALSE)
cat("GPA ok. n =", dim(gp$coords)[3], "| Csize NA:", sum(is.na(gp$Csize)), "\n")

# size in mm (attribute 'scales' = mm/pixel; NA for the 11 without scale): physical centroid size
sc <- attr(a, "scales")[dimnames(a)[[3]]]
csz_mm <- apply(a, 3, function(z) sqrt(sum(scale(z, scale = FALSE)^2))) * sc
m$logCS <- log(csz_mm)
cat("no scale:", sum(is.na(m$logCS)), "\n")

print(table(m$ordem, useNA = "a")); print(table(m$periodo, useNA = "a"))
cat("with age:", sum(!is.na(m$age)), "| with lat/lon:", sum(!is.na(m$lat)), "\n")
saveRDS(list(meta = m, coords = gp$coords, gp = gp, curvas = curv), paste0(dir, "aligned.rds"))
