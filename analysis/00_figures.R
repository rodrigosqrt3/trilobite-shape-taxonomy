# 00_figures.R -- TikZ figure helpers shared by all figure scripts (tikzDevice + LaTeX).
#
# Usage:   source("analysis/00_figures.R")
#          fig_open("fig1_example", width = 6.5, height = 3.2)   # inches
#          plot(...)                                                # base R graphics; labels are LaTeX
#          fig_close()                                              # writes .tex, .pdf and .png to analysis/fig/
#
# Notes
#  * Labels are passed to LaTeX as they are (no sanitizing), so escape the special characters: \\% \\& \\_ \\#,
#    and use TeX for math, e.g. "PC1 ($\\lambda_1$)", and \\textit{Genus} for taxon names.
#  * The .tex files are standalone documents (\input-able into a paper); the .png is only for the README
#    (GitHub does not render PDF or TikZ inline).
#  * Needs a LaTeX installation with pdflatex (TeX Live, MiKTeX or TinyTeX) and the R packages tikzDevice and pdftools.
suppressPackageStartupMessages({ library(tikzDevice); library(pdftools) })
FIG_DIR <- "analysis/fig/"
options(tikzLatexPackages = c("\\usepackage{tikz}", "\\usepackage[T1]{fontenc}", "\\usepackage[utf8]{inputenc}",
                              "\\usepackage{lmodern}", "\\usepackage{amsmath}"),
        tikzDocumentDeclaration = "\\documentclass[10pt]{standalone}", tikzMetricsDictionary = file.path(tempdir(), "tikz_metrics"))

fig_open <- function(name, width = 6.5, height = 4, dir = FIG_DIR, pointsize = 10) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  assign(".fig_state", list(name = name, dir = dir), envir = globalenv())
  tikz(file.path(dir, paste0(name, ".tex")), width = width, height = height, standAlone = TRUE, pointsize = pointsize, sanitize = FALSE)
  invisible(NULL)
}

# label_repel(): draws labels near their points and pushes overlapping labels apart (greedy, vertical first, then horizontal);
# displaced labels get a thin leader line. Sizes are estimated in points from the current plot region (call after plot()).
label_repel <- function(x, y, labels, cex = .5, dy0 = 1.4, iter = 600, step = 0.5) {
  n <- length(x); if (n == 0) return(invisible(NULL))
  u <- par("usr"); pin <- par("pin") * 72                      # plot region in points
  kx <- pin[1] / diff(u[1:2]); ky <- pin[2] / diff(u[3:4])      # points per data unit
  px <- x * kx; py <- y * ky; lx <- px; ly <- py + dy0 * cex * 10
  w <- nchar(gsub("\\\\textit\\{|\\}", "", labels)) * cex * 10 * 0.52 / 2 + 1; h <- cex * 10 * 0.6
  for (it in seq_len(iter)) { moved <- FALSE
    for (i in seq_len(n - 1)) for (j in (i + 1):n) {
      ox <- (w[i] + w[j]) - abs(lx[i] - lx[j]); oy <- (h + h) - abs(ly[i] - ly[j])
      if (ox > 0 && oy > 0) { moved <- TRUE
        if (oy <= ox) { s <- if (ly[i] >= ly[j]) 1 else -1; ly[i] <- ly[i] + s * step; ly[j] <- ly[j] - s * step }
        else { s <- if (lx[i] >= lx[j]) 1 else -1; lx[i] <- lx[i] + s * step; lx[j] <- lx[j] - s * step } } }
    for (i in seq_len(n)) for (j in seq_len(n)) if (i != j || TRUE) {                # markers are obstacles too (half-size ~ 4 pt)
      ox <- (w[i] + 4) - abs(lx[i] - px[j]); oy <- (h + 4) - abs(ly[i] - py[j])
      if (ox > 0 && oy > 0) { moved <- TRUE
        if (oy <= ox) ly[i] <- ly[i] + (if (ly[i] >= py[j]) 1 else -1) * step else lx[i] <- lx[i] + (if (lx[i] >= px[j]) 1 else -1) * step } }
    if (!moved) break }
  far <- sqrt((lx - px)^2 + (ly - py - dy0 * cex * 10)^2) > h
  if (any(far)) segments(px[far] / kx, py[far] / ky + h * .6 / ky, lx[far] / kx, ly[far] / ky - h * .6 / ky, lwd = .4, col = "grey40")
  text(lx / kx, ly / ky, labels, cex = cex)
  invisible(NULL)
}

fig_close <- function(dpi = 220, keep_tex = TRUE) {
  st <- get(".fig_state", envir = globalenv()); grDevices::dev.off()
  old <- setwd(st$dir); on.exit(setwd(old), add = TRUE)
  tex <- paste0(st$name, ".tex")
  out <- system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", tex), stdout = TRUE, stderr = TRUE)
  pdf <- paste0(st$name, ".pdf")
  if (!file.exists(pdf)) stop("pdflatex failed for ", tex, ":\n", paste(tail(out, 15), collapse = "\n"))
  suppressWarnings(pdftools::pdf_convert(pdf, dpi = dpi, filenames = paste0(st$name, ".png"), verbose = FALSE))
  unlink(paste0(st$name, c(".aux", ".log")))
  if (!keep_tex) unlink(tex)
  message("figure written: ", file.path(st$dir, st$name), " (.tex/.pdf/.png)")
  invisible(file.path(st$dir, st$name))
}
