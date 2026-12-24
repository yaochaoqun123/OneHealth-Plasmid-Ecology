# Figure 6c (Fig6c): Paired mean plasmid abundance in hospital and nearby community air.

library(grid)

tab <- function(pattern, header = TRUE) {
  files <- Sys.glob(pattern)
  if (!length(files))
    files <- Sys.glob(file.path("..", pattern))
  stopifnot(length(files) == 1)
  read.delim(files[1], fileEncoding = "UTF-8-BOM", header = header, check.names = FALSE)
}

cdata <- subset(tab("04.*/6.paired_means.tsv"), in_plot)

stopifnot(nrow(cdata) == 21)

W <- 375
H <- 285
ink <- "#191919"

txt <- function(x, y, s, size = 9, align = "centre", rot = 0, bold = FALSE) {
  grid.text(s, x, H - y, default.units = "native", just = c(align, "centre"), rot = rot,
    gp = gpar(fontfamily = "Arial", fontsize = size, fontface = if (bold)
      2 else 1, lineheight = 1.04, col = ink))
}

seg <- function(x, y, u, v, col = ink, lw = 0.55) grid.segments(x, H - y, u, H - v, default.units = "native",
  gp = gpar(col = col, lwd = lw/0.75, lineend = "butt"))

pts <- function(x, y, r, col, alpha) grid.circle(x, H - y, r = r, default.units = "native",
  gp = gpar(col = NA, fill = adjustcolor(col, alpha.f = alpha)))

panel <- function(x, y, l) txt(x, y, paste0("(", l, ")"), 14, "left")

yaxis <- function(l, t, b, ticks, FUN, labels) {
  seg(l, t, l, b)
  y <- FUN(ticks)
  seg(l - 3, y, l, y)
  txt(l - 5, y, labels, 9, "right")
}

draw <- function() {
  set.seed(123)
  grid.newpage()
  pushViewport(viewport(xscale = c(466, 466 + W), yscale = c(-18, H - 18)))
  grid.rect(gp = gpar(fill = "white", col = NA))
  panel(475, 35, "c")
  txt(511, 163, "Mean plasmid abundance (copies/cell)", 10, rot = 90)
  for (i in 1:2) {
    l <- c(555, 711)[i]
    r <- l + 116
    t <- 57
    b0 <- 271
    met <- c("overall", "clinical")[i]
    col <- c("#54B79B", "#F58054")[i]
    txt((l + r)/2, 39, c("Total plasmids", "Clinically important\nresistance plasmids")[i],
      10)
    lim <- c(0.125, 0.0225)[i]
    y <- function(v) b0 - 6 - v/lim * (b0 - t - 8)
    ticks <- if (i == 1)
      seq(0, 0.125, 0.025) else seq(0, 0.02, 0.005)
    yaxis(l, t, b0, ticks, y, sprintf("%.3f", ticks))
    seg(l, b0, r, b0)
    x1 <- l + 18
    x2 <- r - 29
    u <- y(cdata[[paste0(met, "_hospital")]])
    v <- y(cdata[[paste0(met, "_community")]])
    seg(x1, u, x2, v, adjustcolor(col, alpha.f = 0.44), 0.9)
    pts(x1, u, 2.25, col, 0.8)
    pts(x2, v, 2.25, col, 0.8)
    txt(x1, b0 + 12, "Hospital")
    txt(x2, b0 + 16, "Nearby\ncommunity")
  }
  popViewport()
}

for (ext in c("pdf", "svg", "png")) {
  f <- paste0("Fig6c_Paired_Hospital_Community_Plasmid_Abundance.", ext)
  switch(ext, pdf = cairo_pdf(f, width = W/72, height = H/72, family = "Arial", bg = "white"),
    svg = svglite::svglite(f, width = W/72, height = H/72, bg = "white"), png = png(f,
      width = W/72, height = H/72, units = "in", res = 600, type = "cairo", bg = "white"))
  draw()
  dev.off()
}
