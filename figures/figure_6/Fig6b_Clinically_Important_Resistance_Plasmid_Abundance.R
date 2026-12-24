# Figure 6b (Fig6b): Abundance of clinically important resistance plasmids in positive samples.

library(grid)

tab <- function(pattern, header = TRUE) {
  files <- Sys.glob(pattern)
  if (!length(files))
    files <- Sys.glob(file.path("..", pattern))
  stopifnot(length(files) == 1)
  read.delim(files[1], fileEncoding = "UTF-8-BOM", header = header, check.names = FALSE)
}

b <- tab("04.*/4.positive_samples.tsv")

hab <- c("farm_air", "hospital_air", "community_air", "hospital_wastewater", "WWTP_wastewater",
  "river_water", "farm_wastewater")
group <- function(ids, g) {
  stopifnot(!anyDuplicated(g[[1]]), !anyDuplicated(ids))
  j <- match(sub("river_wastewater", "river_water", g[[2]][match(ids, g[[1]])]), hab)
  stopifnot(!anyNA(j))
  factor(j, levels = 1:7)
}

B <- split(b$total_normalized_abundance, group(b$sample_ID, b))

stopifnot(nrow(b) == 107, all(is.finite(unlist(B))))

pal <- c("#9168B4", "#D46299", "#592C72", "#84B4D6", "#67B7A1", "#A9CD7E", "#F2B26A")

W <- 470
H <- 184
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

box <- function(v, center, FUN, col, horiz = FALSE) {
  if (!length(v))
    return()
  z <- FUN(v)
  bw <- if (horiz)
    10 else 12
  if (length(v) > 1) {
    q <- quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
    k <- 1.5 * (q[3] - q[1])
    r <- range(c(q, v[v >= q[1] - k & v <= q[3] + k]))
    t <- FUN(c(r[1], q, r[2]))
    line <- function(j, k, a = 0, b = 0) {
      if (horiz)
        seg(t[j], center + a, t[k], center + b) else seg(center + a, t[j], center + b, t[k])
    }
    line(1, 2)
    line(4, 5)
    mid <- mean(t[c(2, 4)])
    span <- abs(t[2] - t[4])
    grid.rect(if (horiz)
      mid else center, H - if (horiz)
      center else mid, width = if (horiz)
      span else 2 * bw, height = if (horiz)
      2 * bw else span, default.units = "native", gp = gpar(col = ink, lwd = 0.55/0.75, fill = adjustcolor(col,
      alpha.f = 0.19)))
    line(3, 3, -bw, bw)
  }
  j <- center + if (length(v) == 1)
    0 else runif(length(v), -0.67 * bw, 0.67 * bw)
  if (horiz)
    pts(z, j, 1.18, col, 0.62) else pts(j, z, if (length(v) == 1)
    1.65 else 1.08, col, if (length(v) == 1)
    0.95 else 0.56)
}

yaxis <- function(l, t, b, ticks, FUN, labels) {
  seg(l, t, l, b)
  y <- FUN(ticks)
  seg(l - 3, y, l, y)
  txt(l - 5, y, labels, 9, "right")
}

left <- function(letter, vals, top, bottom, limit, ticks, digits, title) {
  panel(10, top - 17, letter)
  y <- function(v) bottom - 4 - v/limit * (bottom - top - 6)
  txt(20, (top + bottom)/2, title, 10, rot = 90)
  labs <- c("Farm", "Hospital", "Community", "Hospital\nwastewater", "WWTP\nwastewater",
    "River", "Farm\nwastewater")
  for (i in 1:2) {
    ids <- if (i == 1)
      1:3 else 4:7
    l <- c(61, 248)[i]
    r <- l + 53 * length(ids)
    txt((l + r)/2, top - 11, c("air samples", "water samples")[i], 10, bold = FALSE)
    seg(l, bottom, r, bottom)
    yaxis(l, top, bottom, ticks, y, formatC(ticks, digits = digits, format = "f"))
    for (j in seq_along(ids)) {
      ii <- ids[j]
      x <- l + 53 * (j - 0.5)
      box(vals[[ii]], x, y, pal[ii])
      seg(x, bottom, x, bottom + 3)
      if (letter == "d")
        txt(x, bottom + 15, labs[ii])
    }
  }
}

draw <- function() {
  set.seed(123)
  # Preserve the jitter sequence of the preceding panels.
  invisible(runif(516))
  grid.newpage()
  pushViewport(viewport(xscale = c(0, 0 + W), yscale = c(-206, H - 206)))
  grid.rect(gp = gpar(fill = "white", col = NA))
  left("b", B, 238, 378, 0.2, seq(0, 0.2, 0.05), 2, "Abundance of clinically important\nresistance plasmids (copies/cell)")
  popViewport()
}

for (ext in c("pdf", "svg", "png")) {
  f <- paste0("Fig6b_Clinically_Important_Resistance_Plasmid_Abundance.", ext)
  switch(ext, pdf = cairo_pdf(f, width = W/72, height = H/72, family = "Arial", bg = "white"),
    svg = svglite::svglite(f, width = W/72, height = H/72, bg = "white"), png = png(f,
      width = W/72, height = H/72, units = "in", res = 600, type = "cairo", bg = "white"))
  draw()
  dev.off()
}
