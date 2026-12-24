# Figure 6e (Fig6e): Resistome risk scores for 87 hospital surface swabs.

library(grid)

tab <- function(pattern, header = TRUE) {
  files <- Sys.glob(pattern)
  if (!length(files))
    files <- Sys.glob(file.path("..", pattern))
  stopifnot(length(files) == 1)
  read.delim(files[1], fileEncoding = "UTF-8-BOM", header = header, check.names = FALSE)
}

surface_swabs <- function(data) {
  excluded <- data$group_final == "Healthcare workers"
  stopifnot(!anyDuplicated(data$sample), sum(excluded) == 3, setequal(data$sample[excluded],
    c("SZJE1W1-6-20", "SHNE1W2-28-19", "SGDE2W1-16-19")))
  result <- data[!excluded, , drop = FALSE]
  stopifnot(nrow(result) == 87, length(unique(result$group_final)) == 5, all(is.finite(result$resistome_risk)))
  result
}


e <- surface_swabs(tab("03.*/0data.txt"))

E <- split(e$resistome_risk, e$group_final)
E <- E[order(sapply(E, median), decreasing = TRUE)]

orig <- c("Patient-contact medical devices", "Shared ward facilities", "Department-level shared equipment",
  "Ward restroom handwashing facilities", "Outpatient clinic equipment")
stopifnot(setequal(names(E), orig))

stopifnot(nrow(e) == 87, !anyDuplicated(e$sample), all(is.finite(unlist(E))))

pal <- c("#9168B4", "#D46299", "#592C72", "#84B4D6", "#67B7A1", "#A9CD7E", "#F2B26A")

swcol <- setNames(pal[1:5], orig)
swname <- setNames(c("Patient-contact\nmedical devices", "Shared ward\nfacilities", "Department-level\nshared equipment",
  "Ward restroom\nhandwashing\nfacilities", "Outpatient clinic\nequipment"), orig)

W <- 375
H <- 295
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

draw <- function() {
  set.seed(123)
  # Preserve the jitter sequence of the preceding panels.
  invisible(runif(1138))
  grid.newpage()
  pushViewport(viewport(xscale = c(466, 466 + W), yscale = c(-300, H - 300)))
  grid.rect(gp = gpar(fill = "white", col = NA))
  panel(475, 316, "e")
  l <- 555
  r <- 827
  top <- 332
  bot <- 562
  x <- function(v) l + 3 + v * 0.9
  yy <- top + (seq_along(E) - 0.5) * (bot - top)/length(E)
  seg(l, top, l, bot)
  seg(l, bot, r, bot)
  for (j in seq_along(E)) {
    name <- names(E)[j]
    txt(l - 6, yy[j], swname[[name]], 9, "right")
    box(E[[j]], yy[j], x, swcol[[name]], TRUE)
  }
  ticks <- seq(0, 250, 50)
  seg(x(ticks), bot, x(ticks), bot + 3)
  txt(x(ticks), bot + 10, ticks)
  txt((l + r)/2, bot + 23, "Resistome risk score", 10)
  popViewport()
}

for (ext in c("pdf", "svg", "png")) {
  f <- paste0("Fig6e_Hospital_Surface_Swab_Resistome_Risk.", ext)
  switch(ext, pdf = cairo_pdf(f, width = W/72, height = H/72, family = "Arial", bg = "white"),
    svg = svglite::svglite(f, width = W/72, height = H/72, bg = "white"), png = png(f,
      width = W/72, height = H/72, units = "in", res = 600, type = "cairo", bg = "white"))
  draw()
  dev.off()
}
