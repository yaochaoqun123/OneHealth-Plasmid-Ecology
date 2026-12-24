# Fig3b: Plasmid-sharing network clusters, node types and ecological sources.

suppressPackageStartupMessages(library(grid))

a <- commandArgs(FALSE)

BASE <- dirname(normalizePath(sub("^--file=", "", a[grepl("^--file=", a)][1]), winslash = "/"))

read15 <- function(n) read.delim(file.path(BASE, n), check.names = FALSE, stringsAsFactors = FALSE, na.strings = character())

clusters <- read15("15cluster_summary.tsv")

nodes <- read15("15nodes_layout.tsv")

edges <- read15("15display_edges.tsv")

pal <- read15("15habitat_colors.tsv")

colors <- setNames(pal$Color, pal$Habitat)

stopifnot(nrow(clusters) == 26, nrow(edges) == 743, !any(nodes$Sample_type %in% c("swab", "fecal")))

write.table(data.frame(Global_cluster_number = sprintf("Cluster%02d", clusters$Display_rank), Original_cluster_ID = clusters$Cluster_ID, 
    Plasmid_ID = clusters$Plasmid_ID, Plasmid_label = clusters$Plasmid_label, Nodes_n = clusters$Nodes_n), 
    file.path(BASE, "15cluster_display_labels.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

W <- 21

H <- 12.6225

side <- sqrt(pi)/10 * 1.28 * 0.65000000000000002

cr <- side * 1.3/2

ts <- side * 1.3999999999999999

tr <- ts/sqrt(3)

shape <- function(x, y, type, fill, border = NA) {
    gp <- gpar(fill = fill, col = border, lwd = 0.65000000000000002/0.75, lty = "solid")
    if (type == "clinical_isolate") 
        grid.rect(unit(x, "native"), unit(y, "native"), width = unit(side, "native"), height = unit(side, 
            "native"), gp = gp)
    if (type == "wastewater") 
        grid.circle(unit(x, "native"), unit(y, "native"), r = unit(cr, "native"), gp = gp)
    if (type == "air") 
        grid.polygon(unit(x + c(0, -ts/2, ts/2), "native"), unit(y + c(tr, -tr/2, -tr/2), "native"), 
            gp = gp)
}

gene_expr <- function(g) {
    if (startsWith(g, "bla")) 
        bquote(italic(bla)[plain(.(substring(g, 4)))])
    else if (startsWith(g, "mcr")) 
        bquote(italic(.(g)))
    else bquote(italic(.(g)))
}

draw <- function() {
    grid.newpage()
    pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
    for (i in seq_len(nrow(clusters))) {
        c <- clusters[i, ]
        nn <- nodes[nodes$Cluster_ID == c$Cluster_ID, ]
        ee <- edges[edges$Cluster_ID == c$Cluster_ID, ]
        i1 <- match(ee$Node1, nn$Node_ID)
        i2 <- match(ee$Node2, nn$Node_ID)
        same <- nn$Display_habitat[i1] == nn$Display_habitat[i2]
        for (z in c(TRUE, FALSE)) {
            k <- which(same == z)
            if (length(k)) 
                grid.segments(unit(nn$X_cm[i1[k]], "native"), unit(nn$Y_cm[i1[k]], "native"), unit(nn$X_cm[i2[k]], 
                  "native"), unit(nn$Y_cm[i2[k]], "native"), gp = gpar(col = adjustcolor(if (z) 
                  "#C2C2C2"
                else "#D07832", alpha.f = 0.90000000000000002), lwd = 0.65000000000000002/0.75))
        }
        for (j in seq_len(nrow(nn))) shape(nn$X_cm[j], nn$Y_cm[j], nn$Sample_type[j], colors[nn$Display_habitat[j]])
        x <- c$Box_x_cm + c$Box_width_cm/2
        yt <- c$Box_y_cm + c$Box_height_cm
        title <- paste0(sprintf("Cluster%02d", c$Display_rank), ": ", c$Plasmid_label)
        grid.text(title, unit(x, "native"), unit(yt - 0.13, "native"), gp = gpar(fontfamily = "Arial", 
            fontsize = if (i == 1) 
                7.5
            else 5.7999999999999998))
        gx <- gene_expr(c$Important_ARGs)
        label <- bquote(plain("(") * .(gx) * .(paste0(", n=", c$Nodes_n, ")")))
        grid.text(label, unit(x, "native"), unit(yt - 0.42999999999999999, "native"), gp = gpar(fontfamily = "Arial", 
            fontsize = if (i == 1) 
                6.5
            else 5.5))
    }
    legtext <- function(text, x, y, size = 6) grid.text(text, unit(x, "native"), unit(y, "native"), just = "left", 
        gp = gpar(fontfamily = "Arial", fontsize = size))
    textwidth <- function(text) convertWidth(grobWidth(textGrob(text, gp = gpar(fontfamily = "Arial", 
        fontsize = 6))), "cm", valueOnly = TRUE)
    color_labels <- names(colors)
    shape_labels <- c("Clinical isolate", "Water sample", "Air sample")
    edge_labels <- c("Intra-habitat", "Inter-habitat")
    color_widths <- vapply(color_labels, textwidth, numeric(1)) + 0.16 + 0.12 + 0.28000000000000003
    shape_widths <- vapply(shape_labels, textwidth, numeric(1)) + 0.22 + 0.12 + 0.28000000000000003
    edge_widths <- vapply(edge_labels, textwidth, numeric(1)) + 0.40000000000000002 + 0.12 + 0.28000000000000003
    widths <- c(sum(color_widths), sum(shape_widths), sum(edge_widths))
    gap <- 0.55000000000000004
    left <- (W - sum(widths) - 2 * gap)/2
    starts <- left + c(0, widths[1] + gap, widths[1] + widths[2] + 2 * gap)
    for (i in 1:3) legtext(c("Node color", "Node shape", "Edge")[i], starts[i], 0.71999999999999997, 
        6.2000000000000002)
    x <- starts[1]
    for (i in seq_along(colors)) {
        grid.rect(unit(x + 0.080000000000000002, "native"), unit(0.32000000000000001, "native"), width = unit(0.16, 
            "native"), height = unit(0.16, "native"), gp = gpar(fill = colors[i], col = NA))
        legtext(color_labels[i], x + 0.28000000000000003, 0.32000000000000001)
        x <- x + color_widths[i]
    }
    x <- starts[2]
    types <- c("clinical_isolate", "wastewater", "air")
    for (i in 1:3) {
        shape(x + 0.11, 0.32000000000000001, types[i], NA, "black")
        legtext(shape_labels[i], x + 0.34000000000000002, 0.32000000000000001)
        x <- x + shape_widths[i]
    }
    x <- starts[3]
    for (i in 1:2) {
        grid.segments(unit(x, "native"), unit(0.32000000000000001, "native"), unit(x + 0.40000000000000002, 
            "native"), unit(0.32000000000000001, "native"), gp = gpar(col = adjustcolor(c("#C2C2C2", 
            "#D07832")[i], alpha.f = 0.90000000000000002), lwd = 0.65000000000000002/0.75))
        legtext(edge_labels[i], x + 0.52000000000000002, 0.32000000000000001)
        x <- x + edge_widths[i]
    }
    popViewport()
}

cairo_pdf(file.path(BASE, "15all_plasmid_network_clusters.pdf"), width = W/2.54, height = H/2.54, family = "Arial")

draw()

dev.off()

svg(file.path(BASE, "15all_plasmid_network_clusters.svg"), width = W/2.54, height = H/2.54, family = "Arial")

draw()

dev.off()

png(file.path(BASE, "15all_plasmid_network_clusters_preview.png"), width = W/2.54, height = H/2.54, units = "in", 
    res = 220, type = "cairo", family = "Arial")

draw()

dev.off()

