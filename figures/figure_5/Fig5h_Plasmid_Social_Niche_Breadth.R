# Fig5h: Plasmid social niche breadth against all-sample and plasmid-positive backgrounds.

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages({
    library(ggplot2)
    library(grid)
    library(gtable)
})

COLORS <- c(`Single habitat` = "#76B7A4", `Multiple habitats` = "#86B8D4")

write_tsv <- function(x, file) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

observed_151 <- read.delim("10.Overall.Plasmid_SNB.tsv", check.names = FALSE)

random_151 <- read.delim("10.Overall.Random_SNB.tsv", check.names = FALSE)

observed_94 <- read.delim("12.Plasmid_SNB.tsv", check.names = FALSE)

random_94 <- read.delim("12.Random_SNB.tsv", check.names = FALSE)

stopifnot(nrow(observed_151) == 27, nrow(observed_94) == 27, setequal(observed_151$Plasmid_ID, observed_94$Plasmid_ID))

i <- match(observed_151$Plasmid_ID, observed_94$Plasmid_ID)

stopifnot(all(abs(observed_151$SNB - observed_94$SNB[i]) < 9.9999999999999998e-13), all(observed_151$N_positive == 
    observed_94$N_positive[i]), all(observed_151$Habitat_type == observed_94$Habitat_type[i]))

observed_151$Background_n <- 151L

observed_94$Background_n <- 94L

random_151$Background_n <- 151L

random_94$Background_n <- 94L

write_tsv(rbind(observed_151, observed_94), "13.plotted_plasmid_SNB.tsv")

reference_cols <- c("N_samples", "Random_mean", "Random_min", "Random_max", "N_repeats", "N_invalid_repeats", 
    "Background_n")

write_tsv(rbind(random_151[, reference_cols], random_94[, reference_cols]), "13.plotted_random_SNB.tsv")

make_panel <- function(observed, random, label) {
    observed$Habitat_type <- factor(observed$Habitat_type, levels = names(COLORS))
    observed$Panel <- label
    random$Panel <- label
    ggplot() + geom_ribbon(data = random, aes(x = N_samples, ymin = Random_min, ymax = Random_max), fill = "#E4E4E4") + 
        geom_line(data = random, aes(x = N_samples, y = Random_mean), color = "#777777", linetype = "dashed", 
            linewidth = 0.55000000000000004) + geom_point(data = observed, aes(x = N_positive, y = SNB, 
        color = Habitat_type), size = 2.1000000000000001, alpha = 0.90000000000000002) + scale_color_manual(values = COLORS, 
        drop = FALSE, name = "Habitat") + scale_x_continuous(breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = c(0.040000000000000001, 
        0.059999999999999998))) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 
        0.070000000000000007))) + facet_wrap(~Panel) + labs(x = "Number of positive samples", y = "SNB") + 
        theme_classic(base_family = "Arial", base_size = 9) + theme(axis.text = element_text(size = 8, 
        color = "black"), axis.title = element_text(size = 9), strip.background = element_blank(), strip.text = element_text(size = 9, 
        color = "black", margin = margin(3, 2, 3, 2)), legend.position = "top", legend.title = element_text(face = "bold", 
        size = 9), legend.text = element_text(size = 8), plot.margin = margin(4, 3, 2, 3))
}

left <- make_panel(observed_151, random_151, "Overall")

right <- make_panel(observed_94, random_94, "Plasmid-postive")

metrics_file <- tempfile(pattern = "13.layout_metrics_", tmpdir = ".", fileext = ".pdf")

cairo_pdf(metrics_file, width = 19/2.54, height = 9.1999999999999993/2.54, family = "Arial")

with_legend <- ggplotGrob(left)

legend_index <- which(grepl("^guide-box", with_legend$layout$name) & vapply(with_legend$grobs, inherits, 
    logical(1), "gtable"))

stopifnot(length(legend_index) >= 1)

legend <- with_legend$grobs[[legend_index[1]]]

g_left <- ggplotGrob(left + theme(legend.position = "none"))

g_right <- ggplotGrob(right + theme(legend.position = "none"))

stopifnot(length(g_left$widths) == length(g_right$widths), length(g_left$heights) == length(g_right$heights))

shared_widths <- unit.pmax(g_left$widths, g_right$widths)

shared_heights <- unit.pmax(g_left$heights, g_right$heights)

g_left$widths <- g_right$widths <- shared_widths

g_left$heights <- g_right$heights <- shared_heights

panel_left <- g_left$layout[grepl("^panel", g_left$layout$name), c("t", "b", "l", "r")]

panel_right <- g_right$layout[grepl("^panel", g_right$layout$name), c("t", "b", "l", "r")]

stopifnot(identical(unname(as.matrix(panel_left)), unname(as.matrix(panel_right))), identical(g_left$widths, 
    g_right$widths), identical(g_left$heights, g_right$heights))

combined <- gtable(widths = unit.c(unit(1, "null"), unit(4, "mm"), unit(1, "null")), heights = unit.c(grobHeight(legend) + 
    unit(1, "mm"), unit(1, "null")))

combined <- gtable_add_grob(combined, legend, t = 1, l = 1, r = 3, clip = "off")

combined <- gtable_add_grob(combined, g_left, t = 2, l = 1, clip = "off")

combined <- gtable_add_grob(combined, g_right, t = 2, l = 3, clip = "off")

write_tsv(data.frame(Panel = c("Overall", "Plasmid-postive"), Background_n = c(151, 94), N_plasmids = c(27, 
    27), Independent_y_axis = TRUE, Common_y_limits = FALSE, Panel_rows_equal = TRUE, Panel_columns_equal = TRUE, 
    Panel_widths_equal = TRUE, Panel_heights_equal = TRUE), "13.panel_alignment_QC.tsv")

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("13.SNB_two_backgrounds_scatter.", extension), combined, width = 19, height = 9.1999999999999993, 
        units = "cm", device = device, dpi = 600, bg = "white")
}

dev.off()

unlink(metrics_file)

