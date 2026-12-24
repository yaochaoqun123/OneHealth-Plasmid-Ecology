# Fig5d: MAG Shannon diversity among three plasmid-detection groups.

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages(library(ggplot2))

write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

GROUP_ORDER <- c("Important plasmid detected", "Other plasmids only", "No plasmid detected")

GROUP_LABELS <- c("Important plasmid", "Other plasmid", "No plasmid")

GROUP_COLORS <- setNames(c("#D66B9F", "#76B7A4", "#86B8D4"), GROUP_ORDER)

mag <- as.matrix(read.delim("01.MAG_relative_abundance_matrix.tsv", row.names = 1, check.names = FALSE))

metadata <- read.delim("03.three_group_sample_metadata.tsv", check.names = FALSE)

stopifnot(is.numeric(mag), all(is.finite(mag)), all(mag >= 0), !anyDuplicated(rownames(mag)), !anyDuplicated(metadata$sample_ID), 
    setequal(rownames(mag), metadata$sample_ID))

metadata <- metadata[match(rownames(mag), metadata$sample_ID), , drop = FALSE]

metadata$group3 <- factor(metadata$group3, levels = GROUP_ORDER)

stopifnot(!anyNA(metadata$group3), all(rowSums(mag) > 0), max(abs(rowSums(mag) - 100)) < 9.9999999999999995e-07)

metadata$MAG_Shannon <- vegan::diversity(mag, index = "shannon", MARGIN = 1, base = exp(1))

stopifnot(all(is.finite(metadata$MAG_Shannon)), all(metadata$MAG_Shannon >= 0))

stopifnot(identical(as.integer(table(metadata$group3)), c(66L, 28L, 57L)))

write_tsv(metadata, "05.sample_MAG_Shannon.tsv")

summary <- do.call(rbind, lapply(GROUP_ORDER, function(g) {
    x <- metadata$MAG_Shannon[metadata$group3 == g]
    data.frame(group3 = g, label = GROUP_LABELS[match(g, GROUP_ORDER)], n = length(x), mean = mean(x), 
        SD = sd(x), median = median(x), Q1 = unname(quantile(x, 0.25)), Q3 = unname(quantile(x, 0.75)), 
        min = min(x), max = max(x))
}))

kw <- kruskal.test(MAG_Shannon ~ group3, data = metadata)

result <- data.frame(metric = "MAG Shannon diversity; natural logarithm", method = kw$method, n_total = nrow(metadata), 
    n_groups = 3, H = unname(kw$statistic), df = unname(kw$parameter), P = kw$p.value, tie_correction = TRUE, 
    p_value_method = "Asymptotic chi-squared", interpretation = "Overall comparison; not a pairwise test")

write_tsv(summary, "05.MAG_Shannon_group_summary.tsv")

write_tsv(result, "05.Kruskal_Wallis_results.tsv")

saveRDS(kw, "05.Kruskal_Wallis_object.rds")

comparisons <- combn(GROUP_ORDER, 2, simplify = FALSE)

pairwise <- do.call(rbind, lapply(comparisons, function(pair) {
    x <- metadata$MAG_Shannon[metadata$group3 == pair[1]]
    y <- metadata$MAG_Shannon[metadata$group3 == pair[2]]
    test <- wilcox.test(x, y, alternative = "two.sided", exact = FALSE, correct = TRUE)
    data.frame(group1 = pair[1], group2 = pair[2], n1 = length(x), n2 = length(y), median1 = median(x), 
        median2 = median(y), W = unname(test$statistic), p_raw = test$p.value)
}))

pairwise$p_BH <- p.adjust(pairwise$p_raw, method = "BH")

pairwise$p_BH_signif <- ifelse(pairwise$p_BH <= 0.0001, "****", ifelse(pairwise$p_BH <= 0.001, "***", 
    ifelse(pairwise$p_BH <= 0.01, "**", ifelse(pairwise$p_BH <= 0.050000000000000003, "*", "ns"))))

pairwise$method <- "Two-sided Wilcoxon rank-sum; asymptotic; ties and continuity corrected"

write_tsv(pairwise, "05.pairwise_Wilcoxon_BH_results.tsv")

plot_tests <- pairwise[pairwise$p_BH_signif != "ns", , drop = FALSE]

if (nrow(plot_tests)) {
    separation <- match(plot_tests$group2, GROUP_ORDER) - match(plot_tests$group1, GROUP_ORDER)
    plot_tests <- plot_tests[order(separation), , drop = FALSE]
    plot_tests$y.position <- max(metadata$MAG_Shannon) * (1.0600000000000001 + 0.12 * (seq_len(nrow(plot_tests)) - 
        1))
} else plot_tests$y.position <- numeric(0)

write_tsv(plot_tests, "05.significance_annotations.tsv")

maximum <- max(metadata$MAG_Shannon)

plot_top <- if (nrow(plot_tests)) max(plot_tests$y.position) + maximum * 0.089999999999999997 else maximum * 
    1.1000000000000001

plot <- ggplot(metadata, aes(group3, MAG_Shannon, fill = group3)) + geom_boxplot(width = 0.55000000000000004, 
    linewidth = 0.5, alpha = 0.45000000000000001, outlier.shape = NA, color = "#333333") + geom_point(aes(color = group3), 
    position = position_jitter(width = 0.12, height = 0, seed = 20261125), size = 1.3, alpha = 0.75, 
    stroke = 0) + scale_fill_manual(values = GROUP_COLORS, guide = "none") + scale_color_manual(values = GROUP_COLORS, 
    guide = "none") + scale_x_discrete(labels = setNames(c("Important plasmid", "Other plasmid", "No plasmid"), 
    GROUP_ORDER)) + scale_y_continuous(limits = c(0, plot_top), expand = expansion(mult = c(0, 0))) + 
    labs(x = NULL, y = "Shannon diversity") + theme_classic(base_family = "Arial", base_size = 9) + theme(axis.text = element_text(size = 8, 
    color = "black"), axis.text.x = element_text(lineheight = 1.1000000000000001, face = "italic", angle = 20, 
    hjust = 1), axis.title.y = element_text(size = 9, margin = margin(r = 6)), axis.line = element_line(linewidth = 0.55000000000000004), 
    axis.ticks = element_line(linewidth = 0.45000000000000001), plot.margin = margin(5, 5, 5, 5))

if (nrow(plot_tests)) plot <- plot + ggpubr::stat_pvalue_manual(plot_tests, label = "p_BH_signif", y.position = "y.position", 
    tip.length = 0.01, bracket.size = 0.34999999999999998, size = 3.5, family = "Arial", hide.ns = FALSE, 
    inherit.aes = FALSE)

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("05.MAG_Shannon_boxplot.", extension), plot, width = 9.4000000000000004, height = 9, 
        units = "cm", device = device, dpi = 600, bg = "white")
}

