# Fig5a: Mantel correlations between microbial community and plasmid composition.

N_PERMUTATIONS <- 999L

N_BOOTSTRAPS <- 999L

PANEL_ORDER <- c("Overall", "Hospital", "WWTP")

PERMUTATION_SEEDS <- c(Overall = 20261125L, Hospital = 20261125L, WWTP = 20261127L)

BOOTSTRAP_SEEDS <- c(Overall = 20261201L, Hospital = 20261202L, WWTP = 20261203L)

FIGURE_WIDTH_CM <- 21.5

FIGURE_HEIGHT_CM <- 7.5

PANEL_SPACING_MM <- 8

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

read_matrix <- function(file) {
    x <- read.delim(file, row.names = 1, check.names = FALSE)
    stopifnot(all(vapply(x, is.numeric, logical(1))), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
    x <- as.matrix(x)
    stopifnot(all(is.finite(x)), all(x >= 0))
    x
}

plasmid <- read_matrix("01.plasmid_FPKM_matrix.tsv")

mag <- read_matrix("01.MAG_relative_abundance_matrix.tsv")

stopifnot(setequal(rownames(plasmid), rownames(mag)))

mag <- mag[rownames(plasmid), , drop = FALSE]

stopifnot(all(rowSums(mag) > 0), max(abs(rowSums(mag) - 100)) < 9.9999999999999995e-07)

metadata_all <- read.delim("01.sample_groups.tsv", check.names = FALSE)

stopifnot(!anyDuplicated(metadata_all$SampleID))

metadata <- metadata_all[match(rownames(plasmid), metadata_all$SampleID), , drop = FALSE]

stopifnot(identical(metadata$SampleID, rownames(plasmid)))

metadata$source <- sub("_wastewater$", "", metadata$Source_type)

metadata$plasmid_total_FPKM <- rowSums(plasmid)

metadata$plasmid_positive <- metadata$plasmid_total_FPKM > 0

metadata$MAG_total_percent <- rowSums(mag)

write_tsv(metadata, "02.sample_selection_QC.tsv")

palette <- read.delim("01.FigureS_genus_colors.tsv")

color_by_taxon <- setNames(palette$color, palette$taxon)

PANEL_COLORS <- c(Overall = unname(color_by_taxon["Trichococcus"]), Hospital = unname(color_by_taxon["Acinetobacter"]), 
    WWTP = unname(color_by_taxon["Propionicimonas"]))

stopifnot(!anyNA(PANEL_COLORS))

write_tsv(data.frame(panel = PANEL_ORDER, color = unname(PANEL_COLORS[PANEL_ORDER])), "02.panel_colors.tsv")

bootstrap_trend <- function(x, y, index, n, seed) {
    grid <- seq(min(x), max(x), length.out = 200)
    estimates <- matrix(NA_real_, nrow = N_BOOTSTRAPS, ncol = length(grid))
    set.seed(seed)
    for (b in seq_len(N_BOOTSTRAPS)) {
        count <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
        w <- count[index[, 1]] * count[index[, 2]]
        sw <- sum(w)
        if (sw <= 0) 
            next
        mx <- sum(w * x)/sw
        my <- sum(w * y)/sw
        denominator <- sum(w * (x - mx)^2)
        if (denominator <= .Machine$double.eps) 
            next
        slope <- sum(w * (x - mx) * (y - my))/denominator
        estimates[b, ] <- my + slope * (grid - mx)
    }
    valid <- complete.cases(estimates)
    stopifnot(sum(valid) >= 0.94999999999999996 * N_BOOTSTRAPS)
    ordinary_fit <- lm(y ~ x)
    list(curve = data.frame(MAG_Bray_Curtis = grid, fitted = predict(ordinary_fit, newdata = data.frame(x = grid)), 
        lower = apply(estimates[valid, , drop = FALSE], 2, quantile, probs = 0.025000000000000001), upper = apply(estimates[valid, 
            , drop = FALSE], 2, quantile, probs = 0.97499999999999998)), fit = ordinary_fit, successful_bootstraps = sum(valid))
}

results <- list()

pairs_list <- list()

curves <- list()

perm_list <- list()

fit_objects <- list()

for (panel in PANEL_ORDER) {
    selected <- metadata$plasmid_positive
    if (panel == "Hospital") 
        selected <- selected & metadata$source == "hospital"
    if (panel == "WWTP") 
        selected <- selected & metadata$source == "WWTP"
    ids <- metadata$SampleID[selected]
    n <- length(ids)
    stopifnot(n >= 3)
    dm <- vegdist(mag[ids, , drop = FALSE], method = "bray")
    dp <- vegdist(plasmid[ids, , drop = FALSE], method = "bray")
    stopifnot(all(is.finite(dm)), all(is.finite(dp)))
    sm <- as.matrix(dm)
    sp <- as.matrix(dp)
    index <- which(lower.tri(sm), arr.ind = TRUE)
    x <- sm[index]
    y <- sp[index]
    set.seed(PERMUTATION_SEEDS[panel])
    test <- mantel(dm, dp, method = "pearson", permutations = N_PERMUTATIONS)
    r <- unname(test$statistic)
    p <- (1 + sum(abs(test$perm) >= abs(r) - sqrt(.Machine$double.eps)))/(N_PERMUTATIONS + 1)
    stopifnot(abs(cor(x, y) - r) < 1e-10, length(x) == n * (n - 1)/2)
    trend <- bootstrap_trend(x, y, index, n, BOOTSTRAP_SEEDS[panel])
    results[[panel]] <- data.frame(panel = panel, n_samples = n, n_pairs = length(x), mantel_r = r, p_two_sided = p, 
        permutations = N_PERMUTATIONS, permutation_seed = PERMUTATION_SEEDS[panel], trend_intercept = unname(coef(trend$fit)[1]), 
        trend_slope = unname(coef(trend$fit)[2]), successful_bootstraps = trend$successful_bootstraps, 
        bootstrap_seed = BOOTSTRAP_SEEDS[panel])
    pairs_list[[panel]] <- data.frame(panel = panel, sample_1 = ids[index[, 1]], sample_2 = ids[index[, 
        2]], MAG_Bray_Curtis = x, plasmid_Bray_Curtis = y)
    curves[[panel]] <- data.frame(panel = panel, trend$curve)
    perm_list[[panel]] <- data.frame(panel = panel, permutation = seq_len(N_PERMUTATIONS), mantel_r = test$perm)
    fit_objects[[panel]] <- list(mantel = test, linear_trend = trend$fit)
    write_tsv(data.frame(sample_ID = ids, sm, check.names = FALSE), paste0("02.", panel, "_MAG_Bray_Curtis.tsv"))
    write_tsv(data.frame(sample_ID = ids, sp, check.names = FALSE), paste0("02.", panel, "_plasmid_Bray_Curtis.tsv"))
}

results <- do.call(rbind, results)

rownames(results) <- NULL

results$p_BH_three_panels <- p.adjust(results$p_two_sided, method = "BH")

stopifnot(identical(as.integer(results$n_samples), c(94L, 73L, 20L)))

pairs <- do.call(rbind, pairs_list)

curves <- do.call(rbind, curves)

write_tsv(results, "02.Mantel_results.tsv")

write_tsv(pairs, "02.distance_pairs.tsv")

write_tsv(curves, "02.trend_95CI.tsv")

write_tsv(do.call(rbind, perm_list), "02.Mantel_permutations.tsv")

saveRDS(fit_objects, "02.Mantel_trend_objects.rds")

pairs$panel <- factor(pairs$panel, levels = PANEL_ORDER)

curves$panel <- factor(curves$panel, levels = PANEL_ORDER)

annotations <- data.frame(panel = factor(results$panel, levels = PANEL_ORDER), label = sprintf("atop(plain(Mantel)~italic(r) == %.3f, italic(P) == %.3f)", 
    results$mantel_r, results$p_two_sided))

panel_labels <- setNames(c("Overall", "Hospital", "WWTP"), PANEL_ORDER)

p <- ggplot(pairs, aes(MAG_Bray_Curtis, plasmid_Bray_Curtis)) + geom_ribbon(data = curves, aes(x = MAG_Bray_Curtis, 
    ymin = lower, ymax = upper), inherit.aes = FALSE, fill = "#B5B5B5", alpha = 0.29999999999999999) + 
    geom_point(aes(color = panel), size = 0.84999999999999998, alpha = 0.41999999999999998, stroke = 0) + 
    geom_line(data = curves, aes(x = MAG_Bray_Curtis, y = fitted), inherit.aes = FALSE, color = "#555555", 
        linewidth = 0.65000000000000002) + geom_label(data = annotations, aes(x = 0.029999999999999999, 
    y = 0.96999999999999997, label = label), inherit.aes = FALSE, hjust = 0, vjust = 1, family = "Arial", 
    size = 2.6000000000000001, lineheight = 1.1200000000000001, fill = "white", alpha = 0.90000000000000002, 
    linewidth = 0, label.padding = grid::unit(0.59999999999999998, "mm"), parse = TRUE) + facet_wrap(~panel, 
    nrow = 1, labeller = as_labeller(panel_labels)) + scale_color_manual(values = PANEL_COLORS, guide = "none") + 
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) + scale_y_continuous(breaks = c(0, 
    0.25, 0.5, 0.75, 1), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.02)) + labs(x = "Microbial composition dissimilarity", 
    y = "Plasmid composition dissimilarity") + theme_classic(base_family = "Arial", base_size = 9) + 
    theme(strip.background = element_rect(fill = "white", color = "black", linewidth = 0.59999999999999998), 
        strip.text = element_text(size = 9, color = "black", margin = margin(3, 2, 3, 2)), axis.text = element_text(size = 8, 
            color = "black"), axis.title = element_text(size = 9), axis.title.x = element_text(margin = margin(t = 6)), 
        axis.title.y = element_text(margin = margin(r = 6)), axis.line = element_line(linewidth = 0.55000000000000004), 
        axis.ticks = element_line(linewidth = 0.45000000000000001), panel.spacing = grid::unit(PANEL_SPACING_MM, 
            "mm"), plot.margin = margin(4, 4, 4, 4))

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("02.Mantel_three_panels.", extension), p, width = FIGURE_WIDTH_CM, height = FIGURE_HEIGHT_CM, 
        units = "cm", device = device, dpi = 600, bg = "white")
}

