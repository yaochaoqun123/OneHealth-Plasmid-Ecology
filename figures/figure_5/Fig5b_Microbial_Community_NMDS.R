# Fig5b: Microbial community NMDS among three plasmid-detection groups.

N_PERMUTATIONS <- 999L

BASE_SEED <- 20261125L

USE_PREVIOUS_NMDS <- TRUE

FIGURE_WIDTH_CM <- 14

FIGURE_HEIGHT_CM <- 9

GROUP_ORDER <- c("Important plasmid detected", "Other plasmids only", "No plasmid detected")

GROUP_FILL <- setNames(c("#D66B9F", "#76B7A4", "#86B8D4"), GROUP_ORDER)

GROUP_OUTLINE <- GROUP_FILL

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

read_abundance <- function(file) {
    x <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !anyDuplicated(rownames(x)))
    x
}

format_test <- function(test, model) {
    out <- as.data.frame(test)
    out$term <- rownames(out)
    rownames(out) <- NULL
    out$model <- model
    out
}

plasmid <- read_abundance("01.plasmid_FPKM_matrix.tsv")

mag <- read_abundance("01.MAG_relative_abundance_matrix.tsv")

stopifnot(setequal(rownames(plasmid), rownames(mag)))

mag <- mag[rownames(plasmid), , drop = FALSE]

stopifnot(nrow(mag) == 151, all(rowSums(mag) > 0), max(abs(rowSums(mag) - 100)) < 9.9999999999999995e-07)

reference <- read.delim("01.important_33_plasmids_reference.tsv", check.names = FALSE)

important_ids <- reference$Plasmid_ID

stopifnot(length(important_ids) == 33, !anyDuplicated(important_ids), all(important_ids %in% colnames(plasmid)))

other_ids <- setdiff(colnames(plasmid), important_ids)

raw_groups <- read.delim("01.sample_groups.tsv", check.names = FALSE)

stopifnot(!anyDuplicated(raw_groups$SampleID))

raw_groups <- raw_groups[match(rownames(mag), raw_groups$SampleID), , drop = FALSE]

stopifnot(identical(raw_groups$SampleID, rownames(mag)))

important_positive <- rowSums(plasmid[, important_ids, drop = FALSE] > 0) > 0

any_positive <- rowSums(plasmid) > 0

metadata <- data.frame(sample_ID = rownames(mag), group3 = factor(ifelse(important_positive, GROUP_ORDER[1], 
    ifelse(any_positive, GROUP_ORDER[2], GROUP_ORDER[3])), levels = GROUP_ORDER), important_plasmids_detected = rowSums(plasmid[, 
    important_ids, drop = FALSE] > 0), important_total_FPKM = rowSums(plasmid[, important_ids, drop = FALSE]), 
    other_total_FPKM = rowSums(plasmid[, other_ids, drop = FALSE]), plasmid_total_FPKM = rowSums(plasmid), 
    MAG_total_percent = rowSums(mag), source = factor(sub("_wastewater$", "", raw_groups$Source_type)), 
    season = factor(c(S = "spring", X = "summer", A = "autumn", W = "winter")[substr(rownames(mag), 1, 
        1)]), province = factor(substr(rownames(mag), 2, 3)))

metadata$important_plasmid_IDs <- vapply(seq_len(nrow(plasmid)), function(i) paste(important_ids[plasmid[i, 
    important_ids] > 0], collapse = ";"), character(1))

rownames(metadata) <- metadata$sample_ID

stopifnot(!anyNA(metadata), identical(as.integer(table(metadata$group3)), c(66L, 28L, 57L)))

write_tsv(metadata, "03.three_group_sample_metadata.tsv")

write_tsv(data.frame(group = GROUP_ORDER, n_samples = as.integer(table(metadata$group3)), fill_color = unname(GROUP_FILL), 
    outline_color = unname(GROUP_OUTLINE)), "03.group_summary.tsv")

write_tsv(as.data.frame(table(metadata$group3, metadata$source)), "03.group_source_counts.tsv")

bray <- vegdist(mag, method = "bray")

bray_square <- as.matrix(bray)

write_tsv(data.frame(sample_ID = rownames(mag), bray_square, check.names = FALSE), "03.MAG_Bray_Curtis.tsv")

if (USE_PREVIOUS_NMDS) {
    nmds <- readRDS("01.previous_NMDS_fit.rds")
    stopifnot(nmds$ndim == 2, nmds$nobj == nrow(mag), identical(rownames(nmds$points), rownames(mag)))
    input_error <- max(abs(nmds$diss - bray_square[cbind(nmds$iidx, nmds$jidx)]))
    stopifnot(input_error < sqrt(.Machine$double.eps), max(abs(sort(nmds$diss) - sort(as.numeric(bray)))) < 
        1e-10)
    nmds_origin <- "Reused validated identical-distance NMDS; seed 20261125; try=50; trymax=200"
} else {
    set.seed(BASE_SEED)
    nmds <- metaMDS(bray, k = 2, try = 50, trymax = 200, autotransform = FALSE, wascores = FALSE, trace = 1)
    input_error <- 0
    nmds_origin <- "Recomputed from current Bray-Curtis matrix"
}

saveRDS(nmds, "03.NMDS_object.rds")

site_scores <- as.data.frame(scores(nmds, display = "sites"))

coordinates <- cbind(metadata, site_scores[metadata$sample_ID, , drop = FALSE])

write_tsv(coordinates, "03.NMDS_sample_coordinates.tsv")

write_tsv(data.frame(k = 2, stress = nmds$stress, tries = nmds$tries, repeated_best = nmds$converged, 
    seed = BASE_SEED, max_input_distance_error = input_error, origin = nmds_origin), "03.NMDS_diagnostics.tsv")

set.seed(BASE_SEED + 10L)

global <- adonis2(bray ~ group3, data = metadata, permutations = N_PERMUTATIONS, by = "terms")

set.seed(BASE_SEED + 11L)

adjusted <- adonis2(bray ~ source + season + province + group3, data = metadata, permutations = N_PERMUTATIONS, 
    by = "margin")

dispersion <- betadisper(bray, group = metadata$group3, type = "median", bias.adjust = TRUE)

set.seed(BASE_SEED + 12L)

dispersion_test <- permutest(dispersion, permutations = N_PERMUTATIONS)

write_tsv(format_test(global, "three_groups_only"), "03.PERMANOVA_global.tsv")

write_tsv(format_test(adjusted, "source_season_province_adjusted"), "03.PERMANOVA_adjusted.tsv")

write_tsv(format_test(dispersion_test$tab, "median_bias_adjusted"), "03.PERMDISP_global.tsv")

write_tsv(data.frame(sample_ID = metadata$sample_ID, group3 = metadata$group3, distance_to_group_median = dispersion$distances), 
    "03.dispersion_sample_distances.tsv")

saveRDS(list(global = global, adjusted = adjusted, dispersion = dispersion, dispersion_test = dispersion_test), 
    "03.community_test_objects.rds")

summary <- data.frame(total_samples = nrow(mag), important = 66, other_only = 28, not_detected = 57, 
    NMDS_stress = nmds$stress, PERMANOVA_R2 = global["group3", "R2"], PERMANOVA_P = global["group3", 
        "Pr(>F)"], adjusted_R2 = adjusted["group3", "R2"], adjusted_P = adjusted["group3", "Pr(>F)"], 
    PERMDISP_P = dispersion_test$tab["Groups", "Pr(>F)"], permutations = N_PERMUTATIONS)

write_tsv(summary, "03.community_analysis_summary.tsv")

range_x <- range(coordinates$NMDS1)

range_y <- range(coordinates$NMDS2)

span <- max(diff(range_x), diff(range_y)) * 1.1000000000000001

limits_x <- mean(range_x) + c(-0.5, 0.5) * span

limits_y <- mean(range_y) + c(-0.5, 0.5) * span

coordinates$source <- factor(coordinates$source, levels = c("hospital", "WWTP", "farm", "river"))

main <- ggplot(coordinates, aes(NMDS1, NMDS2, color = group3)) + stat_ellipse(aes(group = group3), type = "t", 
    level = 0.94999999999999996, linetype = 2, linewidth = 0.55000000000000004, show.legend = FALSE) + 
    geom_point(aes(shape = source), size = 2.1000000000000001, stroke = 0.59999999999999998, alpha = 0.80000000000000004) + 
    scale_color_manual(values = GROUP_FILL, labels = c("Important plasmid", "Other plasmid", "No plasmid"), 
        name = "Plasmid group") + scale_shape_manual(values = c(hospital = 16, WWTP = 17, farm = 15, 
    river = 18), labels = c(hospital = "Hospital", WWTP = "WWTP", farm = "Farm", river = "River"), name = "Source") + 
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) + coord_fixed(1, xlim = limits_x, 
    ylim = limits_y) + labs(x = "NMDS1", y = "NMDS2") + guides(color = guide_legend(order = 1, nrow = 1, 
    override.aes = list(shape = 16, size = 2.5, alpha = 1)), shape = guide_legend(order = 2, nrow = 1, 
    override.aes = list(color = "#555555", shape = c(1, 2, 0, 5), fill = NA, size = 2.5, stroke = 0.69999999999999996, 
        alpha = 1))) + theme_classic(base_family = "Arial", base_size = 9) + theme(panel.border = element_blank(), 
    axis.line = element_line(color = "black", linewidth = 0.55000000000000004), axis.text = element_text(size = 8, 
        color = "black"), axis.title = element_text(size = 9))

annotation_data <- data.frame(x = rep(limits_x[1] + 0.035000000000000003 * span, 2), y = limits_y[2] - 
    c(0.055, 0.13500000000000001) * span, label = c(sprintf("italic(R)^2 == %.3f", summary$PERMANOVA_R2), 
    sprintf("italic(P) == %.3f", summary$PERMANOVA_P)))

plot <- main + geom_text(data = annotation_data, aes(x = x, y = y, label = label), inherit.aes = FALSE, 
    parse = TRUE, hjust = 0, vjust = 1, family = "Arial", size = 2.7999999999999998) + theme(legend.position = "bottom", 
    legend.box = "vertical", legend.box.just = "left", legend.title = element_text(family = "Arial", 
        size = 8, face = "bold"), legend.text = element_text(family = "Arial", size = 7.5), legend.key.size = grid::unit(3, 
        "mm"), legend.spacing.y = grid::unit(1, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, 
        "mm"), legend.spacing = grid::unit(1, "mm"), plot.margin = margin(5, 5, 5, 5))

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("03.NMDS_three_groups.", extension), plot, width = FIGURE_WIDTH_CM, height = FIGURE_HEIGHT_CM, 
        units = "cm", device = device, dpi = 600, bg = "white")
}

