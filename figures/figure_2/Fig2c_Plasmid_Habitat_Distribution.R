# Fig2c: Detection rates of priority ARG-bearing plasmids across habitats.

arguments <- commandArgs(trailingOnly = FALSE)

script_file <- sub("^--file=", "", arguments[grepl("^--file=", arguments)])

if (length(script_file)) {
    setwd(dirname(normalizePath(script_file[1], winslash = "/")))
}

suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
    library(svglite)
    library(grid)
})

options(device = function(...) grDevices::png(filename = tempfile(fileext = ".png"), width = 1800, height = 1200, 
    res = 150, type = "cairo", ...))

grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)

set.seed(123)

output_directory <- "."

read_tsv <- function(filename) {
    read.delim(filename, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(), quote = "")
}

write_tsv <- function(data, filename, row_names = FALSE) {
    write.table(data, file.path(output_directory, filename), sep = "\t", row.names = row_names, col.names = if (row_names) 
        NA
    else TRUE, quote = FALSE)
}

habitats <- c("hospital_wastewater", "farm_wastewater", "WWTP_wastewater", "river_water", "hospital_air", 
    "farm_air", "community_air")

groups <- read_tsv("01.group.txt")

groups$Source_type[groups$Source_type == "river_wastewater"] <- "river_water"

air_samples <- scan("01.info_meta_sample_air.txt", what = character(), quiet = TRUE)

water_samples <- scan("01.info_meta_sample_sewage.txt", what = character(), quiet = TRUE)

targets <- read_tsv("01.target_ARG_carrier_plasmids.tsv")

strains <- read_tsv("01.info_strain.txt")

stopifnot(nrow(groups) == 516, !anyDuplicated(groups$SampleID), !anyDuplicated(targets$Plasmid_ID), nrow(targets) == 
    56, !anyDuplicated(strains$ID), length(air_samples) == 365, length(water_samples) == 151, setequal(c(air_samples, 
    water_samples), groups$SampleID))

denominators <- as.integer(table(factor(groups$Source_type, levels = habitats)))

names(denominators) <- habitats

air <- read_tsv("01.merged_plasmid_breadth075_with_ARG_air.tsv")

water <- read_tsv("01.merged_plasmid_breadth075_with_ARG_sewage.tsv")

culture <- read_tsv("01.merged_plasmid_breadth090_with_ARG_strain.tsv")

stopifnot(all(air$sample_ID %in% air_samples), all(water$sample_ID %in% water_samples), all(air$breadth >= 
    0.75), all(water$breadth >= 0.75), all(culture$breadth >= 0.90000000000000002), all(culture$sample_ID %in% 
    strains$ID))

meta <- rbind(air[c("sample_ID", "scaffold")], water[c("sample_ID", "scaffold")])

meta <- unique(meta[meta$scaffold %in% targets$Plasmid_ID, ])

culture$Strain_ID <- culture$sample_ID

culture$sample_ID <- strains$sample_ID[match(culture$Strain_ID, strains$ID)]

culture$In_sample_cohort <- culture$sample_ID %in% groups$SampleID

culture$Is_target <- culture$scaffold %in% targets$Plasmid_ID

write_tsv(culture[c("Strain_ID", "sample_ID", "scaffold", "breadth", "In_sample_cohort", "Is_target")], 
    "04纯菌映射审计.tsv")

culture_pairs <- unique(culture[culture$In_sample_cohort & culture$Is_target, c("sample_ID", "scaffold")])

make_matrix <- function(pairs) {
    matrix_out <- matrix(0L, nrow(groups), nrow(targets), dimnames = list(groups$SampleID, targets$Plasmid_ID))
    if (nrow(pairs)) {
        coordinates <- cbind(match(pairs$sample_ID, groups$SampleID), match(pairs$scaffold, targets$Plasmid_ID))
        stopifnot(!anyNA(coordinates))
        matrix_out[coordinates] <- 1L
    }
    matrix_out
}

meta_matrix <- make_matrix(meta)

culture_matrix <- make_matrix(culture_pairs)

combined <- (meta_matrix | culture_matrix) * 1L

write_tsv(combined, "04全部56质粒_合并样本检出矩阵.tsv", row_names = TRUE)

counts_all <- t(vapply(habitats, function(habitat) {
    colSums(combined[groups$Source_type == habitat, , drop = FALSE])
}, numeric(ncol(combined))))

rownames(counts_all) <- habitats

rates_all <- sweep(counts_all, 1, denominators, "/") * 100

totals <- colSums(combined)

selected <- names(totals)[totals >= 2]

selected <- selected[order(-totals[selected], selected, method = "radix")]

stopifnot(length(selected) == 33, sum(combined) == 256)

counts <- counts_all[, selected, drop = FALSE]

rates <- rates_all[, selected, drop = FALSE]

write_tsv(counts, "04筛选33质粒_生态位检出数.tsv", row_names = TRUE)

write_tsv(rates, "04筛选33质粒_生态位检出率百分比.tsv", row_names = TRUE)

profiles <- sweep(rates, 2, colSums(rates), "/")

hellinger <- sqrt(profiles)

column_tree <- hclust(dist(t(hellinger)), method = "average")

leaf_order <- selected[column_tree$order]

write_tsv(profiles[, leaf_order], "04聚类使用的生态位相对检出分布.tsv", row_names = TRUE)

saveRDS(column_tree, file.path(output_directory, "04质粒聚类树.rds"))

annotation <- targets[match(selected, targets$Plasmid_ID), ]

annotation$ARG_subtype <- annotation$Matched_annotations

annotation$ARG_subtype <- sub("tmexC3;tmexD3;toprJ1", "tmexCD3-toprJ1", annotation$ARG_subtype, fixed = TRUE)

annotation$ARG_subtype <- sub("tmexC1;tmexD1;toprJ1", "tmexCD1-toprJ1", annotation$ARG_subtype, fixed = TRUE)

subtype_levels <- sort(unique(annotation$ARG_subtype))

old_subtype_levels <- c("blaKPC-2", "blaNDM-1", "blaNDM-5", "blaNDM-9", "mcr-1.1", "tet(X4)", "tmexCD3-toprJ1")

old_subtype_colors <- setNames(RColorBrewer::brewer.pal(7, "Set2"), old_subtype_levels)

extra_subtype_colors <- c(`mcr-8.2` = "#B3B3B3", `tmexCD1-toprJ1` = "#B99FCB")

subtype_colors <- c(old_subtype_colors, extra_subtype_colors)[subtype_levels]

stopifnot(!anyNA(subtype_colors))

write_tsv(data.frame(ARG_subtype = subtype_levels, Color = unname(subtype_colors), Color_source = ifelse(subtype_levels %in% 
    old_subtype_levels, "old_Set2_exact", "new_subtype_added")), "04ARG亚型配色.tsv")

short_names <- paste0("p", gsub("_complete|_plas", "", selected))

stopifnot(!anyDuplicated(short_names))

column_manifest <- data.frame(Display_order = seq_along(leaf_order), Plasmid_ID = leaf_order, Short_label = short_names[match(leaf_order, 
    selected)], Target = targets$Target[match(leaf_order, targets$Plasmid_ID)], ARG_subtype = annotation$ARG_subtype[match(leaf_order, 
    selected)], Combined_positive_samples = as.integer(totals[leaf_order]))

write_tsv(column_manifest, "04质粒列聚类顺序与ARG注释.tsv")

write_tsv(data.frame(Source_type = habitats, Total_samples = denominators), "04生态位样本分母.tsv")

format_arg_labels <- function(names) {
    as.expression(lapply(names, function(name) {
        if (startsWith(name, "bla")) {
            bquote(italic("bla")[.(sub("^bla", "", name))])
        }
        else if (name == "tet(X4)") {
            bquote(italic("tet") * "(X4)")
        }
        else {
            bquote(italic(.(name)))
        }
    }))
}

make_heatmap <- function(values, metric) {
    is_rate <- metric == "rate"
    legend_title <- if (is_rate) 
        "Detection rate (%)"
    else "Detection count"
    upper <- ceiling(max(values)/10) * 10
    minimum_positive <- min(values[values > 0])
    color_function <- colorRamp2(c(0, minimum_positive * 0.999, minimum_positive, upper), c("#FFFFFF", 
        "#FFFFFF", "#EEEAE1", "#B67D72"))
    display_values <- values
    raw_legend_ticks <- c(0, upper/2, upper)
    top_annotation <- HeatmapAnnotation(`ARG subtype` = factor(annotation$ARG_subtype, levels = subtype_levels), 
        col = list(`ARG subtype` = subtype_colors), simple_anno_size = unit(0.29999999999999999, "cm"), 
        annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 8, fontfamily = "Arial"), 
        annotation_legend_param = list(title = "ARG subtype", title_gp = gpar(fontsize = 8, fontfamily = "Arial"), 
            labels_gp = gpar(fontsize = 7, fontfamily = "Arial"), labels = format_arg_labels(subtype_levels), 
            nrow = 3, by_row = TRUE))
    Heatmap(display_values, name = legend_title, col = color_function, cluster_rows = FALSE, cluster_columns = as.dendrogram(column_tree), 
        column_dend_reorder = FALSE, show_column_dend = FALSE, row_names_side = "left", row_labels = gsub("_", 
            " ", rownames(values), fixed = TRUE), row_names_gp = gpar(fontsize = 8, fontfamily = "Arial"), 
        column_labels = short_names, column_names_gp = gpar(fontsize = 7, fontfamily = "Arial"), column_names_rot = 45, 
        top_annotation = top_annotation, rect_gp = gpar(col = NA), border = FALSE, width = unit(16, "cm"), 
        height = unit(4.7000000000000002, "cm"), use_raster = FALSE, heatmap_legend_param = list(title = legend_title, 
            title_gp = gpar(fontsize = 8, fontfamily = "Arial"), labels_gp = gpar(fontsize = 7, fontfamily = "Arial"), 
            at = raw_legend_ticks, labels = as.character(raw_legend_ticks), direction = "horizontal", 
            legend_width = unit(5.5, "cm")))
}

for (metric in c("count", "rate")) {
    values <- if (metric == "count") 
        counts
    else rates
    stem <- file.path(output_directory, paste0("04plasmid_detection_", metric, "_clustered"))
    svg_file <- paste0(stem, ".svg")
    svglite(svg_file, width = 20.32/2.54, height = 10.5/2.54, bg = "white")
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(8.0999999999999996, 2.3999999999999999), 
        "cm"))))
    pushViewport(viewport(layout.pos.row = 1))
    rendered <- draw(make_heatmap(values, metric), newpage = FALSE, show_heatmap_legend = FALSE, show_annotation_legend = FALSE, 
        padding = unit(c(2, 4, 4, 4), "mm"))
    popViewport()
    legend_title <- if (metric == "rate") 
        "Detection rate (%)"
    else "Detection count"
    upper <- ceiling(max(values)/10) * 10
    minimum_positive <- min(values[values > 0])
    legend_color_function <- colorRamp2(c(0, minimum_positive * 0.999, minimum_positive, upper), c("#FFFFFF", 
        "#FFFFFF", "#EEEAE1", "#B67D72"))
    continuous_legend <- Legend(title = legend_title, col_fun = legend_color_function, at = c(0, upper/2, 
        upper), direction = "horizontal", legend_width = unit(4.5, "cm"), title_gp = gpar(fontsize = 8, 
        fontfamily = "Arial"), labels_gp = gpar(fontsize = 7, fontfamily = "Arial"))
    arg_legend <- Legend(title = "ARG subtype", labels = format_arg_labels(subtype_levels), legend_gp = gpar(fill = subtype_colors, 
        col = NA), nrow = 3, by_row = TRUE, title_gp = gpar(fontsize = 9, fontfamily = "Arial"), labels_gp = gpar(fontsize = 7, 
        fontfamily = "Arial"))
    bottom_legends <- packLegend(continuous_legend, arg_legend, direction = "horizontal", gap = unit(1.2, 
        "cm"))
    pushViewport(viewport(layout.pos.row = 2))
    draw(bottom_legends, x = unit(0.5, "npc"), y = unit(0.55000000000000004, "npc"), just = c("center", 
        "center"))
    popViewport(2)
    actual_order <- colnames(values)[column_order(rendered)]
    stopifnot(identical(actual_order, leaf_order))
    dev.off()
    rsvg::rsvg_pdf(svg_file, paste0(stem, ".pdf"))
}

if (!is.null(warnings())) {
}

