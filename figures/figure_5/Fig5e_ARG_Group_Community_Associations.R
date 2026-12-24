# Fig5e: Community composition differences associated with ARG-bearing plasmid groups.

N_PERMUTATIONS <- 999L

MIN_GROUP_SIZE <- 3L

BASE_SEED <- 20261125L

SCOPE_ORDER <- c("Overall", "Hospital", "WWTP")

GROUP_ORDER <- c("Target ARG plasmid", "Other plasmids only", "No plasmid detected")

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

families <- read.delim("07.ARG_families.tsv", check.names = FALSE)

metadata <- read.delim("07.sample_ARG_three_groups.tsv", check.names = FALSE)

mag <- as.matrix(read.delim("01.MAG_relative_abundance_matrix.tsv", row.names = 1, check.names = FALSE))

stopifnot(nrow(mag) == 151, all(is.finite(mag)), all(mag >= 0), all(rowSums(mag) > 0))

D <- as.matrix(vegdist(mag, method = "bray"))

write_tsv(data.frame(sample_ID = rownames(D), D, check.names = FALSE), "07.MAG_Bray_Curtis.tsv")

results <- list()

test_objects <- list()

counter <- 0L

for (arg_id in families$ARG_ID) {
    for (scope in SCOPE_ORDER) {
        counter <- counter + 1L
        sub <- metadata[metadata$ARG_ID == arg_id, , drop = FALSE]
        if (scope == "Hospital") 
            sub <- sub[sub$source == "hospital", , drop = FALSE]
        if (scope == "WWTP") 
            sub <- sub[sub$source == "WWTP", , drop = FALSE]
        sub$ARG_group <- factor(sub$ARG_group, levels = GROUP_ORDER)
        rownames(sub) <- sub$sample_ID
        stopifnot(!anyDuplicated(sub$sample_ID), all(sub$sample_ID %in% rownames(D)), !anyNA(sub$ARG_group))
        count <- table(sub$ARG_group)
        seed <- BASE_SEED + 1000L + match(scope, SCOPE_ORDER) * 10L
        row <- data.frame(ARG_ID = arg_id, ARG = families$ARG[families$ARG_ID == arg_id], scope = scope, 
            n_samples = nrow(sub), n_target = as.integer(count[1]), n_other_plasmid = as.integer(count[2]), 
            n_no_plasmid = as.integer(count[3]), R2 = NA_real_, F = NA_real_, df = NA_integer_, P = NA_real_, 
            permutations = 0L, seed = seed, PERMDISP_F = NA_real_, PERMDISP_P = NA_real_, status = "NA: at least one group n < 3", 
            PERMDISP_status = "not tested")
        if (min(count) >= MIN_GROUP_SIZE) {
            distance <- as.dist(D[sub$sample_ID, sub$sample_ID])
            set.seed(seed)
            fit <- adonis2(distance ~ ARG_group, data = sub, permutations = N_PERMUTATIONS, by = "terms")
            row$R2 <- fit["ARG_group", "R2"]
            row$F <- fit["ARG_group", "F"]
            row$df <- fit["ARG_group", "Df"]
            row$P <- fit["ARG_group", "Pr(>F)"]
            row$permutations <- N_PERMUTATIONS
            row$status <- "estimated"
            dispersion <- tryCatch({
                bd <- betadisper(distance, group = sub$ARG_group, type = "median", bias.adjust = TRUE)
                set.seed(seed + 1L)
                bt <- permutest(bd, permutations = N_PERMUTATIONS)
                list(model = bd, test = bt)
            }, error = function(e) e)
            if (inherits(dispersion, "error")) 
                row$PERMDISP_status <- conditionMessage(dispersion)
            else {
                row$PERMDISP_F <- dispersion$test$tab["Groups", "F"]
                row$PERMDISP_P <- dispersion$test$tab["Groups", "Pr(>F)"]
                row$PERMDISP_status <- "estimated"
            }
            test_objects[[paste(arg_id, scope, sep = "_")]] <- list(metadata = sub, PERMANOVA = fit, 
                PERMDISP = dispersion)
        }
        results[[counter]] <- row
    }
}

results <- do.call(rbind, results)

results$P_BH <- NA_real_

valid <- results$status == "estimated"

results$P_BH[valid] <- p.adjust(results$P[valid], method = "BH")

results$PERMDISP_P_BH <- NA_real_

disp_valid <- is.finite(results$PERMDISP_P)

results$PERMDISP_P_BH[disp_valid] <- p.adjust(results$PERMDISP_P[disp_valid], method = "BH")

results$BH_stars <- ifelse(is.na(results$P_BH), "", ifelse(results$P_BH <= 0.0001, "****", ifelse(results$P_BH <= 
    0.001, "***", ifelse(results$P_BH <= 0.01, "**", ifelse(results$P_BH <= 0.050000000000000003, "*", 
    "")))))

write_tsv(results, "07.PERMANOVA_ARG_three_group_results.tsv")

write_tsv(results[, c("ARG_ID", "ARG", "scope", "n_samples", "n_target", "n_other_plasmid", "n_no_plasmid", 
    "status")], "07.ARG_three_group_sample_counts.tsv")

saveRDS(test_objects, "07.PERMANOVA_test_objects.rds")

permutation_records <- lapply(names(test_objects), function(key) {
    obj <- test_objects[[key]]
    f <- attr(obj$PERMANOVA, "F.perm")
    stopifnot(nrow(f) == N_PERMUTATIONS)
    data.frame(ARG_ID = unique(obj$metadata$ARG_ID), scope = sub("^.*_", "", key), permutation = seq_len(nrow(f)), 
        F = as.numeric(f[, 1]))
})

write_tsv(do.call(rbind, permutation_records), "07.PERMANOVA_permutation_F.tsv")

for (metric in c("R2", "P", "P_BH")) {
    matrix_out <- matrix(NA_real_, nrow = length(SCOPE_ORDER), ncol = nrow(families), dimnames = list(SCOPE_ORDER, 
        families$ARG))
    for (i in seq_len(nrow(results))) matrix_out[results$scope[i], results$ARG[i]] <- results[[metric]][i]
    write_tsv(data.frame(scope = rownames(matrix_out), matrix_out, check.names = FALSE), paste0("07.", 
        metric, "_matrix.tsv"))
}

results$ARG_ID <- factor(results$ARG_ID, levels = rev(families$ARG_ID))

results$scope <- factor(results$scope, levels = SCOPE_ORDER)

results$cell_label <- ifelse(is.na(results$R2), "", paste0(sprintf("%.3f", results$R2), ifelse(results$BH_stars == 
    "", "", paste0("\n", results$BH_stars))))

lower <- floor(min(results$R2, na.rm = TRUE) * 100)/100

upper <- ceiling(max(results$R2, na.rm = TRUE) * 100)/100

stopifnot(is.finite(upper), is.finite(lower), upper > lower)

results$text_color <- ifelse(is.na(results$R2), "#666666", ifelse(results$R2 > (lower + upper)/2, "white", 
    "#222222"))

plot <- ggplot(results, aes(scope, ARG_ID, fill = R2)) + geom_tile(color = "white", linewidth = 0.75) + 
    geom_text(aes(label = cell_label, color = text_color), family = "Arial", size = 2.7999999999999998, 
        lineheight = 0.90000000000000002) + scale_color_identity() + scale_fill_gradientn(colours = c("#F0E8F4", 
    "#C2A2CE", "#745486"), values = c(0, 0.55000000000000004, 1), na.value = "#F3F3F3", limits = c(lower, 
    upper), breaks = c(lower, (lower + upper)/2, upper), name = expression(italic(R)^2), guide = guide_colorbar(barheight = grid::unit(3, 
    "cm"), barwidth = grid::unit(0.34999999999999998, "cm"))) + scale_x_discrete(position = "top", expand = c(0, 
    0)) + scale_y_discrete(labels = function(x) parse(text = families$plotmath[match(x, families$ARG_ID)]), 
    expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_minimal(base_family = "Arial", base_size = 9) + 
    theme(panel.grid = element_blank(), panel.border = element_blank(), axis.text = element_text(color = "black"), 
        axis.text.x = element_text(size = 9, angle = 0, hjust = 0.5, margin = margin(b = 6)), axis.text.y = element_text(size = 9), 
        axis.ticks = element_blank(), legend.title = element_text(size = 9), legend.text = element_text(size = 8), 
        plot.margin = margin(5, 5, 5, 5))

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("07.PERMANOVA_ARG_three_group_heatmap.", extension), plot, width = 11.5, height = 8.5, 
        units = "cm", device = device, dpi = 600, bg = "white")
}

