# Fig5g: Variation in plasmid composition explained by community, habitat and spatiotemporal

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

N_PERMUTATIONS <- 999L

SEED <- 123L

AXIS_COUNTS <- c(3L, 5L, 10L)

write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

read_matrix <- function(file) {
    x <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !anyDuplicated(rownames(x)))
    x
}

write_matrix <- function(x, file) write_tsv(data.frame(Sample_ID = rownames(x), x, check.names = FALSE), 
    file)

meta <- read.delim("11.analysis_metadata.tsv", check.names = FALSE)

mag <- read_matrix("01.MAG_relative_abundance_matrix.tsv")[meta$Sample_ID, , drop = FALSE]

plasmid <- read_matrix("01.plasmid_FPKM_matrix.tsv")[meta$Sample_ID, , drop = FALSE]

stopifnot(nrow(meta) == 93, ncol(mag) == 2555, sum(meta$Habitat == "Hospital") == 73, sum(meta$Habitat == 
    "WWTP") == 20, all(rowSums(plasmid) > 0), all(rowSums(mag) > 0))

meta$Habitat <- factor(meta$Habitat, levels = c("Hospital", "WWTP"))

meta$Province <- factor(meta$Province)

meta$Season <- factor(meta$Season, levels = c("spring", "summer", "autumn", "winter"))

D_mag <- vegdist(mag, method = "bray")

D_plasmid <- vegdist(plasmid, method = "bray")

write_matrix(as.matrix(D_mag), "11.MAG_Bray_Curtis.tsv")

write_matrix(as.matrix(D_plasmid), "11.plasmid_Bray_Curtis.tsv")

pcoa <- wcmdscale(D_mag, k = 10, eig = TRUE, add = "lingoes")

colnames(pcoa$points) <- paste0("PCoA", seq_len(ncol(pcoa$points)))

stopifnot(ncol(pcoa$points) >= 10, identical(rownames(pcoa$points), meta$Sample_ID))

positive_eigen <- pcoa$eig[pcoa$eig > max(pcoa$eig) * 1e-10]

explained <- data.frame(Axis = paste0("PCoA", seq_along(positive_eigen)), Eigenvalue = positive_eigen, 
    Explained_variance = positive_eigen/sum(positive_eigen), Explained_percent = 100 * positive_eigen/sum(positive_eigen), 
    Cumulative_explained_percent = 100 * cumsum(positive_eigen)/sum(positive_eigen))

write_tsv(data.frame(Sample_ID = meta$Sample_ID, pcoa$points, check.names = FALSE), "11.Community_PCoA.tsv")

write_tsv(explained, "11.PCoA_explained_variance.tsv")

response_pcoa <- wcmdscale(D_plasmid, k = nrow(meta) - 1, eig = TRUE, add = "lingoes")

write_tsv(data.frame(Distance = c("MAG_Bray_Curtis", "plasmid_Bray_Curtis"), Correction = "Lingoes", 
    Additive_constant = c(pcoa$ac, response_pcoa$ac)), "11.Lingoes_correction.tsv")

occasion <- unique(meta$Sampling_occasion)

occasion_rows <- split(seq_len(nrow(meta)), meta$Sampling_occasion)

occasion_block <- vapply(occasion, function(o) unique(meta$Permutation_block[occasion_rows[[o]]]), character(1))

blocks <- split(occasion, occasion_block)

log_possible <- sum(vapply(blocks, function(x) lfactorial(length(x)), numeric(1)))

stopifnot(log_possible > log(N_PERMUTATIONS + 1))

set.seed(SEED)

permutations <- matrix(NA_integer_, N_PERMUTATIONS, nrow(meta))

seen <- new.env(hash = TRUE, parent = emptyenv())

assign(paste(seq_len(nrow(meta)), collapse = ","), TRUE, envir = seen)

row <- 0L

while (row < N_PERMUTATIONS) {
    idx <- seq_len(nrow(meta))
    for (block in blocks) {
        replacement <- block[sample.int(length(block))]
        for (i in seq_along(block)) {
            target <- occasion_rows[[block[i]]]
            src <- occasion_rows[[replacement[i]]]
            idx[target] <- src[match(meta$Sampling_position[target], meta$Sampling_position[src])]
        }
    }
    key <- paste(idx, collapse = ",")
    if (!exists(key, envir = seen, inherits = FALSE)) {
        row <- row + 1L
        permutations[row, ] <- idx
        assign(key, TRUE, envir = seen)
    }
}

stopifnot(all(apply(permutations, 1, function(idx) setequal(idx, seq_len(nrow(meta))))), all(apply(permutations, 
    1, function(idx) all(meta$Site[idx] == meta$Site))), all(apply(permutations, 1, function(idx) all(meta$Sampling_position[idx] == 
    meta$Sampling_position))))

write_tsv(data.frame(Permutation = seq_len(nrow(permutations)), permutations, check.names = FALSE), "11.restricted_permutation_indices.tsv")

permutation_qc <- data.frame(Variable = c("Site", "Sampling_position", "Habitat", "Province", "Season"), 
    N_permutations_changing_variable = vapply(c("Site", "Sampling_position", "Habitat", "Province", "Season"), 
        function(v) sum(apply(permutations, 1, function(idx) any(meta[[v]][idx] != meta[[v]]))), integer(1)))

write_tsv(permutation_qc, "11.permutation_design_QC.tsv")

H <- model.matrix(~Habitat, data = meta)[, -1, drop = FALSE]

T <- model.matrix(~Province + Season, data = meta)[, -1, drop = FALSE]

fractions_names <- c("C_only", "H_only", "T_only", "C_H_shared", "H_T_shared", "C_T_shared", "C_H_T_shared", 
    "Residuals")

all_fractions <- list()

all_models <- list()

all_partial <- list()

all_vif <- list()

all_diagnostics <- list()

objects <- list()

perm_F <- list()

for (k in AXIS_COUNTS) {
    C <- pcoa$points[, seq_len(k), drop = FALSE]
    sets <- list(C = C, H = H, T = T)
    vp <- varpart(D_plasmid, C, H, T, add = "lingoes")
    fraction <- data.frame(Axes = k, Fraction = letters[1:8], Component = fractions_names, Adjusted_R2 = vp$part$indfract$Adj.R.square, 
        Percent = 100 * vp$part$indfract$Adj.R.square, Testable = vp$part$indfract$Testable)
    stopifnot(abs(sum(fraction$Adjusted_R2) - 1) < 1e-10)
    all_fractions[[as.character(k)]] <- fraction
    models <- list()
    for (name in c("C", "H", "T", "CH", "CT", "HT", "CHT")) {
        X <- do.call(cbind, sets[strsplit(name, "", fixed = TRUE)[[1]]])
        fit <- dbrda(D_plasmid ~ X, add = "lingoes")
        r2 <- RsquareAdj(fit)
        effective_df <- qr(cbind(Intercept = 1, X))$rank - 1L
        manual_adjusted <- 1 - (1 - r2$r.squared) * (nrow(meta) - 1)/(nrow(meta) - effective_df - 1)
        stopifnot(abs(manual_adjusted - r2$adj.r.squared) < 1e-10)
        models[[name]] <- data.frame(Axes = k, Model = name, Effective_df = effective_df, R2 = r2$r.squared, 
            Adjusted_R2 = r2$adj.r.squared, Total_inertia = fit$tot.chi, Constrained_inertia = fit$CCA$tot.chi)
    }
    models <- do.call(rbind, models)
    rownames(models) <- NULL
    adj <- setNames(models$Adjusted_R2, models$Model)
    manual <- c(adj["CHT"] - adj["HT"], adj["CHT"] - adj["CT"], adj["CHT"] - adj["CH"], adj["CT"] + adj["HT"] - 
        adj["T"] - adj["CHT"], adj["CH"] + adj["CT"] - adj["C"] - adj["CHT"], adj["CH"] + adj["HT"] - 
        adj["H"] - adj["CHT"], adj["C"] + adj["H"] + adj["T"] - adj["CH"] - adj["CT"] - adj["HT"] + adj["CHT"], 
        1 - adj["CHT"])
    stopifnot(max(abs(manual - fraction$Adjusted_R2)) < 1e-10)
    all_models[[as.character(k)]] <- models
    full <- dbrda(D_plasmid ~ C + H + T, add = "lingoes")
    vif <- vif.cca(full)
    all_vif[[as.character(k)]] <- data.frame(Axes = k, Variable = names(vif), VIF = as.numeric(vif))
    full_X <- cbind(C, H, T)
    all_diagnostics[[as.character(k)]] <- data.frame(Axes = k, N_samples = nrow(meta), Nominal_df = ncol(full_X), 
        Effective_df = qr(cbind(1, full_X))$rank - 1, Rank_deficient = (qr(cbind(1, full_X))$rank - 1) < 
            ncol(full_X), Standardized_condition_number = kappa(scale(full_X), exact = TRUE), Max_VIF = max(vif), 
        PCoA_cumulative_percent = explained$Cumulative_explained_percent[k])
    partial_models <- list()
    for (target_name in names(sets)) {
        target <- sets[[target_name]]
        other <- do.call(cbind, sets[setdiff(names(sets), target_name)])
        fit <- dbrda(D_plasmid ~ target + Condition(other), add = "lingoes")
        r2 <- RsquareAdj(fit)
        expected <- fraction$Adjusted_R2[match(paste0(target_name, "_only"), fraction$Component)]
        stopifnot(abs(r2$adj.r.squared - expected) < 1e-10)
        if (target_name == "C") {
            test <- anova(fit, permutations = permutations, model = "reduced")
            P <- test[1, "Pr(>F)"]
            status <- "valid: within-Site paired-occasion restricted residual permutations"
            nperm <- nrow(permutations)
            fp <- as.numeric(attr(test, "F.perm"))
            stopifnot(length(fp) == N_PERMUTATIONS)
            perm_F[[as.character(k)]] <- data.frame(Axes = k, Permutation = seq_along(fp), F = fp)
        }
        else {
            test <- anova(fit, permutations = 0, model = "reduced")
            P <- NA_real_
            nperm <- 0L
            status <- if (target_name == "H") 
                "NA: Habitat constant within Site; no justified between-Site permutation specified"
            else "NA: Province constant within Site; within-Site permutations cannot test the complete Province+Season term"
        }
        all_partial[[paste(k, target_name)]] <- data.frame(Axes = k, Component = paste0(target_name, 
            "_only"), Adjusted_R2 = r2$adj.r.squared, Percent = 100 * r2$adj.r.squared, Raw_partial_R2 = r2$r.squared, 
            df = test[1, "Df"], Residual_df = test[2, "Df"], F = test[1, "F"], P = P, N_permutations = nperm, 
            Permutation_status = status, Seed = if (nperm > 0) 
                SEED
            else NA_integer_)
        partial_models[[target_name]] <- list(model = fit, test = test)
    }
    objects[[as.character(k)]] <- list(varpart = vp, full_model = full, partial_models = partial_models)
}

fractions <- do.call(rbind, all_fractions)

partial <- do.call(rbind, all_partial)

models <- do.call(rbind, all_models)

diagnostics <- do.call(rbind, all_diagnostics)

write_tsv(fractions[fractions$Axes == 5, ], "11.Variation_partitioning.tsv")

write_tsv(partial[partial$Axes == 5, ], "11.Partial_dbRDA.tsv")

write_tsv(fractions, "11.Sensitivity_fraction_details.tsv")

write_tsv(partial, "11.Sensitivity_partial_dbRDA.tsv")

write_tsv(models, "11.fitted_models_R2.tsv")

write_tsv(do.call(rbind, all_vif), "11.collinearity_VIF.tsv")

write_tsv(diagnostics, "11.model_diagnostics.tsv")

write_tsv(do.call(rbind, perm_F), "11.partial_Community_permutation_F.tsv")

sensitivity <- merge(diagnostics, data.frame(Axes = AXIS_COUNTS, Full_adjusted_R2 = vapply(all_models, 
    function(x) x$Adjusted_R2[x$Model == "CHT"], numeric(1))), by = "Axes")

for (component in c("C_only", "H_only", "T_only", "Residuals")) {
    x <- fractions[fractions$Component == component, ]
    sensitivity[[paste0(component, "_percent")]] <- x$Percent[match(sensitivity$Axes, x$Axes)]
}

x <- partial[partial$Component == "C_only", ]

sensitivity$Community_P <- x$P[match(sensitivity$Axes, x$Axes)]

write_tsv(sensitivity, "11.Sensitivity_analysis.tsv")

saveRDS(list(PCoA = pcoa, response_PCoA = response_pcoa, models = objects, permutations = permutations), 
    "11.variation_partitioning_objects.rds")

main <- fractions[fractions$Axes == 5, ]

centers <- data.frame(Set = c("Community", "Habitat", "Spatiotemporal"), x = c(-0.55000000000000004, 
    0.55000000000000004, 0), y = c(0.25, 0.25, -0.65000000000000002))

angles <- seq(0, 2 * pi, length.out = 361)

circles <- do.call(rbind, lapply(seq_len(nrow(centers)), function(i) {
    data.frame(Set = centers$Set[i], x = centers$x[i] + 0.84999999999999998 * cos(angles), y = centers$y[i] + 
        0.84999999999999998 * sin(angles))
}))

positions <- data.frame(Component = fractions_names[1:7], x = c(-0.80000000000000004, 0.80000000000000004, 
    0, 0, 0.40000000000000002, -0.40000000000000002, 0), y = c(0.20000000000000001, 0.20000000000000001, 
    -1.1000000000000001, 0.55000000000000004, -0.40000000000000002, -0.40000000000000002, -0.050000000000000003))

positions$Label <- sprintf("%.2f%%", main$Percent[match(positions$Component, main$Component)])

set_labels <- data.frame(Set = centers$Set, x = c(-0.80000000000000004, 0.80000000000000004, 0), y = c(1.25, 
    1.25, -1.7))

plot <- ggplot(circles, aes(x, y, group = Set)) + geom_polygon(aes(fill = Set), alpha = 0.28000000000000003, 
    color = NA) + geom_path(color = "#666666", linewidth = 0.45000000000000001) + geom_text(data = positions, 
    aes(x, y, label = Label), inherit.aes = FALSE, family = "Arial", size = 3.1000000000000001) + geom_text(data = set_labels, 
    aes(x, y, label = Set), inherit.aes = FALSE, family = "Arial", fontface = "bold", size = 3.2999999999999998) + 
    annotate("text", x = 0, y = -2, label = sprintf("Residuals: %.2f%%", main$Percent[main$Component == 
        "Residuals"]), family = "Arial", size = 3.2000000000000002) + scale_fill_manual(values = c(Community = "#86B8D4", 
    Habitat = "#76B7A4", Spatiotemporal = "#C2A2CE")) + coord_equal(xlim = c(-1.6499999999999999, 1.6499999999999999), 
    ylim = c(-2.1499999999999999, 1.5), expand = FALSE) + theme_void(base_family = "Arial") + theme(legend.position = "none", 
    plot.margin = margin(4, 4, 4, 4))

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("11.Variation_partitioning.", extension), plot, width = 14, height = 12.5, units = "cm", 
        device = device, dpi = 600, bg = "white")
}

