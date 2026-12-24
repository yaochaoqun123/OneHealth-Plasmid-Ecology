# Fig5a: Core Mantel tests of microbial community and plasmid composition.

library(vegan)
N_PERMUTATIONS <- 999L
PANEL_ORDER <- c("Overall", "Hospital", "WWTP")
PERMUTATION_SEEDS <- c(Overall = 20261125L, Hospital = 20261125L, WWTP = 20261127L)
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
stopifnot(all(rowSums(mag) > 0), max(abs(rowSums(mag) - 100)) < 1e-06)
metadata_all <- read.delim("01.sample_groups.tsv", check.names = FALSE)
stopifnot(!anyDuplicated(metadata_all$SampleID))
metadata <- metadata_all[match(rownames(plasmid), metadata_all$SampleID), , drop = FALSE]
stopifnot(identical(metadata$SampleID, rownames(plasmid)))
metadata$source <- sub("_wastewater$", "", metadata$Source_type)
metadata$plasmid_total_FPKM <- rowSums(plasmid)
metadata$plasmid_positive <- metadata$plasmid_total_FPKM > 0
metadata$MAG_total_percent <- rowSums(mag)
results <- list()
for (panel in PANEL_ORDER) {
    selected <- metadata$plasmid_positive
    if (panel == "Hospital")
        selected <- selected & metadata$source == "hospital"
    if (panel == "WWTP")
        selected <- selected & metadata$source == "WWTP"
    ids <- metadata$SampleID[selected]
    stopifnot(length(ids) >= 3)
    dm <- vegdist(mag[ids, , drop = FALSE], method = "bray")
    dp <- vegdist(plasmid[ids, , drop = FALSE], method = "bray")
    set.seed(PERMUTATION_SEEDS[panel])
    test <- mantel(dm, dp, method = "pearson", permutations = N_PERMUTATIONS)
    r <- unname(test$statistic)
    p <- (1 + sum(abs(test$perm) >= abs(r) - sqrt(.Machine$double.eps)))/(N_PERMUTATIONS + 1)
    results[[panel]] <- data.frame(panel = panel, n_samples = length(ids), mantel_r = r, p_two_sided = p)
}
results <- do.call(rbind, results)
rownames(results) <- NULL
results$p_BH_three_panels <- p.adjust(results$p_two_sided, method = "BH")
