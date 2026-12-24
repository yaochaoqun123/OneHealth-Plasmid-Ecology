# Fig5b: Core NMDS, PERMANOVA and multivariate dispersion analyses.

library(vegan)
N_PERMUTATIONS <- 999L
BASE_SEED <- 20261125L
GROUP_ORDER <- c("Important plasmid detected", "Other plasmids only", "No plasmid detected")
read_abundance <- function(file) {
    x <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !anyDuplicated(rownames(x)))
    x
}
plasmid <- read_abundance("01.plasmid_FPKM_matrix.tsv")
mag <- read_abundance("01.MAG_relative_abundance_matrix.tsv")
stopifnot(setequal(rownames(plasmid), rownames(mag)))
mag <- mag[rownames(plasmid), , drop = FALSE]
stopifnot(nrow(mag) == 151, all(rowSums(mag) > 0), max(abs(rowSums(mag) - 100)) < 1e-06)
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
bray <- vegdist(mag, method = "bray")
set.seed(BASE_SEED)
nmds <- metaMDS(bray, k = 2, try = 50, trymax = 200, autotransform = FALSE, wascores = FALSE, trace = 0)
site_scores <- as.data.frame(scores(nmds, display = "sites"))
coordinates <- cbind(metadata, site_scores[metadata$sample_ID, , drop = FALSE])

set.seed(BASE_SEED + 10L)
global <- adonis2(bray ~ group3, data = metadata, permutations = N_PERMUTATIONS, by = "terms")
set.seed(BASE_SEED + 11L)
adjusted <- adonis2(bray ~ source + season + province + group3, data = metadata, permutations = N_PERMUTATIONS,
    by = "margin")
dispersion <- betadisper(bray, group = metadata$group3, type = "median", bias.adjust = TRUE)
set.seed(BASE_SEED + 12L)
dispersion_test <- permutest(dispersion, permutations = N_PERMUTATIONS)
