# Fig5g: Core variation partitioning and restricted-permutation test of the community fraction.

library(vegan)
N_PERMUTATIONS <- 999L
SEED <- 123L
read_matrix <- function(file) {
    x <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !anyDuplicated(rownames(x)))
    x
}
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
pcoa <- wcmdscale(D_mag, k = 10, eig = TRUE, add = "lingoes")
C <- pcoa$points[, seq_len(5), drop = FALSE]
H <- model.matrix(~Habitat, data = meta)[, -1, drop = FALSE]
T <- model.matrix(~Province + Season, data = meta)[, -1, drop = FALSE]
vp <- varpart(D_plasmid, C, H, T, add = "lingoes")
fractions <- data.frame(Component = c("C_only", "H_only", "T_only", "C_H_shared", "H_T_shared", "C_T_shared",
    "C_H_T_shared", "Residuals"), Adjusted_R2 = vp$part$indfract$Adj.R.square, Percent = 100 * vp$part$indfract$Adj.R.square)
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
sets <- list(C = C, H = H, T = T)
target <- sets[["C"]]
other <- do.call(cbind, sets[c("H", "T")])
community_model <- dbrda(D_plasmid ~ target + Condition(other), add = "lingoes")
community_test <- anova(community_model, permutations = permutations, model = "reduced")
community_adjusted_R2 <- RsquareAdj(community_model)$adj.r.squared
habitat_P <- NA_real_
spatiotemporal_P <- NA_real_
