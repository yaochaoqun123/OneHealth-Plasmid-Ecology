# Fig5h: Core social niche breadth calculation and size-matched random backgrounds.

SEED <- 123L
N_RANDOM <- 100L
MIN_POSITIVE <- 3L
read_matrix <- function(file) {
    x <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
    x
}
mag <- read_matrix("01.MAG_relative_abundance_matrix.tsv")
plasmid <- read_matrix("01.plasmid_FPKM_matrix.tsv")
taxonomy <- read.delim("01.gtdbtk.bac120.summary.tsv", check.names = FALSE)
stopifnot(setequal(rownames(mag), rownames(plasmid)))
plasmid <- plasmid[rownames(mag), , drop = FALSE]
classification <- taxonomy$classification[match(colnames(mag), taxonomy$user_genome)]
get_order <- function(x) {
    if (is.na(x) || !nzchar(x))
        return(NA_character_)
    fields <- strsplit(x, ";", fixed = TRUE)[[1]]
    item <- trimws(fields[startsWith(trimws(fields), "o__")])
    if (length(item) != 1)
        return(NA_character_)
    value <- trimws(sub("^o__", "", item))
    if (!nzchar(value) || tolower(value) %in% c("na", "n/a", "unclassified", "unassigned", "unknown"))
        return(NA_character_)
    value
}
order_name <- vapply(classification, get_order, character(1))
valid_order <- !is.na(order_name)
order_ra <- t(rowsum(t(mag[, valid_order, drop = FALSE]), group = order_name[valid_order], reorder = TRUE))
community_distance <- function(ra) {
    n <- nrow(ra)
    rho <- matrix(NA_real_, n, n, dimnames = list(rownames(ra), rownames(ra)))
    units <- matrix(0L, n, n, dimnames = dimnames(rho))
    issues <- list()
    for (i in seq_len(n)) for (j in i:n) {
        keep <- ra[i, ] > 0 | ra[j, ] > 0
        x <- ra[i, keep]
        y <- ra[j, keep]
        units[i, j] <- units[j, i] <- length(x)
        status <- if (length(x) < 2)
            "fewer_than_2_Orders" else if (length(unique(x)) < 2 || length(unique(y)) < 2)
            "no_abundance_variation" else "valid"
        if (status == "valid")
            rho[i, j] <- rho[j, i] <- cor(x, y, method = "spearman")
        if (status != "valid" || !is.finite(rho[i, j])) {
            issues[[length(issues) + 1L]] <- data.frame(sample_1 = rownames(ra)[i], sample_2 = rownames(ra)[j],
                N_Orders = length(x), reason = status)
        }
    }
    issue_table <- if (length(issues))
        do.call(rbind, issues) else data.frame(sample_1 = character(), sample_2 = character(), N_Orders = integer(), reason = character())
    d <- (1 - rho)/2
    stopifnot(all(d[is.finite(d)] >= -1e-12), all(d[is.finite(d)] <= 1 + 1e-12))
    list(rho = rho, distance = d, units = units, issues = issue_table)
}
get_snb <- function(d, idx) {
    sub <- d[idx, idx, drop = FALSE]
    pairs <- sub[upper.tri(sub)]
    bad <- sum(!is.finite(pairs))
    list(SNB = if (length(pairs) > 0 && bad == 0) mean(pairs) else NA_real_, N_pairs = length(pairs),
        N_invalid_pairs = bad)
}
distance <- community_distance(order_ra)$distance
presence <- plasmid > 0
n_positive <- colSums(presence)
eligible <- which(n_positive >= MIN_POSITIVE)
observed <- do.call(rbind, lapply(eligible, function(k) {
    value <- get_snb(distance, which(presence[, k]))
    data.frame(Plasmid_ID = colnames(plasmid)[k], N_positive = as.integer(n_positive[k]), SNB = value$SNB,
        N_pairs = value$N_pairs, N_invalid_pairs = value$N_invalid_pairs)
}))
observed <- observed[order(-observed$SNB, observed$Plasmid_ID, na.last = TRUE), ]

random_background <- function(pool) {
    set.seed(SEED)
    draws <- list()
    for (n in sort(unique(observed$N_positive))) {
        for (replicate in seq_len(N_RANDOM)) {
            idx <- pool[sample.int(length(pool), size = n, replace = FALSE)]
            value <- get_snb(distance, idx)
            draws[[length(draws) + 1L]] <- data.frame(N_samples = n, replicate = replicate, SNB = value$SNB,
                N_invalid_pairs = value$N_invalid_pairs)
        }
    }
    draws <- do.call(rbind, draws)
    do.call(rbind, lapply(split(draws, draws$N_samples), function(x) {
        invalid <- sum(!is.finite(x$SNB))
        data.frame(N_samples = x$N_samples[1], Random_mean = if (invalid == 0)
            mean(x$SNB) else NA_real_, Random_min = if (invalid == 0)
            min(x$SNB) else NA_real_, Random_max = if (invalid == 0)
            max(x$SNB) else NA_real_, N_repeats = nrow(x), N_invalid_repeats = invalid)
    }))
}
random_all_samples <- random_background(seq_len(nrow(plasmid)))
random_plasmid_positive <- random_background(which(rowSums(plasmid) > 0))
