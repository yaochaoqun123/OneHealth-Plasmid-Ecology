# Fig5f: Community composition differences associated with individual plasmids.

args <- commandArgs(FALSE)

script <- sub("^--file=", "", args[grepl("^--file=", args)])

if (length(script)) setwd(dirname(normalizePath(script[1], winslash = "/")))

suppressPackageStartupMessages(library(ggplot2))

write_tsv <- function(x, file) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)

result <- read.delim("08.valid_plasmids_R2_ranked.tsv", check.names = FALSE)

abundance <- read.delim("01.plasmid_FPKM_matrix.tsv", row.names = 1, check.names = FALSE)

groups <- read.delim("01.sample_groups.tsv", check.names = FALSE)

stopifnot(!anyDuplicated(groups$SampleID), !anyDuplicated(rownames(abundance)))

source <- groups$Source_type[match(rownames(abundance), groups$SampleID)]

source_order <- c("hospital_wastewater", "WWTP_wastewater", "river_wastewater", "farm_wastewater")

stopifnot(nrow(result) == 27, nrow(abundance) == 151, !anyNA(source), all(source %in% source_order))

positive <- as.matrix(abundance[, result$Plasmid_ID, drop = FALSE]) > 0

counts <- sapply(source_order, function(s) colSums(positive[source == s, , drop = FALSE]))

stopifnot(all(rowSums(counts) == result$n_target))

result <- cbind(result, counts)

result$n_ecosystems <- rowSums(counts > 0)

result$detected_sources <- apply(counts, 1, function(x) paste(source_order[x > 0], collapse = ";"))

result$Ecological_distribution <- ifelse(result$n_ecosystems == 1, "Single habitat", "Multiple habitats")

result <- result[order(-result$R2, result$Plasmid_ID), ]

result$Rank <- seq_len(nrow(result))

stopifnot(all(diff(result$R2) <= 0), sum(result$n_ecosystems == 1) == 4, sum(result$n_ecosystems == 2) == 
    20, sum(result$n_ecosystems == 3) == 3)

write_tsv(result, "09.plasmid_R2_ecosystem_ranked.tsv")

write_tsv(data.frame(Source_type = source_order, n_samples = as.integer(table(factor(source, levels = source_order)))), 
    "09.sewage_source_sample_counts.tsv")

result$Plasmid_ID <- factor(result$Plasmid_ID, levels = result$Plasmid_ID)

result$Ecological_distribution <- factor(result$Ecological_distribution, levels = c("Single habitat", 
    "Multiple habitats"))

colors <- c(`Single habitat` = "#76B7A4", `Multiple habitats` = "#86B8D4")

p <- ggplot(result, aes(x = Plasmid_ID, y = R2, fill = Ecological_distribution)) + geom_col(width = 0.75, 
    color = NA) + scale_fill_manual(values = colors, drop = FALSE) + scale_x_discrete(expand = expansion(add = 0.5)) + 
    scale_y_continuous(limits = c(0, 0.074999999999999997), breaks = seq(0, 0.074999999999999997, 0.014999999999999999), 
        labels = scales::label_number(accuracy = 0.001), expand = expansion(mult = c(0, 0))) + labs(x = "Plasmids", 
    y = expression(plain(PERMANOVA) ~ italic(R)^2), fill = "Habitat") + theme_classic(base_family = "Arial", 
    base_size = 9) + theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_blank(), 
    axis.title.y = element_text(size = 9), axis.title.x = element_text(size = 9, margin = margin(t = 5)), 
    axis.ticks.x = element_blank(), axis.line = element_line(linewidth = 0.45000000000000001), legend.position = "top", 
    legend.text = element_text(size = 8), legend.title = element_text(size = 9, face = "bold"), legend.key.size = grid::unit(3.5, 
        "mm"), legend.margin = margin(0, 0, 2, 0), plot.margin = margin(7, 7, 5, 5))

for (extension in c("pdf", "svg", "png")) {
    device <- switch(extension, pdf = cairo_pdf, svg = svglite::svglite, png = "png")
    ggsave(paste0("09.plasmid_R2_ecosystem_barplot.", extension), p, width = 14, height = 9, units = "cm", 
        device = device, dpi = 600, bg = "white")
}

