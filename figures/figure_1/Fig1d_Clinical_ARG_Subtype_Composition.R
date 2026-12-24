# Figure 1d (Fig1d): Clinically important ARG subtype composition.

.script_args <- commandArgs(trailingOnly = FALSE)
.script_file <- sub("^--file=", "", .script_args[grepl("^--file=", .script_args)])
if (!length(.script_file)) {
  .script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
}
.code_dir <- if (length(.script_file)) {
  dirname(normalizePath(.script_file[1], winslash = "/", mustWork = TRUE))
} else {
  getwd()
}
.original_plot_dir <- file.path(.code_dir, "..", "12.修正丰度重新绘图", "06.临床重要耐药基因堆积图")
setwd(normalizePath(.original_plot_dir, winslash = "/", mustWork = TRUE))
options(device = function(...) grDevices::png(filename = tempfile(fileext = ".png"), width = 1800,
  height = 1200, res = 150, type = "cairo", ...))
set.seed(123)
library(reshape2)
library(ggplot2)
library(dplyr)
library(egg)
group_df <- read.table("0info.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
colnames(group_df) <- c("SampleID", "Source_type")
arg_air <- read.table("../00.data/3clinical_important_ARG_abundance_air.csv", header = TRUE,
  sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
arg_sewage <- read.table("../00.data/3clinical_important_ARG_abundance_sewage.csv", header = TRUE,
  sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
data_merged <- merge(arg_air, arg_sewage, by = "subtype", all = TRUE)
data_merged[is.na(data_merged)] <- 0
data_merged$subtype <- gsub("^.*__", "", data_merged$subtype)
data_melt <- melt(data_merged, id.vars = "subtype", variable.name = "SampleID", value.name = "Abundance")
data_melt$Abundance <- as.numeric(data_melt$Abundance)
data_final <- merge(data_melt, group_df, by = "SampleID")
data_final$Source_type[data_final$Source_type == "river_wastewater"] <- "river_water"
data_final <- data_final %>%
  filter(!grepl("OXA", subtype, ignore.case = TRUE))
data_mean <- data_final %>%
  group_by(Source_type, subtype) %>%
  summarise(meanAbundance = mean(Abundance, na.rm = TRUE), .groups = "drop")
top_subtypes <- data_mean %>%
  group_by(subtype) %>%
  summarise(TotalAbundance = sum(meanAbundance)) %>%
  arrange(desc(TotalAbundance)) %>%
  slice_head(n = 15) %>%
  pull(subtype)
data_mean_clean <- data_mean %>%
  mutate(subtype_new = ifelse(subtype %in% top_subtypes, subtype, "Others")) %>%
  group_by(Source_type, subtype_new) %>%
  summarise(meanAbundance = sum(meanAbundance), .groups = "drop")
my_order <- c("farm_air", "hospital_air", "community_air", "hospital_wastewater", "WWTP_wastewater",
  "river_water", "farm_wastewater")
data_mean_clean$Source_type <- factor(data_mean_clean$Source_type, levels = my_order)
ordered_subtypes <- c(top_subtypes, "Others")
data_mean_clean$subtype_new <- factor(data_mean_clean$subtype_new, levels = ordered_subtypes)
custom_16 <- c("#F66352", "#86C3F7", "#85B280", "#8C9BD5", "#E7DA99", "#CD94C8", "#D1C1AE",
  "#ECA4A6", "#B99FCB", "#FBE7B3", "#9ED3C6", "#F8A978", "#63B8B0", "#D4A562", "#A4778B",
  "#E5E5E5")
format_arg_labels <- function(labels) {
  as.expression(lapply(as.character(labels), function(gene) {
    if (gene == "Others")
      return(quote("Others"))
    gene_names <- c(TMEXC = "tmexC", TMEXD = "tmexD", TOPRJ = "toprJ")
    if (gene %in% names(gene_names))
      gene <- unname(gene_names[gene])
    if (gene == "tet(X)")
      gene <- "tet(X2)"
    if (grepl("^tet\\(X[^)]*\\)$", gene)) {
      suffix <- sub("^tet", "", gene)
      return(bquote(italic(tet) * .(suffix)))
    }
    if (grepl("^(bla)?(KPC|NDM)-", gene)) {
      variant <- sub("^bla", "", gene)
      return(bquote(italic(bla)[.(variant)]))
    }
    bquote(italic(.(gene)))
  }))
}
p <- ggplot(data_mean_clean, aes(x = Source_type, y = meanAbundance, fill = subtype_new)) +
  geom_bar(stat = "identity", color = "white", linewidth = 0.1, width = 0.6) + scale_fill_manual(values = custom_16,
  name = "ARG subtype", labels = format_arg_labels) + theme_linedraw() + theme(panel.grid.major = element_line(color = "white"),
  panel.grid.minor = element_line(color = "white"), text = element_text(family = "Arial",
    size = 9), axis.title.x = element_blank(), axis.title.y = element_text(size = 9, color = "black"),
  axis.text.x = element_text(size = 8, angle = 30, hjust = 1, color = "black"), axis.text.y = element_text(size = 8,
    color = "black"), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
  legend.text = element_text(size = 7), legend.title = element_text(size = 8), legend.key.size = unit(0.3,
    "cm"), legend.position = "right") + scale_y_continuous(expand = expansion(mult = c(0,
  0.08))) + labs(y = "The abundance of clinically important\nARGs (copies/cell)")
p_fixed <- set_panel_size(p, width = unit(5.5, "cm"), height = unit(5.5, "cm"))
ggsave("2stack_ARG_abundance_clinical_absolute_Top15_noOXA.svg", plot = p_fixed, bg = "transparent",
  width = 10.5, height = 9.9, units = "cm", limitsize = FALSE)
cat("\n图片已按 A4 1/2宽 1/3高 及网格(5.5x5.5cm) 保存为 2stack_ARG_abundance_clinical_absolute_Top15_noOXA.svg\n")
for (.nm in c("df", "data_mean_clean", "pie_data", "tmexcd_data", "air_df", "sewage_df", "comb_totals",
  "gene_totals")) {
  if (exists(.nm, inherits = FALSE) && is.data.frame(get(.nm)))
    write.table(get(.nm), paste0("00.", .nm, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
}
if (exists("Adonis", inherits = FALSE)) write.table(as.data.frame(Adonis), "00.PERMANOVA.tsv",
  sep = "\t", quote = FALSE)
if (exists("nmds_res", inherits = FALSE)) saveRDS(nmds_res, "00.NMDS_result.rds")
writeLines(capture.output(sessionInfo()), "00.sessionInfo.txt")
graphics.off()
writeLines("COMPLETED", "1code_final.R.ok")
cat("\nPLOT_SCRIPT_COMPLETED\n")
