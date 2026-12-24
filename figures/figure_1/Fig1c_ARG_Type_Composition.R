# Figure 1c (Fig1c): ARG type composition.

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
.original_plot_dir <- file.path(.code_dir, "..", "12.修正丰度重新绘图", "05.总体丰度堆积图")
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
arg_air <- read.table("../00.data/1merged_ARG_abundance_type_air.csv", header = TRUE, sep = "\t",
  check.names = FALSE, stringsAsFactors = FALSE)
arg_sewage <- read.table("../00.data/1merged_ARG_abundance_type_sewage.csv", header = TRUE,
  sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
data_merged <- merge(arg_air, arg_sewage, by = "type", all = TRUE)
data_merged[is.na(data_merged)] <- 0
data_melt <- melt(data_merged, id.vars = "type", variable.name = "SampleID", value.name = "Abundance")
data_melt$Abundance <- as.numeric(data_melt$Abundance)
data_melt$type[data_melt$type == "macrolide-lincosamide-streptogramin"] <- "MLS"
data_melt <- data_melt %>%
  group_by(SampleID) %>%
  mutate(RelAbundance = Abundance/sum(Abundance, na.rm = TRUE) * 100) %>%
  ungroup()
data_final <- merge(data_melt, group_df, by = "SampleID")
data_final$Source_type[data_final$Source_type == "river_wastewater"] <- "river_water"
data_mean <- data_final %>%
  group_by(Source_type, type) %>%
  summarise(meanAbundance = mean(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Source_type) %>%
  mutate(meanAbundance = meanAbundance/sum(meanAbundance) * 100) %>%
  ungroup()
top_types <- data_mean %>%
  group_by(type) %>%
  summarise(TotalAbundance = sum(meanAbundance)) %>%
  arrange(desc(TotalAbundance)) %>%
  slice_head(n = 10) %>%
  pull(type)
data_mean_clean <- data_mean %>%
  mutate(type_new = ifelse(type %in% top_types, type, "Others")) %>%
  group_by(Source_type, type_new) %>%
  summarise(meanAbundance = sum(meanAbundance), .groups = "drop")
my_order <- c("farm_air", "hospital_air", "community_air", "hospital_wastewater", "WWTP_wastewater",
  "river_water", "farm_wastewater")
data_mean_clean$Source_type <- factor(data_mean_clean$Source_type, levels = my_order)
ordered_types <- c(top_types, "Others")
data_mean_clean$type_new <- factor(data_mean_clean$type_new, levels = ordered_types)
custom_11 <- c("#F66352", "#86C3F7", "#85B280", "#8C9BD5", "#E7DA99", "#CD94C8", "#D1C1AE",
  "#ECA4A6", "#B99FCB", "#FBE7B3", "#E5E5E5")
p <- ggplot(data_mean_clean, aes(x = Source_type, y = meanAbundance, fill = type_new)) + geom_bar(stat = "identity",
  color = "white", linewidth = 0.1, width = 0.6) + scale_fill_manual(values = custom_11,
  name = "ARG type") + theme_linedraw() + theme(panel.grid.major = element_line(color = "white"),
  panel.grid.minor = element_line(color = "white"), text = element_text(family = "Arial",
    size = 9), axis.title.x = element_blank(), axis.title.y = element_text(size = 9, color = "black"),
  axis.text.x = element_text(size = 8, angle = 30, hjust = 1, color = "black"), axis.text.y = element_text(size = 8,
    color = "black"), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
  legend.text = element_text(size = 7), legend.title = element_text(size = 8), legend.position = "right",
  legend.key.size = unit(0.4, "cm")) + scale_y_continuous(expand = c(0, 0)) + labs(y = "The relative abundance of ARG types (%)")
p_fixed <- set_panel_size(p, width = unit(5.5, "cm"), height = unit(5.5, "cm"))
ggsave("2stack_ARG_abundance_type.svg", plot = p_fixed, bg = "transparent", width = 10.5, height = 9.9,
  units = "cm", limitsize = FALSE)
cat("\n图片已按 A4 1/2宽 1/3高 及固定绘图网格尺寸保存为 2stack_ARG_abundance_type.svg\n")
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
