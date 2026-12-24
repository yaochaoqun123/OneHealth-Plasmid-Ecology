# Figure 1a (Fig1a): Overall ARG abundance.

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
.original_plot_dir <- file.path(.code_dir, "..", "12.修正丰度重新绘图", "01.总体丰度散点图")
setwd(normalizePath(.original_plot_dir, winslash = "/", mustWork = TRUE))
options(device = function(...) grDevices::png(filename = tempfile(fileext = ".png"), width = 1800,
  height = 1200, res = 150, type = "cairo", ...))
set.seed(123)
Sys.setlocale("LC_ALL", "C")
library(ggplot2)
library(ggpubr)
library(dplyr)
library(scales)
group_df <- read.table("0info.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
colnames(group_df) <- c("SampleID", "Source_type")
arg_air <- read.table("../00.data/1merged_ARG_abundance_type_air.csv", header = TRUE, sep = "\t",
  check.names = FALSE, stringsAsFactors = FALSE)
arg_sewage <- read.table("../00.data/1merged_ARG_abundance_type_sewage.csv", header = TRUE,
  sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
mat_air <- arg_air[, -1, drop = FALSE]
mat_sewage <- arg_sewage[, -1, drop = FALSE]
mat_air[] <- lapply(mat_air, as.numeric)
mat_sewage[] <- lapply(mat_sewage, as.numeric)
total_air <- colSums(mat_air, na.rm = TRUE)
total_sewage <- colSums(mat_sewage, na.rm = TRUE)
df <- rbind(data.frame(SampleID = names(total_air), Total_ARG_abundance = as.numeric(total_air)),
  data.frame(SampleID = names(total_sewage), Total_ARG_abundance = as.numeric(total_sewage)))
df <- merge(df, group_df, by = "SampleID", all.x = TRUE)
df <- df[!is.na(df$Source_type), ]
set.seed(123)
df <- df[sample(nrow(df)), ]
df$Source_type[df$Source_type == "river_wastewater"] <- "river_water"
my_order <- c("farm_air", "hospital_air", "community_air", "hospital_wastewater", "WWTP_wastewater",
  "river_water", "farm_wastewater")
df$Source_type <- factor(df$Source_type, levels = my_order)
global_y_max <- max(df$Total_ARG_abundance, na.rm = TRUE) * 1.05
custom_palette <- c("#9168B4", "#D46299", "#592C72", "#84B4D6", "#67B7A1", "#A9CD7E", "#F2B26A")
p <- ggboxplot(df, color = "black", x = "Source_type", y = "Total_ARG_abundance", width = 0.5,
  outlier.shape = NA, lwd = 0.4) + geom_point(aes(color = Source_type), position = position_jitter(width = 0.1),
  alpha = 0.7, size = 1) + scale_color_manual(values = custom_palette) + scale_y_continuous(limits = c(0,
  global_y_max), ) + theme_linedraw() + theme(panel.grid.major = element_line(color = "white"),
  panel.grid.minor = element_line(color = "white"), text = element_text(family = "Arial",
    size = 9), axis.title.x = element_text(size = 9, color = "black"), axis.title.y = element_text(size = 9,
    color = "black"), strip.text = element_text(face = "bold", size = 9), panel.border = element_rect(color = "black",
    fill = NA, linewidth = 0.6), axis.text.x = element_text(size = 8, angle = 30, hjust = 1,
    color = "black"), axis.text.y = element_text(size = 8, color = "black"), legend.position = "none",
  strip.placement = "outside", panel.spacing = unit(0.3, "lines")) + labs(title = "", x = "",
  y = "The overall abundance of total\nARGs (copies/cell)")
print(p)
ggsave("3ARG_overall_abundance_scatter_A4_Panel.svg", plot = p, width = 10.5, height = 9.9,
  units = "cm", bg = "transparent")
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
writeLines("COMPLETED", "2code_final.R.ok")
cat("\nPLOT_SCRIPT_COMPLETED\n")
