# Figure 1e (Fig1e): ARG distribution among environmental isolate hosts.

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
.original_plot_dir <- file.path(.code_dir, "..", "12.修正丰度重新绘图", "07.纯菌重要耐药基因气泡图")
setwd(normalizePath(.original_plot_dir, winslash = "/", mustWork = TRUE))
options(device = function(...) grDevices::png(filename = tempfile(fileext = ".png"), width = 1800,
  height = 1200, res = 150, type = "cairo", ...))
set.seed(123)
library(tidyverse)
library(scatterpie)
df <- read.table("1info_all_with_habitat.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE,
  fill = TRUE)
df <- df %>%
  mutate(Group = paste(habitat, sample_type, sep = "_")) %>%
  filter(Group %in% c("farm_air", "hospital_air", "community_air", "hospital_wastewater",
    "WWTP_wastewater", "river_water", "farm_wastewater"))
arg_cols_all <- c("tetX", "tmexcd.toprj", "NDM", "KPC", "mcr", "oxa.23", "oxa.48", "MRSA")
other_arg_cols <- setdiff(arg_cols_all, "tmexcd.toprj")
parse_tmexcd_subtype <- function(value) {
  value <- str_remove(value, "\\(complete\\)")
  value <- str_replace_all(value, ";\\d+\\.?\\d*", "")
  components <- str_split(value, "\\|")[[1]] %>%
    str_trim()
  genes <- str_extract(components, "^[^:]+")
  pcts <- as.numeric(str_extract(components, "(?<=:)\\d+\\.?\\d*"))
  families <- str_extract(genes, "^(tmexC|tmexD|toprJ)")
  parsed <- tibble(gene = genes, pct = pcts, family = families)
  parsed <- parsed %>%
    group_by(family) %>%
    slice_max(pct, n = 1, with_ties = FALSE) %>%
    ungroup()
  c_row <- parsed %>%
    filter(family == "tmexC")
  d_row <- parsed %>%
    filter(family == "tmexD")
  if (nrow(c_row) > 0 && nrow(d_row) > 0) {
    c_num <- str_extract(c_row$gene, "\\d+$")
    d_num <- str_extract(d_row$gene, "\\d+$")
    if (c_num == d_num) {
      parsed <- parsed %>%
        filter(!family %in% c("tmexC", "tmexD")) %>%
        add_row(gene = paste0("tmexCD", c_num), pct = max(c_row$pct, d_row$pct), family = "tmexCD")
    }
  }
  parsed <- parsed %>%
    mutate(family = factor(family, levels = c("tmexCD", "tmexC", "tmexD", "toprJ"))) %>%
    arrange(family)
  paste(parsed$gene, collapse = "-")
}
tmexcd_data <- df %>%
  filter(grepl("Complete", circularity)) %>%
  filter(tmexcd.toprj != "-" & tmexcd.toprj != "") %>%
  mutate(ARG_Class = "tmexcd.toprj", ARG_value = tmexcd.toprj, Subtype = map_chr(ARG_value,
    parse_tmexcd_subtype)) %>%
  select(ID, species, Group, ARG_Class, ARG_value, Subtype)
other_arg_data <- df %>%
  select(ID, species, Group, all_of(other_arg_cols)) %>%
  pivot_longer(cols = -c(ID, species, Group), names_to = "ARG_Class", values_to = "ARG_value") %>%
  filter(ARG_value != "-" & ARG_value != "") %>%
  mutate(Subtype = str_extract(ARG_value, "^[^:]+"))
arg_data <- bind_rows(tmexcd_data, other_arg_data)
bubble_data <- arg_data %>%
  filter(!(ARG_Class == "tmexcd.toprj" & !grepl("-", Subtype))) %>%
  group_by(Group, Subtype, species) %>%
  summarise(Count = n(), .groups = "drop")
top20_subtypes <- bubble_data %>%
  group_by(Subtype) %>%
  summarise(Total = sum(Count)) %>%
  arrange(desc(Total)) %>%
  slice_head(n = 20) %>%
  pull(Subtype)
bubble_data <- bubble_data %>%
  filter(Subtype %in% top20_subtypes)
species_cols <- unique(bubble_data$species)
pie_data <- bubble_data %>%
  pivot_wider(names_from = species, values_from = Count, values_fill = 0)
pie_data$Total <- rowSums(pie_data %>%
  select(all_of(species_cols)))
my_order <- c("farm_air", "hospital_air", "community_air", "hospital_wastewater", "WWTP_wastewater",
  "river_water", "farm_wastewater")
pie_data$x <- as.numeric(factor(pie_data$Group, levels = my_order))
pie_data$y <- as.numeric(factor(pie_data$Subtype, levels = rev(top20_subtypes)))
max_total <- max(pie_data$Total)
pie_data$Radius <- sqrt(pie_data$Total)/sqrt(max_total) * 0.45
bg_data <- data.frame(ymin = (1:length(top20_subtypes)) - 0.5, ymax = (1:length(top20_subtypes)) +
  0.5, fill = rep(c("grey95", "white"), length.out = length(top20_subtypes)))
y_labels_str <- sapply(rev(top20_subtypes), function(name) {
  if (grepl("^bla", name, ignore.case = TRUE)) {
    suffix <- sub("^bla", "", name, ignore.case = TRUE)
    paste0("italic('bla')['", suffix, "']")
  }
  else {
    paste0("italic('", name, "')")
  }
})
legend_vals <- unique(c(1, ceiling(max_total/2), max_total))
legend_radii <- sqrt(legend_vals)/sqrt(max_total) * 0.45
leg_base_x <- 8.8
leg_base_y <- 1.5
theta <- seq(0, 2 * pi, length.out = 100)
legend_circles <- do.call(rbind, lapply(1:length(legend_vals), function(i) {
  data.frame(x = leg_base_x + legend_radii[i] * cos(theta), y = leg_base_y + legend_radii[i] +
    legend_radii[i] * sin(theta), group = as.character(i))
}))
legend_lines <- data.frame(x = leg_base_x, xend = leg_base_x + 0.6, y = leg_base_y + 2 * legend_radii,
  yend = leg_base_y + 2 * legend_radii)
morandi_colors <- c(Pseudomonas_aeruginosa = "#84B4D6", Acinetobacter_baumannii = "#F2B26A",
  Klebsiella_pneumoniae = "#67B7A1", Escherichia_coli = "#D46299", Staphylococcus_aureus = "#9168B4")
p <- ggplot() + annotate("rect", xmin = 0.5, xmax = 7.5, ymin = bg_data$ymin, ymax = bg_data$ymax,
  fill = bg_data$fill) + geom_scatterpie(data = pie_data, aes(x = x, y = y, r = Radius),
  cols = species_cols, color = NA, linewidth = 0, alpha = 0.9) + scale_fill_manual(values = morandi_colors,
  name = "Species") + scale_x_continuous(breaks = 1:length(my_order), labels = my_order,
  position = "top") + scale_y_continuous(breaks = 1:length(top20_subtypes), labels = parse(text = y_labels_str)) +
  coord_fixed(xlim = c(0.5, 10.5), ylim = c(0.5, length(top20_subtypes) + 0.5), expand = FALSE,
    clip = "off") + geom_path(data = legend_circles, aes(x = x, y = y, group = group),
  linewidth = 0.4) + geom_segment(data = legend_lines, aes(x = x, y = y, xend = xend, yend = yend),
  linewidth = 0.3) + annotate("text", x = legend_lines$xend + 0.1, y = legend_lines$yend,
  label = legend_vals, hjust = 0, size = 2.5, color = "black") + annotate("text", x = leg_base_x +
  0.2, y = leg_base_y + 1.2, label = "Number of\nIsolates", size = 2.8, fontface = "bold",
  hjust = 0.5) + theme_classic() + theme(axis.text.x.top = element_text(angle = 30, hjust = 0,
  size = 8, color = "black"), axis.text.y = element_text(size = 8, color = "black"), axis.title = element_blank(),
  axis.line = element_blank(), axis.ticks = element_blank(), plot.margin = margin(t = 20,
    r = 10, b = 10, l = 10), legend.position = c(0.88, 0.9), legend.background = element_rect(fill = "transparent",
    color = NA), legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 7,
    face = "italic"), legend.key.size = unit(0.35, "cm"))
print(p)
ggsave("matrix_piebubble_ARG_subtypes.svg", plot = p, width = 12.5, height = 19.8, units = "cm",
  bg = "transparent", limitsize = FALSE)
cat("\n图片已保存为 matrix_piebubble_ARG_subtypes.svg\n")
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
