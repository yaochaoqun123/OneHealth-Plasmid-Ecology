# Fig4a: Plasmid ARGs, replicons, host species, ST breadth and ecological distribution.

arguments <- commandArgs(trailingOnly = FALSE)

script_file <- sub("^--file=", "", arguments[grepl("^--file=", arguments)])

if (length(script_file)) setwd(dirname(normalizePath(script_file[1], winslash = "/")))

suppressPackageStartupMessages({
    library(grid)
})

read_tsv <- function(filename) {
    read.delim(filename, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(), quote = "")
}

write_tsv <- function(data, filename, row_names = FALSE) {
    write.table(data, filename, sep = "\t", quote = FALSE, row.names = row_names, col.names = if (row_names) 
        NA
    else TRUE)
}

summary_lines <- readLines("01.summary_重点质粒清单.md", encoding = "UTF-8")

section_start <- grep("^## 七、", summary_lines)

section_end <- grep("^## 八、", summary_lines)

section <- summary_lines[seq(section_start + 1, section_end - 1)]

list_rows <- grep("^\\| p", section, value = TRUE)

selected <- vapply(strsplit(list_rows, "|", fixed = TRUE), function(fields) trimws(fields[3]), character(1))

stopifnot(length(selected) == 33, !anyDuplicated(selected))

arg <- read.csv("05representative.gene_annotations.csv", stringsAsFactors = FALSE)

stopifnot(all(grepl("_[0-9]+$", arg$gene)))

arg$Plasmid_ID <- sub("_[0-9]+$", "", arg$gene)

gene_map <- split(arg$anno, arg$Plasmid_ID)

get_genes <- function(plasmid) sort(unique(gene_map[[plasmid]]))

mob <- read_tsv("01.mobtyper_results.tsv")

stopifnot(!anyDuplicated(mob$sample_id), all(selected %in% mob$sample_id))

rep_raw <- mob[["rep_type(s)"]][match(selected, mob$sample_id)]

inc_lists <- lapply(strsplit(rep_raw, ",", fixed = TRUE), function(types) {
    sort(unique(trimws(types[startsWith(trimws(types), "Inc")])))
})

inc_frequencies <- table(unlist(inc_lists))

inc_ranking <- data.frame(Inc_type = names(inc_frequencies), Plasmids_n = as.integer(inc_frequencies))

inc_ranking <- inc_ranking[order(-inc_ranking$Plasmids_n, inc_ranking$Inc_type, method = "radix"), ]

inc_top5 <- head(inc_ranking$Inc_type, 5)

stopifnot(length(inc_top5) == 5)

write_tsv(inc_ranking, "09Inc_type_frequencies_all33.tsv")

excluded_display <- c("EH7466_complete_Kpn_plas_4", "EH7520_complete_Aba_plas_3")

keep_display <- !selected %in% excluded_display

selected <- selected[keep_display]

inc_lists <- inc_lists[keep_display]

rep_raw <- rep_raw[keep_display]

stopifnot(length(selected) == 31)

write_tsv(data.frame(Plasmid_ID = excluded_display, Reason = "No eligible culture detection after excluding swab/fecal"), 
    "09excluded_display_plasmids.tsv")

info <- read_tsv("01.info_strain_修正后.txt")

raw <- read_tsv("01.merged_plasmid_breadth090_with_ARG_strain.tsv")

stopifnot(!anyDuplicated(info$ID), all(raw$sample_ID %in% info$ID))

all_info <- info[!info$sample_type %in% c("swab", "fecal"), ]

info <- info[!info$sample_type %in% c("swab", "fecal"), ]

info$Source <- paste(info$habitat, info$sample_type, sep = "_")

sources <- c("hospital_wastewater", "WWTP_wastewater", "river_water", "farm_wastewater", "hospital_air", 
    "farm_air", "community_air", "hospital_clinical_isolate")

source_labels <- c("Hospital wastewater", "WWTP wastewater", "River water", "Farm wastewater", "Hospital air", 
    "Farm air", "Community air", "Clinical isolate")

stopifnot(setequal(info$Source, sources), nrow(info) == 3401)

hosts <- c("Eco", "Kpn", "Aba", "Pae", "Sau")

species_map <- c(Escherichia_coli = "Eco", Klebsiella_pneumoniae = "Kpn", Acinetobacter_baumannii = "Aba", 
    Pseudomonas_aeruginosa = "Pae", Staphylococcus_aureus = "Sau")

host_labels <- expression(italic("E. coli"), italic("K. pneumoniae"), italic("A. baumannii"), italic("P. aeruginosa"), 
    italic("S. aureus"))

pairs <- raw[raw$breadth >= 0.90000000000000002 & raw$sample_ID %in% info$ID, ]

pairs$Strain_ID <- pairs$sample_ID

metadata_index <- match(pairs$Strain_ID, info$ID)

pairs$Original_sample_ID <- info$sample_ID[metadata_index]

pairs$Source <- info$Source[metadata_index]

pairs$Host <- unname(species_map[info$species[metadata_index]])

stopifnot(!anyNA(pairs$Host))

pairs <- pairs[!duplicated(pairs[c("Strain_ID", "scaffold")]), ]

host_pairs <- raw[raw$breadth >= 0.90000000000000002 & raw$sample_ID %in% all_info$ID, ]

host_pairs$Strain_ID <- host_pairs$sample_ID

host_metadata_index <- match(host_pairs$Strain_ID, all_info$ID)

host_pairs$Original_sample_ID <- all_info$sample_ID[host_metadata_index]

host_pairs$Host <- unname(species_map[all_info$species[host_metadata_index]])

host_pairs$Source <- paste(all_info$habitat[host_metadata_index], all_info$sample_type[host_metadata_index], 
    sep = "_")

stopifnot(!anyNA(host_pairs$Host))

host_pairs <- host_pairs[!duplicated(host_pairs[c("Strain_ID", "scaffold")]), ]

make_counts <- function(column, levels, evidence = pairs) {
    result <- matrix(0L, length(selected), length(levels), dimnames = list(selected, levels))
    tab <- table(evidence$scaffold, evidence[[column]])
    ids <- intersect(selected, rownames(tab))
    result[ids, ] <- tab[ids, levels, drop = FALSE]
    result
}

host_counts <- make_counts("Host", hosts, host_pairs)

source_counts <- make_counts("Source", sources)

denominators <- as.integer(table(factor(info$Source, levels = sources)))

names(denominators) <- sources

source_rates <- sweep(source_counts, 2, denominators, "/") * 100

source_breadth <- rowSums(source_counts > 0)

total_strains <- rowSums(host_counts)

row_order <- order(-source_breadth, -total_strains, selected, method = "radix")

plasmids <- selected[row_order]

host_counts <- host_counts[row_order, , drop = FALSE]

source_counts <- source_counts[row_order, , drop = FALSE]

source_rates <- source_rates[row_order, , drop = FALSE]

arg_levels <- c("KPC", "NDM", "tet(X)", "mcr", "tmexCD-toprJ")

arg_presence <- t(vapply(plasmids, function(plasmid) {
    genes <- get_genes(plasmid)
    c(any(grepl("^blaKPC(-|$)", genes, ignore.case = TRUE)), any(grepl("^blaNDM(-|$)", genes, ignore.case = TRUE)), 
        any(grepl("^tet\\(X[234]\\)$", genes, ignore.case = TRUE)), any(grepl("^mcr(-|$)", genes, ignore.case = TRUE)), 
        all(vapply(c("^tmexC[0-9]*$", "^tmexD[0-9]*$", "^toprJ[0-9]*$"), function(pattern) any(grepl(pattern, 
            genes, ignore.case = TRUE)), logical(1))))
}, logical(5))) * 1L

colnames(arg_presence) <- arg_levels

rownames(arg_presence) <- plasmids

inc_presence <- t(vapply(inc_lists[row_order], function(types) {
    as.integer(inc_top5 %in% types)
}, integer(5)))

rownames(inc_presence) <- plasmids

colnames(inc_presence) <- inc_top5

stopifnot(all(rowSums(arg_presence) >= 1))

manifest <- data.frame(Display_order = seq_along(plasmids), Plasmid_ID = plasmids, Short_label = paste0("p", 
    gsub("_complete|_plas", "", plasmids)), Source_breadth = source_breadth[row_order], Total_positive_strains = total_strains[row_order], 
    All_ARG_annotations = vapply(plasmids, function(p) paste(get_genes(p), collapse = ";"), character(1)), 
    Replicon_types_raw = rep_raw[row_order], All_Inc_types = vapply(inc_lists[row_order], paste, collapse = ";", 
        FUN.VALUE = character(1)))

for (name in c("arg_presence", "inc_presence", "host_counts", "source_counts", "source_rates")) {
    write_tsv(get(name), paste0("09", name, ".tsv"), row_names = TRUE)
}

write_tsv(manifest, "09plasmid_feature_manifest.tsv")

write_tsv(data.frame(Source = sources, Source_label = source_labels, Eligible_strains = denominators), 
    "09source_denominators.tsv")

write_tsv(pairs, "09eligible_culture_detection_evidence.tsv")

write_tsv(host_pairs, "09all_host_detection_evidence.tsv")

write_tsv(host_counts[, colSums(host_counts) > 0, drop = FALSE], "09displayed_host_counts.tsv", row_names = TRUE)

st_raw <- read.delim("09ST_result.tsv", header = FALSE, sep = "\t", quote = "", comment.char = "", colClasses = "character", 
    na.strings = character(), check.names = FALSE)

stopifnot(ncol(st_raw) >= 3, !anyDuplicated(st_raw[[1]]))

st <- data.frame(Strain_ID = trimws(st_raw[[1]]), MLST_scheme = trimws(st_raw[[2]]), ST_raw = trimws(st_raw[[3]]))

st$Assigned <- grepl("^[0-9]+$", st$ST_raw)

st_evidence <- host_pairs[host_pairs$scaffold %in% plasmids, ]

st_idx <- match(st_evidence$Strain_ID, st$Strain_ID)

stopifnot(!anyNA(st_idx))

st_evidence$species <- all_info$species[match(st_evidence$Strain_ID, all_info$ID)]

st_evidence$MLST_scheme <- st$MLST_scheme[st_idx]

st_evidence$ST_raw <- st$ST_raw[st_idx]

st_evidence$ST_assigned <- st$Assigned[st_idx]

expected_schemes <- c(Escherichia_coli = "ecoli", Klebsiella_pneumoniae = "klebsiella", Acinetobacter_baumannii = "abaumannii_2", 
    Pseudomonas_aeruginosa = "paeruginosa")

stopifnot(all(st_evidence$MLST_scheme == unname(expected_schemes[st_evidence$species])))

st_evidence$Host_scheme_ST_key <- ifelse(st_evidence$ST_assigned, paste(st_evidence$species, st_evidence$MLST_scheme, 
    st_evidence$ST_raw, sep = "|"), "")

st_summary <- do.call(rbind, lapply(plasmids, function(p) {
    z <- st_evidence[st_evidence$scaffold == p, ]
    assigned <- z[z$ST_assigned, ]
    counts <- sort(table(assigned$Host_scheme_ST_key), decreasing = TRUE)
    data.frame(Plasmid_ID = p, Total_strains_n = nrow(z), Assigned_ST_strains_n = nrow(assigned), Unassigned_ST_strains_n = sum(!z$ST_assigned), 
        Distinct_host_scheme_ST_n = length(counts), ST_composition = paste(paste(names(counts), as.integer(counts), 
            sep = ": "), collapse = "; "), stringsAsFactors = FALSE)
}))

stopifnot(identical(st_summary$Plasmid_ID, plasmids), all(st_summary$Total_strains_n == rowSums(host_counts)))

st_breadth <- st_summary$Distinct_host_scheme_ST_n

st_max <- max(st_breadth)

st_one_color <- "#F2F2F2"

st_unknown_color <- "#FFFFFF"

st_low_color <- "#A9CBE5"

st_high_color <- "#527FB3"

st_fill <- function(n) {
    if (n == 0) 
        st_unknown_color
    else if (n == 1) 
        st_one_color
    else if (n < 5) 
        st_low_color
    else st_high_color
}

st_class <- function(n) {
    if (n == 0) 
        "NA"
    else if (n == 1) 
        "1"
    else if (n < 5) 
        "2-4"
    else ">=5"
}

st_summary$ST_breadth_class <- vapply(st_breadth, st_class, character(1))

st_summary$Display_value <- ifelse(st_breadth == 0, "NA", as.character(st_breadth))

st_summary$Fill_color <- vapply(st_breadth, st_fill, character(1))

manifest$ST_breadth <- st_breadth

manifest$Assigned_ST_strains_n <- st_summary$Assigned_ST_strains_n

manifest$Unassigned_ST_strains_n <- st_summary$Unassigned_ST_strains_n

write_tsv(manifest, "09plasmid_feature_manifest.tsv")

write_tsv(st_summary, "09ST_breadth_summary.tsv")

write_tsv(st_evidence, "09plasmid_strain_ST_evidence.tsv")

write_tsv(data.frame(ST_n = 0:st_max, Display_value = c("NA", as.character(1:st_max)), ST_breadth_class = vapply(0:st_max, 
    st_class, character(1)), Color = vapply(0:st_max, st_fill, character(1))), "09ST_breadth_colors.tsv")

cell_cm <- 0.27000000000000002

body_height <- length(plasmids) * cell_cm

page_width <- 20.32

page_height <- 14.5

body_top <- 2.25

body_bottom <- body_top + body_height

panels <- list(id = c(x = 0.14999999999999999, width = 3.6000000000000001), arg = c(x = 4, width = 5 * 
    cell_cm), inc = c(x = 5.5999999999999996, width = 5 * cell_cm), st = c(x = (5.5999999999999996 + 
    5 * cell_cm + 7.8499999999999996 - cell_cm)/2, width = cell_cm), host = c(x = 7.8499999999999996, 
    width = 2.9500000000000002), source = c(x = 11.1, width = 8.8000000000000007))

st_left_gap <- unname(panels$st["x"] - sum(panels$inc))

st_right_gap <- unname(panels$host["x"] - sum(panels$st))

stopifnot(abs(st_left_gap - st_right_gap) < 1e-10)

colors <- list(absent = "#F2F2F2", arg = "#D46299", inc = "#9168B4", host = "#9168B4", source = "#84B4D6", 
    frame = "#000000")

host_colors <- c(Eco = "#D46299", Kpn = "#67B7A1", Aba = "#F2B26A", Pae = "#84B4D6", Sau = "#9168B4")

source_colors <- c(hospital_wastewater = "#84B4D6", WWTP_wastewater = "#67B7A1", river_water = "#A9CD7E", 
    farm_wastewater = "#F2B26A", hospital_air = "#D46299", farm_air = "#9168B4", community_air = "#592C72", 
    hospital_clinical_isolate = "#63B8B0")

arg_labels <- expression(italic(bla)[KPC], italic(bla)[NDM], italic(tet) * "(X)", italic(mcr), italic("tmexCD-toprJ"))

row_centers <- body_top + (seq_along(plasmids) - 0.5) * cell_cm

text_at <- function(label, x, y, size = 6.5, just = "center", rotation = 0, fontface = "plain", color = "black") {
    grid.text(label, x = unit(x, "cm"), y = unit(page_height - y, "cm"), just = just, rot = rotation, 
        gp = gpar(fontfamily = "Arial", fontsize = size, fontface = fontface, col = color))
}

rect_at <- function(x, y, width, height, fill = NA, col = NA, lwd = 0.5) {
    grid.rect(x = unit(x + width/2, "cm"), y = unit(page_height - y - height/2, "cm"), width = unit(width, 
        "cm"), height = unit(height, "cm"), gp = gpar(fill = fill, col = col, lwd = lwd))
}

circle_at <- function(x, y, radius, color) {
    grid.circle(x = unit(x, "cm"), y = unit(page_height - y, "cm"), r = unit(radius, "cm"), gp = gpar(fill = color, 
        col = NA))
}

column_centers <- function(panel, columns) panel["x"] + (seq_len(columns) - 0.5) * panel["width"]/columns

frame_panel <- function(panel, title) {
    rect_at(panel["x"], body_top, panel["width"], body_height, fill = NA, col = "black", lwd = 0.59999999999999998)
}

heatmap_panel <- function(values, panel, labels, present_color) {
    for (i in seq_len(nrow(values))) for (j in seq_len(ncol(values))) {
        rect_at(panel["x"] + (j - 1) * cell_cm, body_top + (i - 1) * cell_cm, cell_cm, cell_cm, fill = if (values[i, 
            j] > 0) 
            present_color
        else colors$absent, col = "white", lwd = 0.34999999999999998)
    }
    centers <- column_centers(panel, ncol(values))
    for (j in seq_along(centers)) {
        text_at(labels[j], centers[j], body_bottom + 0.17999999999999999, size = 6.4000000000000004, 
            just = "right", rotation = 55)
    }
}

max_radius <- cell_cm * 0.48999999999999999

min_radius <- 0.042000000000000003

bubble_radius <- function(value, maximum) {
    ifelse(value > 0, sqrt(min_radius^2 + (max_radius^2 - min_radius^2) * value/maximum), 0)
}

bubble_panel <- function(values, panel, labels, column_colors) {
    centers <- column_centers(panel, ncol(values))
    maximum <- max(values)
    for (i in seq_len(nrow(values))) {
        for (j in seq_len(ncol(values))) if (values[i, j] > 0) {
            circle_at(centers[j], row_centers[i], bubble_radius(values[i, j], maximum), column_colors[j])
        }
    }
    for (j in seq_along(centers)) {
        text_at(labels[j], centers[j], body_bottom + 0.17999999999999999, size = 6.4000000000000004, 
            just = "right", rotation = 55)
    }
}

binary_legend <- function(x, present_color) {
    for (i in 1:2) {
        rect_at(x, 0.62 + (i - 1) * 0.45000000000000001, 0.20999999999999999, 0.20999999999999999, fill = c(present_color, 
            colors$absent)[i], col = "#CCCCCC", lwd = 0.34999999999999998)
        text_at(c("Present", "Absent")[i], x + 0.28999999999999998, 0.71999999999999997 + (i - 1) * 0.45000000000000001, 
            size = 6.2000000000000002, just = "left")
    }
}

size_legend <- function(x, width, title, ticks, maximum, color, percent = FALSE) {
    text_at(title, x + width/2, 0.55000000000000004, size = 6.5999999999999996, fontface = "bold")
    centers <- x + width/2 + (seq_along(ticks) - (length(ticks) + 1)/2) * 0.65000000000000002
    for (i in seq_along(ticks)) {
        grid.circle(x = unit(centers[i], "cm"), y = unit(page_height - 1.1000000000000001, "cm"), r = unit(bubble_radius(ticks[i], 
            maximum), "cm"), gp = gpar(fill = NA, col = "black", lwd = 0.59999999999999998))
        label <- if (percent) 
            paste0(format(ticks[i], trim = TRUE), "%")
        else as.character(ticks[i])
        text_at(label, centers[i], 1.5700000000000001, size = 6.2999999999999998)
    }
}

svg_file <- "09final_plasmid_feature_composite.svg"

svg(svg_file, width = page_width/2.54, height = page_height/2.54, bg = "white", family = "Arial")

grid.newpage()

for (i in seq_along(plasmids)) {
    text_at(manifest$Short_label[i], panels$id["x"] + panels$id["width"], row_centers[i], size = 6.2999999999999998, 
        just = "right")
}

heatmap_panel(arg_presence, panels$arg, arg_labels, colors$arg)

heatmap_panel(inc_presence, panels$inc, inc_top5, colors$inc)

for (i in seq_along(plasmids)) {
    rect_at(panels$st["x"], body_top + (i - 1) * cell_cm, cell_cm, cell_cm, fill = st_fill(st_breadth[i]), 
        col = "white", lwd = 0.34999999999999998)
}

text_at("ST breadth", panels$st["x"] + cell_cm/2, body_bottom + 0.17999999999999999, size = 6.4000000000000004, 
    just = "right", rotation = 55)

display_hosts <- hosts[colSums(host_counts) > 0]

bubble_panel(host_counts[, display_hosts, drop = FALSE], panels$host, host_labels[match(display_hosts, 
    hosts)], host_colors[display_hosts])

bubble_panel(source_rates, panels$source, source_labels, source_colors[sources])

for (name in setdiff(names(panels), "id")) {
    titles <- c(arg = "ARG type", inc = "Inc type", st = "ST breadth", host = "Host distribution", source = "Source distribution")
    frame_panel(panels[[name]], titles[name])
}

binary_legend(4, colors$arg)

binary_legend(5.5999999999999996, colors$inc)

text_at("STs", 7.5499999999999998, 0.55000000000000004, size = 6.5999999999999996, fontface = "bold")

st_legend_values <- c(1, 2, 5, 0)

st_legend_labels <- c("1", "2-4", ">=5", "NA")

for (k in seq_along(st_legend_values)) {
    n <- st_legend_values[k]
    y <- 0.78000000000000003 + (k - 1) * 0.28999999999999998
    rect_at(7.1600000000000001, y, 0.14999999999999999, 0.14999999999999999, fill = st_fill(n), col = "#CCCCCC", 
        lwd = 0.34999999999999998)
    text_at(st_legend_labels[k], 7.3799999999999999, y + 0.074999999999999997, size = 6, just = "left")
}

host_ticks <- unique(c(1, 10, 100, max(host_counts)))

host_ticks <- host_ticks[host_ticks <= max(host_counts)]

rate_ticks <- unique(c(1, 5, round(max(source_rates), 1)))

rate_ticks <- rate_ticks[rate_ticks <= max(source_rates) + 0.050000000000000003]

size_legend(7.9500000000000002, 2.8500000000000001, "Positive isolates", host_ticks, max(host_counts), 
    colors$host)

size_legend(11.449999999999999, 8.0999999999999996, "Positive isolates within source (%)", rate_ticks, 
    max(source_rates), colors$source, percent = TRUE)

scene <- grid.grab(wrap = TRUE)

dev.off()

cairo_pdf("09final_plasmid_feature_composite.pdf", width = page_width/2.54, height = page_height/2.54, 
    family = "Arial", bg = "white")

grid.newpage()

grid.draw(scene)

dev.off()

png("09final_plasmid_feature_composite_preview.png", width = page_width, height = page_height, units = "cm", 
    res = 300, type = "cairo", bg = "white")

grid.newpage()

grid.draw(scene)

dev.off()

write_tsv(data.frame(Element = names(colors), Color = unlist(colors)), "09plot_colors.tsv")

write_tsv(data.frame(Host = hosts, Color = host_colors[hosts]), "09host_colors.tsv")

write_tsv(data.frame(Source = sources, Color = source_colors[sources]), "09source_colors.tsv")

write_tsv(data.frame(Metric = c("Plasmids", "Source_eligible_strains", "Source_strain_plasmid_pairs", 
    "Zero_host_detection_plasmids", "All_host_metadata_strains", "All_host_strain_plasmid_pairs", "Cell_width_cm", 
    "Cell_height_cm", "Page_width_cm", "Page_height_cm", "Minimum_positive_radius_cm", "Maximum_radius_cm", 
    "Frame_linewidth_R"), Value = c(length(plasmids), nrow(info), nrow(pairs), sum(total_strains == 0), 
    nrow(all_info), nrow(host_pairs), cell_cm, cell_cm, page_width, page_height, min_radius, max_radius, 
    0.59999999999999998)), "09validation_summary.tsv")

