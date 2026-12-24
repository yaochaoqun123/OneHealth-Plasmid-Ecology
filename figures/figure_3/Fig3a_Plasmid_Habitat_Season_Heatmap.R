# Fig3a: Plasmid detection across ecological sources and sampling seasons.

suppressPackageStartupMessages(library(grid))

args <- commandArgs(trailingOnly = FALSE)

self <- sub("^--file=", "", args[grepl("^--file=", args)][1])

BASE <- dirname(normalizePath(self, winslash = "/", mustWork = TRUE))

read01 <- function(n) {
    stopifnot(startsWith(n, "01"))
    read.delim(file.path(BASE, n), check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(), 
        quote = "", comment.char = "")
}

write09 <- function(x, n) write.table(x, file.path(BASE, n), sep = "\t", quote = FALSE, row.names = FALSE, 
    na = "NA", fileEncoding = "UTF-8")

selected <- trimws(readLines(file.path(BASE, "01important_33_plasmid_IDs.txt"), encoding = "UTF-8"))

selected <- sub("^﻿", "", selected)

selected <- selected[nzchar(selected)]

stopifnot(length(selected) == 33, !anyDuplicated(selected))

info <- read01("01.info_strain.txt")

stopifnot(!anyDuplicated(info$ID))

excluded_source_info <- info[info$sample_type %in% c("swab", "fecal"), , drop = FALSE]

write09(excluded_source_info, "09excluded_swab_fecal_strains.tsv")

info <- info[!info$sample_type %in% c("swab", "fecal"), , drop = FALSE]

groups <- read01("01.group.txt")

stopifnot(!anyDuplicated(groups$SampleID))

sample_text <- system2(Sys.getenv("PYTHON", "python"), c("-X", "utf8", shQuote(file.path(BASE, "09read_sample_metadata.py")), 
    shQuote(file.path(BASE, "01.sample_detailed_info.xlsx"))), stdout = TRUE)

stopifnot(is.null(attr(sample_text, "status")))

sample_info <- read.delim(textConnection(sample_text), stringsAsFactors = FALSE, na.strings = character())

sample_ids <- sample_info$SampleID

season_values <- tolower(sample_info$season)

stopifnot(!anyDuplicated(sample_ids), all(season_values %in% c("spring", "summer", "autumn", "winter")))

season_map <- setNames(season_values, sample_ids)

prefix_map <- c(S = "spring", X = "summer", A = "autumn", W = "winter")

stopifnot(all(unname(prefix_map[substr(sample_ids, 1, 1)]) == season_values))

season_for <- function(id) {
    if (id %in% sample_ids) 
        return(c(Season = unname(season_map[id]), Season_assignment = "Original metadata"))
    if (!is.na(id) && grepl("^[SXAW][A-Z]", id)) 
        return(c(Season = unname(prefix_map[substr(id, 1, 1)]), Season_assignment = "Original sample ID prefix"))
    c(Season = "Unknown", Season_assignment = "Unavailable")
}

strain_seasons <- read01("01info_strain_season.txt")

strain_seasons$season <- tolower(trimws(strain_seasons$season))

strain_seasons$Strain_id <- trimws(strain_seasons$Strain_id)

stopifnot(all(vapply(split(strain_seasons$season, strain_seasons$Strain_id), function(x) length(unique(x)) == 
    1, logical(1))))

strain_seasons <- strain_seasons[!duplicated(strain_seasons$Strain_id), ]

strain_season_map <- setNames(strain_seasons$season, strain_seasons$Strain_id)

normalize_strain <- function(id) {
    for (i in 1:3) id <- sub("([.]old|-[ab])$", "", id)
    id
}

strain_season_for <- function(id) {
    base <- normalize_strain(id)
    key <- if (id %in% names(strain_season_map)) 
        id
    else base
    if (!key %in% names(strain_season_map)) 
        return(c(Season = "Unknown", Season_assignment = "Strain season table: ID not found"))
    ss <- unname(strain_season_map[key])
    if (!ss %in% c("spring", "summer", "autumn", "winter")) 
        ss <- "Unknown"
    c(Season = ss, Season_assignment = if (id == key) "Strain season table: exact ID" else "Strain season table: suffix ignored")
}

habitat_for <- function(habitat, type = "") {
    if (type == "clinical_isolate") 
        return("Clinical isolates")
    out <- c(hospital = "Hospital", WWTP = "WWTP", farm = "Farm", community = "Community", river = "Community")
    stopifnot(habitat %in% names(out))
    unname(out[habitat])
}

meta_habitat <- function(source) {
    if (startsWith(source, "hospital_")) 
        return("Hospital")
    if (startsWith(source, "WWTP_")) 
        return("WWTP")
    if (startsWith(source, "farm_")) 
        return("Farm")
    if (startsWith(source, "community_") || startsWith(source, "river_")) 
        return("Community")
    stop(paste("Unknown metagenome source", source))
}

inv <- list()

z <- 0L

for (i in seq_len(nrow(info))) {
    m <- info[i, ]
    hab <- habitat_for(m$habitat, m$sample_type)
    ss <- strain_season_for(m$ID)
    z <- z + 1L
    inv[[z]] <- data.frame(Method = "Culture", Profile_ID = m$ID, Original_sample_ID = m$sample_ID, Habitat = hab, 
        Season = ss["Season"], Season_assignment = ss["Season_assignment"], Raw_source = paste(m$habitat, 
            m$sample_type, sep = "_"), stringsAsFactors = FALSE, row.names = NULL)
}

for (n in c("01.info_meta_sample_air.txt", "01.info_meta_sample_sewage.txt")) {
    ids <- trimws(readLines(file.path(BASE, n), encoding = "UTF-8"))
    ids <- sub("^﻿", "", ids)
    ids <- ids[nzchar(ids)]
    for (id in ids) {
        j <- match(id, groups$SampleID)
        stopifnot(!is.na(j))
        ss <- season_for(id)
        stopifnot(ss["Season"] != "Unknown")
        z <- z + 1L
        inv[[z]] <- data.frame(Method = "Metagenome", Profile_ID = id, Original_sample_ID = id, Habitat = meta_habitat(groups$Source_type[j]), 
            Season = ss["Season"], Season_assignment = ss["Season_assignment"], Raw_source = groups$Source_type[j], 
            stringsAsFactors = FALSE, row.names = NULL)
    }
}

inventory <- do.call(rbind, inv)

stopifnot(!anyDuplicated(paste(inventory$Method, inventory$Profile_ID)))

evidence <- list()

z <- 0L

for (n in c("01.merged_plasmid_breadth075_with_ARG_air.tsv", "01.merged_plasmid_breadth075_with_ARG_sewage.tsv", 
    "01.merged_plasmid_breadth090_with_ARG_strain.tsv")) {
    d <- read01(n)
    method <- if (grepl("strain", n)) 
        "Culture"
    else "Metagenome"
    cutoff <- if (method == "Culture") 
        0.90000000000000002
    else 0.75
    d <- d[d$scaffold %in% selected & as.numeric(d$breadth) >= cutoff, , drop = FALSE]
    if (method == "Culture") {
        write09(d[d$sample_ID %in% excluded_source_info$ID, , drop = FALSE], "09excluded_swab_fecal_detections.tsv")
        d <- d[d$sample_ID %in% info$ID, , drop = FALSE]
    }
    d <- d[order(-as.numeric(d$breadth)), , drop = FALSE]
    d <- d[!duplicated(paste(d$scaffold, d$sample_ID)), , drop = FALSE]
    for (i in seq_len(nrow(d))) {
        j <- match(paste(method, d$sample_ID[i]), paste(inventory$Method, inventory$Profile_ID))
        stopifnot(!is.na(j))
        m <- inventory[j, ]
        z <- z + 1L
        evidence[[z]] <- data.frame(Plasmid_ID = d$scaffold[i], Method = method, Profile_ID = d$sample_ID[i], 
            Original_sample_ID = m$Original_sample_ID, Habitat = m$Habitat, Season = m$Season, Season_assignment = m$Season_assignment, 
            Raw_source = m$Raw_source, Breadth = as.numeric(d$breadth[i]), Input_file = n, stringsAsFactors = FALSE)
    }
}

evidence_all <- do.call(rbind, evidence)

excluded <- evidence_all[evidence_all$Season == "Unknown", , drop = FALSE]

write09(excluded, "09excluded_unknown_season_detections.tsv")

write09(unique(excluded[, c("Profile_ID", "Original_sample_ID", "Habitat", "Season", "Season_assignment")]), 
    "09excluded_unknown_season_strains.tsv")

evidence <- evidence_all[evidence_all$Season != "Unknown", , drop = FALSE]

habitats <- c("Clinical isolates", "Hospital", "WWTP", "Farm", "Community")

seasons <- c("spring", "summer", "autumn", "winter")

columns <- do.call(rbind, lapply(habitats, function(h) data.frame(Column_ID = paste(h, seasons, sep = "|"), 
    Habitat = h, Season = seasons)))

keys <- paste(evidence$Plasmid_ID, evidence$Habitat, evidence$Season, sep = "|")

mat <- matrix(0L, nrow = 33, ncol = nrow(columns), dimnames = list(selected, columns$Column_ID))

coverage <- list()

for (j in seq_len(nrow(columns))) {
    h <- columns$Habitat[j]
    s <- columns$Season[j]
    available <- inventory$Habitat == h & inventory$Season == s
    coverage[[j]] <- data.frame(Column_ID = columns$Column_ID[j], Habitat = h, Season = s, Available_profiles = sum(available), 
        Metagenome_profiles = sum(available & inventory$Method == "Metagenome"), Culture_profiles = sum(available & 
            inventory$Method == "Culture"))
    for (p in selected) mat[p, j] <- if (paste(p, h, s, sep = "|") %in% keys) 
        1L
    else if (any(available)) 
        0L
    else NA_integer_
}

coverage <- do.call(rbind, coverage)

hab_breadth <- sapply(selected, function(p) length(unique(evidence$Habitat[evidence$Plasmid_ID == p])))

season_cells <- rowSums(mat == 1, na.rm = TRUE)

ord <- order(-hab_breadth, -season_cells, selected)

mat <- mat[ord, , drop = FALSE]

labels <- paste0("p", gsub("_plas", "", gsub("_complete", "", rownames(mat), fixed = TRUE), fixed = TRUE))

write09(data.frame(Plasmid_ID = rownames(mat), Plasmid_label = labels, mat, check.names = FALSE), "09habitat_season_presence_matrix.tsv")

write09(evidence[order(match(evidence$Plasmid_ID, rownames(mat)), evidence$Habitat, evidence$Season, 
    evidence$Method, evidence$Profile_ID), ], "09detection_evidence.tsv")

write09(coverage, "09sampling_coverage.tsv")

write09(inventory, "09profile_habitat_season_audit.tsv")

write09(evidence[evidence$Season_assignment != "Original metadata", ], "09season_assignment_audit.tsv")

write09(data.frame(Sample_prefix = names(prefix_map), Season = unname(prefix_map), Validation = "Matches all 516 original sample metadata records"), 
    "09season_prefix_validation.tsv")

write09(data.frame(Row = seq_len(33), Plasmid_ID = rownames(mat), Plasmid_label = labels, Detected_habitats = hab_breadth[ord], 
    Detected_habitat_season_cells = season_cells[ord]), "09row_order.tsv")

arg_raw <- read.csv(file.path(BASE, "01representative.gene_annotations.csv"), stringsAsFactors = FALSE, 
    check.names = FALSE)

stopifnot(all(grepl("_[0-9]+$", arg_raw$gene)))

arg_raw$Plasmid_ID <- sub("_[0-9]+$", "", arg_raw$gene)

arg_colors <- c(KPC = "#66C2A5", NDM = "#FC8D62", tetX = "#FFD92F", mcr = "#A6D854", `tmexCD-toprJ` = "#8DA0CB")

arg_family_for <- function(p) {
    g <- unique(arg_raw$anno[arg_raw$Plasmid_ID == p])
    out <- character()
    if (any(grepl("^blaKPC(-|$)", g, ignore.case = TRUE))) 
        out <- c(out, "KPC")
    if (any(grepl("^blaNDM(-|$)", g, ignore.case = TRUE))) 
        out <- c(out, "NDM")
    if (any(grepl("^tet[(]X[234][)]$", g, ignore.case = TRUE))) 
        out <- c(out, "tetX")
    if (any(grepl("^mcr(-|$)", g, ignore.case = TRUE))) 
        out <- c(out, "mcr")
    if (all(vapply(c("^tmexC[0-9]*$", "^tmexD[0-9]*$", "^toprJ[0-9]*$"), function(rx) any(grepl(rx, g, 
        ignore.case = TRUE)), logical(1)))) 
        out <- c(out, "tmexCD-toprJ")
    stopifnot(length(out) == 1)
    out
}

arg_family <- vapply(rownames(mat), arg_family_for, character(1))

write09(data.frame(Plasmid_ID = rownames(mat), ARG_family = unname(arg_family), Color = unname(arg_colors[arg_family])), 
    "09important_ARG_annotation.tsv")

write09(data.frame(ARG_family = names(arg_colors), Color = unname(arg_colors)), "09important_ARG_colors.tsv")

colors <- c(Detected = "#D46299", Not_detected = "#F2F2F2", No_data = "#FFFFFF")

write09(data.frame(State = names(colors), Color = unname(colors)), "09heatmap_colors.tsv")

cw <- 0.85999999999999999

ch <- 0.33000000000000002

gap <- 0.089999999999999997

left <- 5.7999999999999998

bottom <- 1.8999999999999999

x <- numeric(ncol(mat))

panels <- list()

cursor <- left

for (h in habitats) {
    j <- which(columns$Habitat == h)
    pw <- length(j) * cw
    x[j] <- cursor + pw/2 + (seq_along(j) - (length(j) + 1)/2) * cw
    panels[[h]] <- c(start = cursor, end = cursor + pw, mid = cursor + pw/2)
    cursor <- cursor + pw + gap
}

W <- cursor - gap + 0.5

H <- bottom + nrow(mat) * ch + 2.3999999999999999

top <- bottom + nrow(mat) * ch

draw <- function() {
    grid.newpage()
    pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
    for (i in seq_len(nrow(mat))) {
        yy <- top - (i - 0.5) * ch
        grid.text(labels[i], x = unit(left - 0.69999999999999996, "native"), y = unit(yy, "native"), 
            just = "right", gp = gpar(fontfamily = "Arial", fontsize = 7.5, col = "#222222"))
        grid.rect(x = unit(left - 0.34000000000000002, "native"), y = unit(yy, "native"), width = unit(0.23999999999999999, 
            "native"), height = unit(ch - 0.025000000000000001, "native"), gp = gpar(fill = arg_colors[arg_family[i]], 
            col = NA))
        for (j in seq_len(ncol(mat))) {
            value <- mat[i, j]
            fill <- if (is.na(value)) 
                colors["No_data"]
            else if (value == 1) 
                colors["Detected"]
            else colors["Not_detected"]
            grid.rect(x = unit(x[j], "native"), y = unit(yy, "native"), width = unit(cw - 0.044999999999999998, 
                "native"), height = unit(ch - 0.025000000000000001, "native"), gp = gpar(fill = fill, 
                col = NA))
            if (is.na(value)) 
                grid.lines(x = unit(x[j] + c(-0.12, 0.12), "native"), y = unit(yy + c(-0.10000000000000001, 
                  0.10000000000000001), "native"), gp = gpar(col = "#A5A5A5", lwd = 0.69999999999999996))
        }
    }
    for (h in habitats) {
        pa <- panels[[h]]
        j <- which(columns$Habitat == h)
        title <- h
        grid.text(title, x = unit(pa["mid"], "native"), y = unit(top + 1.5, "native"), gp = gpar(fontfamily = "Arial", 
            fontsize = 9, fontface = "plain"))
        for (k in j) {
            lab <- switch(columns$Season[k], spring = "Spring", summer = "Summer", autumn = "Autumn", 
                winter = "Winter", All = "All", Unknown = "Unknown")
            grid.text(lab, x = unit(x[k], "native"), y = unit(top + 0.26000000000000001, "native"), rot = 55, 
                just = "left", gp = gpar(fontfamily = "Arial", fontsize = 6.7999999999999998, col = "#333333"))
        }
    }
    grid.text("ARG", x = unit(left - 0.34000000000000002, "native"), y = unit(top + 0.26000000000000001, 
        "native"), rot = 55, just = "left", gp = gpar(fontfamily = "Arial", fontsize = 6.7999999999999998))
    for (h in habitats[-length(habitats)]) {
        boundary <- panels[[h]]["end"] + gap/2
        grid.lines(x = unit(rep(boundary, 2), "native"), y = unit(c(bottom - 0.025000000000000001, top + 
            0.025000000000000001), "native"), gp = gpar(col = "#000000", lty = "dashed", lwd = 0.69999999999999996))
    }
    grid.text("Detection status", x = unit(left - 0.25, "native"), y = unit(1.1499999999999999, "native"), 
        just = "right", gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "plain"))
    grid.text("ARG type", x = unit(left - 0.25, "native"), y = unit(0.5, "native"), just = "right", gp = gpar(fontfamily = "Arial", 
        fontsize = 8, fontface = "plain"))
    legend_labels <- c("Detected", "Not detected")
    legend_colors <- colors[c("Detected", "Not_detected")]
    if (anyNA(mat)) {
        legend_labels <- c(legend_labels, "No data")
        legend_colors <- c(legend_colors, colors["No_data"])
    }
    xx <- left + 0.25
    for (k in seq_along(legend_labels)) {
        grid.rect(x = unit(xx, "native"), y = unit(1.1499999999999999, "native"), width = unit(0.26000000000000001, 
            "native"), height = unit(0.26000000000000001, "native"), gp = gpar(fill = legend_colors[k], 
            col = if (k == 3) 
                "#AAAAAA"
            else NA))
        grid.text(legend_labels[k], x = unit(xx + 0.22, "native"), y = unit(1.1499999999999999, "native"), 
            just = "left", gp = gpar(fontfamily = "Arial", fontsize = 8))
        xx <- xx + 3.1000000000000001
    }
    arg_labels <- expression(italic(bla)[plain(KPC)], italic(bla)[plain(NDM)], italic(tet) * plain("(X)"), 
        italic(mcr), italic("tmexCD-toprJ"))
    xx <- left + 0.25
    for (k in seq_along(arg_colors)) {
        grid.rect(x = unit(xx, "native"), y = unit(0.5, "native"), width = unit(0.23999999999999999, 
            "native"), height = unit(0.23999999999999999, "native"), gp = gpar(fill = arg_colors[k], 
            col = NA))
        grid.text(arg_labels[k], x = unit(xx + 0.19, "native"), y = unit(0.5, "native"), just = "left", 
            gp = gpar(fontfamily = "Arial", fontsize = 7.4000000000000004))
        xx <- xx + c(1.6000000000000001, 1.6000000000000001, 1.6000000000000001, 1.6000000000000001, 
            2.5)[k]
    }
    popViewport()
}

cairo_pdf(file.path(BASE, "09plasmid_habitat_season_heatmap.pdf"), width = W/2.54, height = H/2.54, family = "Arial")

draw()

dev.off()

svg(file.path(BASE, "09plasmid_habitat_season_heatmap.svg"), width = W/2.54, height = H/2.54, family = "Arial")

draw()

dev.off()

png(file.path(BASE, "09plasmid_habitat_season_heatmap_preview.png"), width = W/2.54, height = H/2.54, 
    units = "in", res = 180, type = "cairo", family = "Arial")

draw()

dev.off()

