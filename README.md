# One Health plasmid ecology

Selected statistical analyses and figure scripts for the manuscript *Integrated genomic surveillance reveals the multiscale ecology of clinically important resistance plasmids*.

This code archive contains **four statistical scripts** and **23 panel scripts**. The statistical scripts isolate the calculations behind selected panels of Figure 5. The panel scripts retain the original plotting logic and, in some cases, repeat calculations or read previously generated results.

**Scope.** This release contains code only. It does not include the study data, cached model objects, or all intermediate files. The files passed syntax checks. The analyses and figures have not been rerun from this archive.

## Statistical analyses

| Panel | R script | Contents |
| --- | --- | --- |
| 5a | [Mantel tests](analysis/analysis_Mantel_Test.R) | Correlations between dissimilarity matrices and adjusted P values |
| 5b | [Community ordination](analysis/analysis_NMDS.R) | Nonmetric multidimensional scaling (NMDS), PERMANOVA and dispersion tests |
| 5g | [Variation partitioning](analysis/analysis_Variation_Partitioning.R) | Adjusted fractions and a permutation test for the community component |
| 5h | [Social niche breadth](analysis/analysis_SNB.R) | Observed scores and size-matched random reference distributions |

## Figure index

Each filename starts with its manuscript panel identifier. For example, [Fig5h](figures/figure_5/Fig5h_Plasmid_Social_Niche_Breadth.R) draws the social niche breadth plot from saved tables, while the [analysis script](analysis/analysis_SNB.R) contains the calculation. These scripts are independent excerpts and do not automatically exchange files.

| Directory | Panels | Subject |
| --- | --- | --- |
| [Figure 1](figures/figure_1/) | a–e | Antibiotic resistance gene (ARG) abundance, composition and isolate summaries |
| [Figure 2](figures/figure_2/) | b–c | Detection summaries and habitat distributions |
| [Figure 3](figures/figure_3/) | a–b | Seasonal heatmap and sharing networks |
| [Figure 4](figures/figure_4/) | a | Host species, sequence types and source annotations |
| [Figure 5](figures/figure_5/) | a–h | Community associations, diversity, variation partitioning and niche breadth |
| [Figure 6](figures/figure_6/) | a–e | Abundance, paired comparisons and environmental risk scores |

The schematic in Figure 2a, the trees in Figure 4b–c and supplementary figures are outside this collection.

## Software

The manuscript reports R 4.3.1. The R scripts use base and recommended packages, including grid, as well as the following additional packages across the collection.

- Statistics and data handling — `vegan`, `dplyr`, `tidyverse`, `reshape2`
- Graphics and layout — `ggplot2`, `ggpubr`, `scales`, `scatterpie`, `RColorBrewer`, `egg`, `gtable`, `ComplexHeatmap`, `circlize`
- Graphics export — `svglite`, `rsvg`

[Figure 2b](figures/figure_2/Fig2b_Multiomics_Plasmid_Detection.py) uses Python 3 with Matplotlib, NumPy, pandas and PyMuPDF (imported as `fitz`). Figure 3a calls a separate Python helper. Some panels rely on Cairo graphics and locally installed fonts. Package versions are not locked.

## File locations and missing inputs

The repository groups files by panel for navigation. The scripts retain the study's original relative paths, including UTF-8 directory names. They expect a separate working copy with the corresponding study files. Some scripts write tables and plots alongside inputs and may overwrite earlier outputs.

| Scripts | Location assumptions |
| --- | --- |
| Core analyses | Read prepared tables from the R working directory. Results are held in R objects. |
| Figure 1 | Each panel sets its working directory to a different location under `../12.修正丰度重新绘图/` relative to the script. |
| Figure 2 | Panel b copies inputs from two sibling project directories. Panel c uses paths relative to its script. |
| Figures 3–4 | Require prepared tables and annotations. Panel 3a also references `09read_sample_metadata.py` and `01.sample_detailed_info.xlsx`, both absent from this archive. |
| Figure 5 | Panel b defaults to `01.previous_NMDS_fit.rds`. Panels c and d read the metadata table written by panel b. Several other panels read prepared result tables. |
| Figure 6 | Scripts search the working directory or its parent for numbered input directories. Each pattern must match exactly one file. |

## Check the source files

From the repository root, the following commands check syntax without executing study analyses or reading input data.

```sh
Rscript --vanilla -e "f <- list.files('.', pattern='[.]R$', recursive=TRUE); stopifnot(length(f)==26); for (p in f) parse(file=p, encoding='UTF-8')"
python -m py_compile figures/figure_2/Fig2b_Multiomics_Plasmid_Detection.py
```

When referencing this code, cite the manuscript and record the Git commit used for your analysis.
