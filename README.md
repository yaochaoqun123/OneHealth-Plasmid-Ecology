# Integrated genomic surveillance reveals the multiscale ecology of clinically important resistance plasmids

This repository contains the statistical analysis and plotting scripts used in the study.

## Repository contents

### Analysis scripts

- `analysis_Mantel_Test.R`\
  Tests whether differences in microbial community composition correlate with differences in plasmid composition across water samples.

- `analysis_NMDS.R`\
  Uses nonmetric multidimensional scaling (NMDS) to visualize microbial community composition and tests for differences in composition and dispersion among plasmid detection groups.

- `analysis_SNB.R`\
  Calculates social niche breadth (SNB) for individual plasmids and generates reference distributions from size-matched random samples.

- `analysis_Variation_Partitioning.R`\
  Partitions variation in plasmid composition among microbial community composition, habitat and spatiotemporal factors.

### Plotting scripts

- `Fig1a_Total_ARG_Abundance.R`\
  Compares total antibiotic resistance gene (ARG) abundance across air and water sampling habitats.

- `Fig1b_Clinically_Important_ARG_Abundance.R`\
  Compares the abundance of clinically important ARGs across habitats.

- `Fig1c_ARG_Type_Composition.R`\
  Shows the mean relative abundance of each ARG class across habitats in stacked bar plots.

- `Fig1d_Clinical_ARG_Subtype_Composition.R`\
  Shows how individual ARG subtypes contribute to the abundance of clinically important ARGs in each habitat.

- `Fig1e_Isolate_ARG_Host_Distribution.R`\
  Uses pie charts to show the number of isolates carrying each ARG subtype and the distribution of bacterial host species by habitat.

- `Fig2b_Multiomics_Plasmid_Detection.py`\
  Compares plasmid detection by metagenomic and isolate-based profiling and shows detection rates by ARG group and habitat.

- `Fig2c_Plasmid_Habitat_Distribution.R`\
  Plots a heatmap of detection rates for individual plasmids across habitats.

- `Fig3a_Plasmid_Habitat_Season_Heatmap.R`\
  Shows the seasonal occurrence of plasmids in clinical isolates and environmental samples.

- `Fig3b_Plasmid_Sharing_Networks.R`\
  Draws plasmid-sharing networks with nodes labeled by sample type and source.

- `Fig4a_Plasmid_Host_and_ST_Distribution.R`\
  Combines plasmid characteristics, bacterial host species, sequence types and sampling sources in an annotated bubble plot.

- `Fig5a_Community_Plasmid_Mantel_Correlation.R`\
  Plots pairwise differences in microbial community and plasmid composition with Mantel test results.

- `Fig5b_Microbial_Community_NMDS.R`\
  Plots the NMDS ordination of water samples by plasmid detection group and sampling source.

- `Fig5c_MAG_Richness.R`\
  Compares the richness of metagenome-assembled genomes (MAGs) among plasmid detection groups.

- `Fig5d_MAG_Shannon_Diversity.R`\
  Compares Shannon diversity among plasmid detection groups.

- `Fig5e_ARG_Group_Community_Associations.R`\
  Summarizes associations between microbial community composition and plasmid detection by ARG group and aquatic habitat in a heatmap.

- `Fig5f_Individual_Plasmid_Community_Associations.R`\
  Plots the proportion of variation in microbial community composition associated with each plasmid, distinguishing plasmids detected in one or multiple habitats.

- `Fig5g_Plasmid_Variation_Partitioning.R`\
  Shows the unique and shared contributions of microbial community composition, habitat and spatiotemporal factors to variation in plasmid composition.

- `Fig5h_Plasmid_Social_Niche_Breadth.R`\
  Plots observed SNB scores against detection frequency, with reference ranges based on all water samples or only plasmid-positive samples.

- `Fig6a_Overall_Plasmid_Abundance.R`\
  Compares the total abundance of tracked plasmids across air and water sampling habitats.

- `Fig6b_Clinically_Important_Resistance_Plasmid_Abundance.R`\
  Compares the abundance of clinically important resistance plasmids among positive samples from different habitats.

- `Fig6c_Paired_Hospital_Community_Plasmid_Abundance.R`\
  Plots paired comparisons of mean plasmid abundance in air samples from hospitals and nearby communities.

- `Fig6d_Environmental_Resistome_Risk.R`\
  Compares resistome risk scores across air and water sampling habitats.

- `Fig6e_Hospital_Surface_Swab_Resistome_Risk.R`\
  Compares resistome risk scores across five categories of hospital surfaces.
