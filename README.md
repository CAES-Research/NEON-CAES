# NEON-CAES: Carbon acquisition ecological strategies

This repository contains bioinformatics workflows, R analysis and figure-generation scripts, and processed input datasets associated with the manuscript:

**Carbon acquisition ecological strategies link microbial community composition to soil carbon cycling**

Binu M. Tripathi, Tanner S. Hoffman, Rebecca Ozbolt, Edward Brzostek, and Ember M. Morrissey. *The ISME Journal*.

The study examines microbial carbon acquisition ecological strategies (CAES) and the fate of dissolved organic carbon (DOC), litter and microbial necromass across forest, prairie and steppe soils.

## Repository contents

### Bioinformatics (`Bioinformatics/`)

| Script | Description |
| --- | --- |
| `01_16S_QIIME2_NEON.sh` | QIIME 2 (2023.2): processing of four MiSeq runs independently using VSEARCH paired-end merging and Deblur (250 bp), merging ASV tables and representative sequences, SILVA 138 (99%) taxonomy, and genus- and ASV-level table export. |
| `02_ITS_QIIME2_NEON.sh` | QIIME 2 (2025.4): ITS2 extraction with ITSxpress, DADA2 denoising, VSEARCH clustering at 97% identity, UNITE v10 (99%) taxonomy, and genus- and OTU-level table export. |

The scripts require the corresponding QIIME 2 environments (including ITSxpress for fungal processing), raw paired-end FASTQ files, sample metadata and compatible reference classifiers. Raw sequence accession numbers are provided in the manuscript. Generate QIIME 2 `PairedEndFastqManifestPhred33` manifest files using local FASTQ paths and the original sample identifiers; preserve the original four-run grouping for the 16S workflow. The manifest files are not included.

The 16S script expects `manifest_NEON23_run1.csv` through `manifest_NEON23_run4.csv`, `NEON23-16S-metadata.txt`, and `silva-138-99-nb-classifier.qza`. The ITS2 script expects `manifest_Fungi.csv`, `metadata_Fungi_NEON.txt`, and `unite_ver10_99_all_19.02.2025-Q2-2024.10.qza`. Obtain any metadata and reference classifiers not included in the repository before running the scripts. Use a Conda-enabled Bash shell and run each script from a directory containing its required inputs. Adjust the thread count for available resources. Both scripts include instructions for manually downloading the genus-level table (level 6) from [QIIME 2 View](https://view.qiime2.org/).

### R analysis scripts (`R_scripts/`)

| Script | Analysis and outputs |
| --- | --- |
| `Figure_2_substrate_C_fate.R` | Cumulative substrate C mineralization (proportional and absolute) and distribution of substrate-derived C among soil organic matter (SOM) fractions (Figure 2a–e). |
| `Community_Composition_and_C_Assimilation.R` | Community composition and C assimilation ordinations, PERMANOVA and pairwise comparisons, and Spearman correlations of cumulative C mineralization with assimilation ordination axes (Figure 3a–c, Figures S1a–b and S2a–c, Table S2). |
| `CAES_classification_and_consistency.R` | Genus-level CAES assignment, ternary plots (Figure 3d–f), community relative abundance and coverage, permutation-based agreement (Figure S3), overall and strategy-specific consistency (Table S3), non-switching genera (Table S4), and shared-assignment diagrams (Figure S4). |
| `Figure_4_CAES_heatmaps.R` | Heatmaps of substrate C assimilation profiles of passive consumers, primary decomposers and secondary decomposers (Figure 4a–c), using the predefined taxon lists for the manuscript figure. |

### Processed input datasets (`Data/`)

| File | Description |
| --- | --- |
| `unfrac_taxonomy.csv` | Taxonomic identifiers used for taxonomic annotation. |
| `unfrac_rel_abund.csv` | Unfractionated microbial community abundance matrix. |
| `unfrac_metadata.csv` | Unfractionated sample metadata. |
| `genus_13C_eaf.csv` | Genus-level quantitative stable isotope probing (qSIP) results, including 13C excess atom fraction (EAF). |
| `frac_metadata.csv` | Sample metadata for fractionated/qSIP analyses. |
| `respiration_and_mbc.csv` | Respiration, cumulative C mineralization, microbial biomass C and SOM fraction data; the community analysis uses sample IDs and cumulative C mineralization. |
| `cumulative_c_mineralization_proportion.csv` | Time series of cumulative mineralization expressed as a proportion of added substrate C. |
| `cumulative_c_mineralization_absolute.csv` | Time series of cumulative substrate C mineralization (mg C per g soil). |
| `som_fraction_c_proportion.csv` | Proportions of substrate-derived C in free POM (LF), occluded POM (POM) and mineral-associated organic matter (MAOM). |

The R scripts begin with processed datasets, including precomputed qSIP EAF values. They do not calculate EAF from raw reads or fraction-level qPCR and buoyant density measurements. See the manuscript Methods for the preceding processing and qSIP procedures.

## R package requirements

```r
install.packages(c("tidyverse", "tidytext", "scales", "ggtern", "irr",
                   "eulerr", "indicspecies", "vegan", "permute", "plyr",
                   "reshape2", "ape", "pheatmap", "remotes"))
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("qvalue")
remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
```

Use the original R and package versions where available. Record the software environment using `sessionInfo()`.

## Running the R analyses

Run scripts independently in fresh R sessions. With the repository root as the working directory, run:

```r
source("R_scripts/Figure_2_substrate_C_fate.R")
source("R_scripts/Community_Composition_and_C_Assimilation.R")
```

The current CAES classification and heatmap scripts read CSV files directly from their working directory. For these two scripts, start from the repository root and run each in a separate R session using:

```r
setwd("Data")
source("../R_scripts/CAES_classification_and_consistency.R")
```

```r
setwd("Data")
source("../R_scripts/Figure_4_CAES_heatmaps.R")
```

The CAES classification script writes `indval_all_ecosystems.csv`, `indval_all_qonly.csv`, `stability.csv`, and `Table_S4_CAES_taxa.csv` to the working directory; existing files with these names may be overwritten. Figures and statistical results are displayed during analysis; save plots as needed.

## CAES analysis: reproduction checks

Taxa are eligible for CAES evaluation if positive EAF is detected in at least one tube for each of the three substrates within an ecosystem. Bacterial and fungal abundances are normalized separately and combined with equal weighting for the reported community percentages; archaea are excluded.

| Metric (%) | Forest | Prairie | Steppe |
| --- | ---: | ---: | ---: |
| Passive consumers, among evaluated | 20 | 11 | 19 |
| Primary decomposers, among evaluated | 12 | 27 | 11 |
| Secondary decomposers, among evaluated | 42 | 50 | 23 |
| Assigned, among evaluated | 74 | 88 | 52 |
| Evaluated, among total | 53 | 67 | 80 |
| Assigned, among total | 39 | 59 | 42 |

Percentages are rounded independently. Expected overall consistency among unique shared genera (Table S3): forest–prairie, 51/67 (76.1%); forest–steppe, 23/37 (62.2%); prairie–steppe, 33/53 (62.3%); all three ecosystems, 14/22 (63.6%). Strategy-specific denominators may overlap because genera switching strategies can contribute to more than one strategy-specific group.

Figure S3 displays permutation distributions of raw agreement, not kappa. The script reports the permutation tail fraction (`p`) and the finite-permutation estimate (`p_mc`); kappa is calculated separately. The indicator species analysis uses a filtered eligible-genus matrix for forest and unfiltered eligible-genus matrices for prairie and steppe. Figure S4 includes genera that switch strategies, whereas Table S4 excludes switchers.

## Citation

Please cite the associated manuscript when using these scripts or datasets. The final bibliographic details and article DOI can be added upon publication.
