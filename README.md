# Comparative Metagenomics of Banana Rhizosphere Under *Fusarium* Infection

Reproducible bioinformatics and statistical analysis pipeline accompanying the manuscript **"A comparative metagenomics of banana rhizosphere identifies candidate taxa enriched during Fusarium infection"**.

This repository provides step-by-step shell and R scripts for raw read quality control, *Musa* host read removal, taxonomic and functional metagenomic profiling, study-aware community ecology statistics, co-occurrence and co-expression network construction, and publication figure generation.

---

## Step 1: Data Sources & Study Overview

The workflow analyzes **28 whole-metagenome sequencing samples** (**17 normal** and **11 *Fusarium*-infected / diseased**) across four published studies spanning three countries and four *Musa* species (*M. acuminata*, *M. balbisiana*, *M. sikkimensis*, and *M. textilis*):

| BioProject ID | Study Reference | Disease Conditions Included |
| :--- | :--- | :--- |
| `PRJNA1127300` | Wang et al. (2024) | Normal & Diseased |
| `PRJNA837781` | Singh et al. (2023) | Multi-species / host comparison |
| `PRJNA630300` | Shen et al. (2022) | Normal & Diseased |
| `PRJNA494072` | Kaushal et al. (2020) | Symptomatic & non-symptomatic |

Prepare two input files before running the pipeline:
1. `data/sra_accession_list.txt` — One SRA run accession (`SRR...`) per line.
2. `data/metadata.csv` — Sample metadata table with columns `Sample`, `Condition` (`Normal` or `Disease`), `Study`, `Region`, and `Variety`, ordered to match the sample columns of your abundance matrices[cite: 1, 2, 3].

---

## Step 2: Software & Environment Setup

### Command-Line Tools (QC, Alignment, Taxonomic & Functional Profiling)
* **SRA Toolkit** (`prefetch`, `fasterq-dump`)
* **FastQC** & **MultiQC**
* **fastp**
* **Bowtie2** (e.g., `v2.4.4`) & **SAMtools** (e.g., `v1.13`)
* **MetaPhlAn4** (CHOCOPhlAn marker gene database)
* **HUMAnN3** (pangenome + UniRef90 database)
* **Clustal Omega** (e.g., `v1.2.4`) for 16S rRNA multiple sequence alignment and Neighbor-Joining trees (visualized externally in **iTOL** and networks in **Cytoscape** with **cytoHubba**)

### R Packages (Statistics, Networks & Visualization)
Install the required CRAN, Bioconductor, and microbiome packages in R:

```r
install.packages(c(
  "vegan", "ade4", "igraph", "WGCNA", "ggplot2",
  "reshape2", "RColorBrewer", "cowplot", "ggplotify", "dplyr"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("phyloseq", "microbiome", "limma", "ANCOMBC", "ComplexHeatmap", "circlize"))
