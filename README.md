# Tau Pathology in Synapses, Microglial Gene Expression Trajectories, and Resilience to Alzheimer Disease

## Overview

This repository contains R scripts supporting the bulk RNA-sequencing (bulk RNA-seq) and single-nucleus RNA-sequencing (snRNA-seq) analyses performed for the study **“Tau Pathology in Synapses, Microglial Gene Expression Trajectories, and Resilience to Alzheimer Disease”** (Kumar et al.).

The analyses use data from the **Religious Orders Study and Rush Memory and Aging Project (ROSMAP)** to investigate transcriptomic signatures associated with Alzheimer disease neuropathology, microglial states, and cognitive resilience. The single-nucleus workflow integrates two ROSMAP snRNA-seq datasets and focuses on immune-cell and microglial heterogeneity. The bulk workflow includes differential gene expression and the identification of a CD68-associated co-expression module.

**Important:** This repository contains analysis code only. **Individual-level ROSMAP data, expression matrices, clinical metadata, and derived participant-level files are not provided.** Access to the underlying ROSMAP data requires the applicable authorization and **data-use agreement (DUA) with Rush University / the Rush Alzheimer's Disease Center**. 

## Repository files

### Single-nucleus RNA-seq workflow

The scripts are numbered in their intended processing order.

| Script | Description |
| --- | --- |
| `snRNAseq_exp12_01_mapping.R` | Processes the Experiment 1 reference, annotates major brain cell types, and projects/maps cells from Experiment 2 onto the reference using Seurat. |
| `snRNAseq_exp12_02_cell_subtyping_qc_Micr.R` | Selects the microglial/immune-cell compartment and performs quality-control checks, including outlier and doublet assessment. |
| `snRNAseq_exp12_03_cell_integration_Micr.R` | Integrates microglial/immune-cell data across experimental libraries using Seurat, performs dimensionality reduction and clustering, and exports integrated objects and cell counts. |
| `snRNAseq_exp12_04_substates_Micr.R` | Identifies and characterizes immune/microglial states at different clustering resolutions; assesses their associations with pathology, diagnosis, cognition, and resilience; and projects the CD68 co-expression module. |
| `snRNAseq_exp12_05_milo_Micr.R` | Performs Milo neighborhood-level differential abundance analyses for diagnostic groups, pathology, and residual-based cognitive resilience. |
| `snRNAseq_exp12_06_trajectory_Micr.R` | Uses Monocle 3 to infer microglial transcriptional trajectories and examine pseudotime-associated gene expression. |

### Bulk RNA-seq workflow

| Script | Description |
| --- | --- |
| `RNAseq_bulk_differential_expression.R` | Performs bulk RNA-seq differential gene expression analysis, including the comparison between resilient and demented AD cases, using DESeq2. |
| `RNAseq_bulk_coexpression_network_cd68.R` | Processes bulk RNA-seq data, estimates a gene co-expression network, identifies the CD68-containing module, and performs functional enrichment analyses. |

## Software requirements

The scripts were written in **R**. Major packages used include:

- **Single-nucleus analyses:** `Seurat`, `SeuratWrappers`, `Matrix`, `data.table`, `tidyverse`, `DoubletFinder`, `dbscan`, `ggdist`, `patchwork`, `miloR`, `SingleCellExperiment`, `monocle3`, `statmod`, `MASS`, and `scales`.
- **Bulk analyses:** `DESeq2`, `limma`, `dynamicTreeCut`, `clusterProfiler`, `org.Hs.eg.db`, `dplyr`, `tibble`, and `ggplot2`.

## Reproducible computational environment

The computational environment is documented using `renv`
and Docker.

- R version: 4.5.2
- Bioconductor version: 3.22
- R packages recorded in `renv.lock`: 336

### Reproduce the environment using Docker

Install Docker and clone this repository. From the
repository root, run:

```bash
docker build -t rosmap-ad-resilience:1.0 .
```

To start an interactive R session:

```bash
docker run --rm -it rosmap-ad-resilience:1.0
```

The Docker image contains the R analysis scripts and
the software environment specified by `renv.lock`.

The Docker build was tested on Linux ARM64. All 336
locked package versions were verified, with no missing
packages or version mismatches. The principal analysis
packages were successfully loaded.

A repository-source metadata difference remains for
some Bioconductor packages: the lockfile records
R-universe, whereas the Linux installation identifies
Bioconductor 3.22.

### Data availability and reproducibility limitations

The repository does not contain controlled-access ROSMAP
participant-level data.

The Docker image provides the software environment and
analysis scripts, but it does not reproduce the results
automatically. Authorized ROSMAP data access and
configuration of the required input paths are necessary
to execute the analyses.

The complete analytical workflows have not been
independently rerun inside Docker.

## Citation

If you use these scripts, please cite the associated study:

**Kumar et al. _Tau Pathology in Synapses, Microglial Gene Expression Trajectories, and Resilience to Alzheimer Disease._** [Publication details/DOI to be added when available.]

## Contact

For questions about the analysis code, please contact the corresponding authors listed in the associated manuscript.
