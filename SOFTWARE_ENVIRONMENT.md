# Software environment and R package versions

This document lists the **direct package dependencies identified in the eight R scripts** in this repository, including packages loaded with `library()` and packages called with `package::function()`. The recorded versions were extracted from an author-provided `R_installed_packages.csv` generated from the installed R libraries.

> **Reproducibility limitation:** These are the versions installed when the package inventory was exported. They have **not been verified** as the exact package versions used for the original manuscript analyses. The inventory alone does not record the R interpreter version, operating system, package source/repository, complete transitive dependency graph, or a tested runtime environment. This document is **not** a validated `renv.lock` file or a Docker container.

## Direct dependencies

| R package | Installed version in supplied inventory | Script usage |
| --- | --- | --- |
| `clusterProfiler` | Not present in inventory | Bulk RNA-seq |
| `data.table` | 1.18.6.1 | snRNA-seq |
| `dbscan` | 1.2.7 | snRNA-seq |
| `DESeq2` | 1.50.2 | Bulk RNA-seq |
| `DoubletFinder` | 2.0.6 | snRNA-seq |
| `dplyr` | 1.2.1 | Both workflows |
| `dynamicTreeCut` | 1.63-1 | Bulk RNA-seq |
| `ggdist` | 3.3.3 | snRNA-seq |
| `ggplot2` | 4.0.3 | Both workflows |
| `limma` | 3.66.0 | Bulk RNA-seq |
| `MASS` | 7.3-65 | snRNA-seq |
| `Matrix` | 1.7-4 | snRNA-seq |
| `miloR` | 2.6.0 | snRNA-seq |
| `monocle3` | 1.4.27 | snRNA-seq |
| `org.Hs.eg.db` | 3.22.0 | Bulk RNA-seq |
| `patchwork` | 1.3.2 | snRNA-seq |
| `scales` | 1.4.0 | snRNA-seq |
| `Seurat` | 5.6.0 | snRNA-seq |
| `SeuratWrappers` | 0.4.0 | snRNA-seq |
| `SingleCellExperiment` | 1.32.0 | snRNA-seq |
| `statmod` | 1.5.2 | snRNA-seq |
| `tibble` | 3.3.1 | Bulk RNA-seq |
| `tidyr` | 1.3.2 | snRNA-seq |
| `tidyverse` | 2.0.0 | snRNA-seq |

**Missing direct dependency:** `clusterProfiler` is used in `RNAseq_bulk_coexpression_network_cd68.R`, but it was not present in the supplied installed-package inventory. Its version cannot be established from the material provided. It may have been installed in another R environment, on another machine, or removed/updated since the analysis.

**Additional observation:** `renv` was not present in the supplied inventory. It should be installed if you wish to generate an `renv.lock` file locally.

## Capturing the R interpreter and system information

In RStudio on the computer/environment you intend to document, run:

```r
R.version.string
writeLines(capture.output(sessionInfo()), "R_sessionInfo.txt")
```

If the work was originally carried out in a different R environment, use the original environment to capture its versions where possible. `sessionInfo()` captures the current session, not historical versions.

## Generating a proper `renv.lock` file

The package/version table above is a human-readable record. For a machine-readable lockfile, use the `renv` package within an R project that contains the scripts and the appropriate package environment. For example, after creating or opening the local R project and confirming its installed packages:

```r
install.packages("renv")  # only if not already installed
renv::init()               # initializes renv for the current project
renv::snapshot()           # records project dependencies and package versions
```

**Important:** `renv::init()` changes how a project manages its R library and can trigger environment setup. Do this in a *separate local copy* of the repository, and review the resulting `renv.lock` before publishing. If the lockfile reports missing packages or unknown installation sources, resolve those issues first. Never invent a version or source for `clusterProfiler`. A lockfile should be **tested using `renv::restore()` in a clean environment** before describing it as reproducible.

## Data availability and limitations

The source ROSMAP transcriptomic and participant-level clinical/neuropathological data are not part of this repository. Access requires applicable authorization and data-use agreements with Rush University / Rush Alzheimer's Disease Center. Some scripts contain locally configured paths or interactive analysis choices that users must adapt and document to run the complete workflow. The dependencies listed here do not, by themselves, guarantee full end-to-end reproducibility.
