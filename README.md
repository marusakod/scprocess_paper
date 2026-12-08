# `scprocess` manuscipt figures  

Analysis code and figures for the [`scprocess` manuscript](https://www.biorxiv.org/content/10.64898/2026.03.09.710141v1), comparing highly-variable-gene (HVG) selection strategies across published human brain single-nucleus/single-cell RNA-seq datasets.

## Overview

We applied `scprocess` ([v0.1.0](https://github.com/marusakod/scprocess/releases/tag/v0.1.0)) to raw sequencing data from ten published human brain snRNA-seq studies. For each study, ambient RNA contamination was removed using `CellBender`.` Cell types were annotated using the human whole brain classifier integrated into `scprocess`. We used both batch unaware (`hvg_method: all`) and batch aware (`hvg_method: sample`) HVG selection strategies within `scprocess`, for both the full dataset and three individual lineages (using the `zoom` rule) - astrocytes, oligodendrocytes and myeloid cells.

## Reproducing the figures

1. Install the R packages listed in [Software versions](#software-versions) below.
2. Knit `analysis/compare_hvg_methods.Rmd` file.

## Software versions

| Software | Version |
| --- | --- |
| R | 4.6.0 |
| data.table | 1.18.6.1 |
| ggplot2 | 4.0.3 |
| yaml | 2.3.12 |
| scales | 1.4.0 |
| magrittr | 2.0.5 |
| ggbeeswarm | 0.7.3 |
| stringr | 1.6.0 |
| ComplexHeatmap | 2.28.0 |
| circlize | 0.4.18 |
| SingleCellExperiment | 1.34.0 |
| edgeR | 4.10.7 |
| patchwork | 1.3.2 |
| workflowr | 1.7.2 |

## Data availability

- `scprocess` configuration files and study metadata used to run the pipeline can be found in `data/scprocess_configs/`.
- Pseudobulk cell-type count data used to reproduce the ambient gene expression heatmaps is attached to the [v0.1.0 release](https://github.com/marusakod/scprocess_paper/releases/tag/v0.1.0) (`pb_celltypes_data.tar.gz` file)
- Raw sequencing data for each study are publicly available under the following accession numbers:

| Study | Accession |
| --- | --- |
| [Absinta et al. 2021](https://doi.org/10.1038/s41586-021-03892-7) | GEO:GSE180759 |
| [Smajic et al. 2022](https://doi.org/10.1093/brain/awab446) | GEO:GSE157783 |
| [Macnair et al. 2025](https://doi.org/10.1016/j.neuron.2024.11.016) | EGA:EGAD00001009169 |
| [Li et al. 2023](https://doi.org/10.1038/s41467-023-41033-y) | GEO:GSE219281 |
| [Bostrand et al. 2024](https://doi.org/10.1186/s40478-024-01871-3) | GEO:GSE281069 |
| [Pineda et al. 2024](https://doi.org/10.1016/j.cell.2024.02.031) | GEO:GSE174332 |
| [Butler et al. 2025](https://doi.org/10.1038/s41586-025-09534-6) | GEO:GSE261807 |
| [Fagiani et al. 2025](https://doi.org/10.1038/s41467-025-63371-9) | GEO:GSE277435, GSE277430, GSE280341 |
| [McKeever et al. 2024](https://doi.org/10.1016/j.xgen.2025.101007) | SRA:PRJNA918304 |
| [Morabito et al. 2021](https://doi.org/10.1038/s41588-021-00894-z) | GEO:GSE174367 |