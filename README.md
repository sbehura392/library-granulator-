DOI: 10.5281/zenodo.19198881
# Bulk RNA-seq Deconvolution for Cell-Type Proportion Estimation

This repository contains an R-based workflow for estimating cell-type proportions in bulk RNA-seq tissue samples by deconvolving bulk expression data using marker genes derived from single-cell RNA-seq.

## Overview

Bulk RNA-seq captures an aggregate signal from multiple cell populations within a tissue. This pipeline uses a marker-based deconvolution strategy to infer the relative proportions of constituent cell types from bulk RNA-seq expression data.

The workflow is based on pseudobulk expression profiles generated from single-cell RNA-seq data and uses the `granulator` package for deconvolution.

## Reference

Islam M, Behura SK. **Single-Cell Transcriptional Response of the Placenta to the Ablation of Caveolin-1: Insights into the Adaptive Regulation of the Brain–Placental Axis in Mice.** *Cells.* 2024;13(3):215.

## Repository Contents

- `bulk_RNAseq_deconvolution_for_celltype_proportion.R` — main R script for deconvolution analysis
- `README.md` — project overview, usage, and documentation
- `LICENSE` — repository license
- `CITATION.cff` — citation metadata for GitHub
- `.gitignore` — recommended files and folders to exclude from version control

## Requirements

Install the following R packages before running the script:

```r
install.packages("recount")
# Install granulator according to its official installation instructions if not available on CRAN
```

You will also need:

- R (recommended version 4.2 or later)
- A Seurat object containing single-cell RNA-seq data
- A marker-gene table from single-cell differential expression analysis
- Gene-length annotation data
- A bulk RNA-seq expression matrix for the target tissue sample

## Input Data

The pipeline assumes the following core inputs:

1. **Single-cell RNA-seq object**
   - A Seurat object (e.g., `pw`) used to generate pseudobulk expression.

2. **Marker-gene table**
   - A data frame named `markers` containing differential expression statistics used to select cell-type marker genes.

3. **Gene-length data**
   - A two-column data frame named `gene_length` with gene names and gene lengths.

4. **Bulk RNA-seq matrix**
   - An expression matrix named `bulk_matrix` representing the bulk RNA-seq sample(s) to be deconvolved.

## Workflow Summary

1. Generate pseudobulk counts from the single-cell Seurat object.
2. Add gene identifiers to the pseudobulk matrix.
3. Normalize pseudobulk counts to TPM using gene-length information.
4. Select high-confidence marker genes from the single-cell marker table.
5. Subset the pseudobulk TPM matrix to marker genes.
6. Run deconvolution on the bulk RNA-seq matrix using `granulator`.
7. Output the predicted cell-type proportions.

## Usage

Run the script in R:

```r
source("bulk_RNAseq_deconvolution_for_celltype_proportion.R")
```

Before running, update the input objects and preprocessing steps so they match your own dataset and file structure.

## Important Notes

- The current script is a template and may require adaptation for your dataset.
- Ensure that gene identifiers are harmonized across the pseudobulk matrix, marker table, gene-length table, and bulk RNA-seq matrix.
- Review marker-gene filtering thresholds before final analysis.
- Replace placeholder objects such as `bulk_matrix` with your actual data.

## Suggested Citation

If you use this workflow, please cite the associated publication listed above and cite this repository using the metadata provided in `CITATION.cff`.

## License

This repository is released under the MIT License.
