# Bulk RNA-seq deconvolution pipeline for estimating cell-type proportions
#
# Description:
# This pipeline estimates the proportion of cell types in a bulk RNA-seq tissue sample
# by deconvolving bulk expression data using marker genes derived from single-cell RNA-seq.
#
# Reference:
# Islam M, Behura SK. Single-Cell Transcriptional Response of the Placenta to the Ablation
# of Caveolin-1: Insights into the Adaptive Regulation of the Brain–Placental Axis in Mice.
# Cells. 2024 Jan 24;13(3):215.
#
# Required inputs:
# 1. A Seurat object containing single-cell RNA-seq data (e.g., `pw`)
# 2. A marker-gene table derived from single-cell analysis (e.g., `markers`)
# 3. Gene-length information as a two-column data frame with gene names and gene lengths
# 4. Bulk RNA-seq expression matrix for the tissue sample to be deconvolved
#
# Notes:
# - Update object and variable names as needed for your own dataset.
# - Make sure the marker-gene selection criteria are appropriate for your analysis.
# - Confirm that gene identifiers are consistent across all input datasets.

library(recount)
library(granulator)

# Create pseudobulk gene-expression profiles from a single-cell Seurat object
# (e.g., a UMAP or tSNE-based object named `pw`)
pw1 <- as.data.frame(
  Seurat:::PseudobulkExpression(
    object = pw,
    pb.method = "aggregate",
    slot = "counts"
  )$RNA
)

# Add gene names to the pseudobulk count matrix
pw1$gene_name <- row.names(pw1)

# Prepare a data frame containing gene lengths from an annotation source such as Ensembl.
# The object `gene_length` should be a two-column data frame with:
#   column 1 = gene_name
#   column 2 = gene_length

# Example placeholder for merging gene lengths with the pseudobulk matrix
# Replace this step with your actual merge/preprocessing code as needed.
pw2 <- pw1

# Normalize pseudobulk read counts to transcripts per million (TPM)
tpm_pw <- as.data.frame(get_TPM(as.matrix(pw2), gene_length))

# Add gene names to the TPM data frame
tpm_pw$gene_name <- pw2$gene_name

# Subset the pseudobulk TPM matrix to include only marker genes identified
# from the single-cell RNA-seq dataset
m <- subset(
  markers,
  markers$p_val.x < 0.01 & markers$avg_log2FC.x > 1 &
    markers$p_val.y < 0.01 & markers$avg_log2FC.y > 1
)

tpw <- subset(tpm_pw, tpm_pw$gene_name %in% m$gene)

# Assign gene names as row names, then remove the gene_name column
row.names(tpw) <- tpw$gene_name
tpw$gene_name <- NULL

# Use granulator to deconvolve bulk RNA-seq data and estimate cell-type proportions
# Replace `bulk_matrix` with your tissue bulk RNA-seq expression matrix.
tissue_cell_prop <- deconvolute(
  m = as.matrix(bulk_matrix),
  method = "dtangle",
  sigMatrix = as.matrix(tpw)
)

# View output
print(tissue_cell_prop)
