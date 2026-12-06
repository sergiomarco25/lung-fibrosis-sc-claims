# Export the Vannan 2025 Xenium Seurat object (GEO GSE250346, corrected 08/2024 release) to files Python can read:
#   <out>/matrix.mtx   raw counts, genes x cells (MatrixMarket, from the RNA assay's counts layer)
#   <out>/features.tsv gene symbols (one per line, matrix row order)
#   <out>/barcodes.tsv cell ids (matrix column order)
#   <out>/metadata.csv cell metadata (meta.data, first column = cell id)
# The object is only read (readRDS of a data file; nothing in it is executed beyond deserialisation).
# Usage (needs SeuratObject + Matrix; env oktopy_sens has them, mast_rev has no SeuratObject):
#   srun -n 1 -p cpu_p -q cpu_normal -c 4 --mem=120G -t 02:00:00 \
#     ~/.local/share/mamba/envs/oktopy_sens/bin/Rscript scripts/dev/export_vannan2025.R \
#     raw/vannan2025/GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds \
#     data/lung_fibrosis_claims/tmp/vannan2025_export
args <- commandArgs(trailingOnly = TRUE)
rds <- args[1]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
t0 <- Sys.time()
obj <- readRDS(rds)
cat("class:", class(obj), "\n")
cat("assays:", paste(Assays(obj), collapse = ", "), " default:", DefaultAssay(obj), "\n")
print(obj)
md <- obj@meta.data
cat("meta.data columns:\n"); print(colnames(md))
print(head(md, 3))
for (col in colnames(md)) {
  v <- md[[col]]
  if (is.character(v) || is.factor(v)) {
    u <- unique(as.character(v))
    cat(sprintf("-- %s: %d values\n", col, length(u)))
    if (length(u) <= 80) print(table(as.character(v), useNA = "ifany"))
  }
}
assay <- if ("RNA" %in% Assays(obj)) "RNA" else DefaultAssay(obj)
cnt <- tryCatch(LayerData(obj, assay = assay, layer = "counts"),
                error = function(e) GetAssayData(obj, assay = assay, slot = "counts"))
cnt <- as(cnt, "CsparseMatrix")
cat("counts:", nrow(cnt), "genes x", ncol(cnt), "cells; nnz", length(cnt@x),
    "; integer:", all(cnt@x == round(cnt@x)), "; max", max(cnt@x), "\n")
stopifnot(identical(colnames(cnt), rownames(md)))
writeMM(cnt, file.path(out, "matrix.mtx"))
writeLines(rownames(cnt), file.path(out, "features.tsv"))
writeLines(colnames(cnt), file.path(out, "barcodes.tsv"))
md <- cbind(cell_id = rownames(md), md)
write.csv(md, file.path(out, "metadata.csv"), row.names = FALSE)
cat("done in", format(Sys.time() - t0), "\n")
