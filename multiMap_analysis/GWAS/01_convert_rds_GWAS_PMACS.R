library(Matrix)
library(Seurat)
library(Signac)
library(data.table)

conv_dir <- "/home/levinsj/MultiOme/MergedObjects/R_objects/conversion_files"
rds_out_path <- "/home/levinsj/MultiOme/MergedObjects/R_objects/GWAS_paired_multiOme.rds"

load_modality_mtx <- function(prefix, dir_path) {
  # Python wrote adata.X.T via scipy.io.mmwrite, so rows = features, cols = cells
  mat <- Matrix::readMM(file.path(dir_path, paste0(prefix, "_matrix.mtx")))
  mat <- as(mat, "dgCMatrix")

  features <- fread(
    file.path(dir_path, paste0(prefix, "_features.tsv")),
    header = FALSE
  )[[1]]
  barcodes <- fread(
    file.path(dir_path, paste0(prefix, "_barcodes.tsv")),
    header = FALSE
  )[[1]]

  rownames(mat) <- make.unique(as.character(features))
  colnames(mat) <- as.character(barcodes)

  meta <- fread(file.path(dir_path, paste0(prefix, "_metadata.csv")), data.table = FALSE)
  if ("V1" %in% colnames(meta)) {
    rownames(meta) <- meta$V1
    meta$V1 <- NULL
  } else if (nrow(meta) == ncol(mat)) {
    rownames(meta) <- colnames(mat)
  }
  meta <- meta[colnames(mat), , drop = FALSE]

  list(counts = mat, meta = meta)
}

gex_data  <- load_modality_mtx("GEX_GWAS", conv_dir)
atac_data <- load_modality_mtx("ATAC_GWAS", conv_dir)

common_cells <- intersect(colnames(gex_data$counts), colnames(atac_data$counts))
rna_counts  <- gex_data$counts[, common_cells, drop = FALSE]
atac_counts <- atac_data$counts[, common_cells, drop = FALSE]
meta_df     <- gex_data$meta[common_cells, , drop = FALSE]

seu <- CreateSeuratObject(
  counts = rna_counts,
  assay = "RNA",
  meta.data = meta_df,
  min.cells = 0,
  min.features = 0
)

seu[["ATAC"]] <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  min.cells = 0,
  min.features = 0
)

dir.create(dirname(rds_out_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(seu, file = rds_out_path)
