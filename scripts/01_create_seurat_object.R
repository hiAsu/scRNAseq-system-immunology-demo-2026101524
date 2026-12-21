# 01_create_seurat_object.R
library(Seurat)
library(dplyr)

data_dir <- "data/raw/filtered_feature_bc_matrix"
counts <- Read10X(data.dir = data_dir)

seu <- CreateSeuratObject(
  counts = counts,
  project = "scRNAseq_system_immunology_demo",
  min.cells = 3,
  min.features = 200
)

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

saveRDS(seu, file = "results/objects/01_raw_seurat_object.rds")