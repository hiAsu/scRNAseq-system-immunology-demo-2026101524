# 02_qc_cluster_marker.R
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

seu <- readRDS("results/objects/01_raw_seurat_object.rds")

pdf("figures/figure1/QC_violin_before_filtering.pdf", width = 10, height = 5)
print(VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
dev.off()

seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 3000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50)
seu <- FindNeighbors(seu, dims = 1:30)
seu <- FindClusters(seu, resolution = 0.5)
seu <- RunUMAP(seu, dims = 1:30)

pdf("figures/figure1/UMAP_clusters.pdf", width = 6, height = 5)
print(DimPlot(seu, reduction = "umap", label = TRUE))
dev.off()

markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = "results/tables/cluster_markers.csv", row.names = FALSE)

marker_genes <- c("CD3D","CD3E","TRAC","MS4A1","CD79A","NKG7","GNLY","LYZ","LST1","S100A8","S100A9","FCGR3A","MS4A7","MKI67","TOP2A")

pdf("figures/figure1/marker_dotplot.pdf", width = 12, height = 6)
print(DotPlot(seu, features = marker_genes) + RotatedAxis())
dev.off()

pdf("figures/figure1/featureplot_marker_genes.pdf", width = 10, height = 8)
print(FeaturePlot(seu, features = c("CD3D","MS4A1","LYZ","NKG7"), ncol = 2))
dev.off()

saveRDS(seu, file = "results/objects/02_processed_seurat_object.rds")