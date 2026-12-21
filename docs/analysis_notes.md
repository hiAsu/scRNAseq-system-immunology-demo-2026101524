#

 Analysis notes
scRNAseq-system-immunology-demo-2026101524

For mouse data, mitochondrial genes usually start with mt-.
 Data type

 Notes
跟踪，拼贴图2，拼贴图

##质量控制参数
-min.cells=3
-最小特征 = 200
-nFeature_RNA > 200
-nFeature_RNA < 6000
-百分比.mt < 15

##维度缩小和聚类
-可变基因=3000
-PCA尺寸=1:30
-分辨率=0.5
-UMAP尺寸=1:30

##注释
对于人类数据，线粒体基因通常以MT-开头。
对于小鼠数据，线粒体基因通常以mt-开头。

## Research field

Medical omics and systems immunology

## Input data

The input data should be stored locally in:

```text
data/raw/filtered_feature_bc_matrix/


```markdown
## Marker gene analysis

```text
only.pos = TRUE
min.pct = 0.25
logfc.threshold = 0.25
