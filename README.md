# ==============================================================
# 🧬 PM10 vs Air scRNA-seq Analysis Pipeline
# Seurat v5 | Doublet Detection | Harmony | SingleR | DEGs
# ==============================================================

# --------------------------------------------------------------
# 📌 PROJECT SUMMARY
# --------------------------------------------------------------
# This repository contains a fully reproducible Seurat-based
# single-cell RNA-seq workflow analyzing mouse corneal immune
# compartments across PM10 and Air conditions.
#
# The pipeline includes:
#   - Stringent QC and filtering
#   - scDblFinder doublet detection
#   - Harmony batch correction
#   - Multi-resolution clustering
#   - SingleR cell-type annotation
#   - Pseudobulk transcriptome generation
#   - Cluster and condition-specific DEGs
#   - Pro-inflammatory module scoring
#   - Reclustering of immune subpopulations
#
# Designed for reproducibility, structured outputs, and
# publication-ready visualization.
# --------------------------------------------------------------


# ==============================================================
# 1️⃣ LIBRARY LOADING
# ==============================================================

# Core packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# Doublet detection
library(scDblFinder)
library(SingleCellExperiment)

# Batch correction
library(harmony)

# --------------------------------------------------------------
# All scripts assume consistent directory structure and
# reproducible output saving.
# --------------------------------------------------------------


# ==============================================================
# 2️⃣ DATA LOADING & INITIALIZATION
# ==============================================================

# Read 10X matrices
PM10 <- Read10X("PM10/")
Air  <- Read10X("Air/")

# Create Seurat objects
PM10 <- CreateSeuratObject(PM10, min.cells = 30, min.features = 500)
Air  <- CreateSeuratObject(Air,  min.cells = 30, min.features = 500)

# Save initial objects
saveRDS(PM10, "PM10.rds")
saveRDS(Air,  "Air.rds")


# ==============================================================
# 3️⃣ QUALITY CONTROL
# ==============================================================

# Calculate mitochondrial percentage
PM10$percent.mt <- PercentageFeatureSet(PM10, pattern = "^mt-")
Air$percent.mt  <- PercentageFeatureSet(Air,  pattern = "^mt-")

# QC filtering thresholds
# PM10: 500–6000 genes, <10% mito
# Air:  500–7000 genes, <10% mito

PM10 <- subset(PM10, nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 10)
Air  <- subset(Air,  nFeature_RNA > 500 & nFeature_RNA < 7000 & percent.mt < 10)

# Outputs:
#   - Violin plots (QC_plots/)
#   - Quantile summary tables (CSV)


# ==============================================================
# 4️⃣ DOUBLET DETECTION (scDblFinder)
# ==============================================================

sce_PM10 <- as.SingleCellExperiment(PM10)
sce_Air  <- as.SingleCellExperiment(Air)

sce_PM10 <- scDblFinder(sce_PM10)
sce_Air  <- scDblFinder(sce_Air)

PM10$scDblFinder.class <- sce_PM10$scDblFinder.class
Air$scDblFinder.class  <- sce_Air$scDblFinder.class

# Merge pre-filter
data.merge.pre_doublet <- merge(PM10, y = Air)

# Archive
saveRDS(data.merge.pre_doublet,
        "PM10_Air_merged_before_doublet_filter.rds")

# Retain singlets only
data.merge <- subset(data.merge.pre_doublet,
                     subset = scDblFinder.class == "singlet")


# ==============================================================
# 5️⃣ PREPROCESSING & HARMONY INTEGRATION
# ==============================================================

data.merge <- NormalizeData(data.merge)
data.merge <- FindVariableFeatures(data.merge)
data.merge <- ScaleData(data.merge)
data.merge <- RunPCA(data.merge)

# Batch correction
data.merge <- RunHarmony(data.merge, group.by.vars = "orig.ident")

# UMAP & clustering
data.merge <- RunUMAP(data.merge, reduction = "harmony", dims = 1:20)
data.merge <- FindNeighbors(data.merge, reduction = "harmony", dims = 1:20)

# Test resolutions
for (res in c(0.01, 0.1, 0.5, 0.8, 1.0)) {
  data.merge <- FindClusters(data.merge, resolution = res)
}

saveRDS(data.merge, "PM10_Air_merged_final.rds")


# ==============================================================
# 6️⃣ CLUSTER VISUALIZATION
# ==============================================================

# Cluster highlight UMAPs
Idents(data.merge) <- data.merge$RNA_snn_res.1

# For each cluster:
#   - Highlight cluster in red
#   - Grey out other cells
#   - Save PNG


# ==============================================================
# 7️⃣ MARKER EXPRESSION ANALYSIS
# ==============================================================

# Marker categories:
#   - Epithelial
#   - Stromal
#   - Endothelial
#   - Immune
#   - Proliferating
#   - Fibrocytes

# Generate:
#   - FeaturePlots
#   - ViolinPlots
# Save to QC_plots/Marker_Expression/


# ==============================================================
# 8️⃣ CLUSTER-LEVEL ANALYSIS
# ==============================================================

# Cell counts and percentages
# Output: Cluster_Summary_Resolution_1.0.csv

# Average transcriptomes
avg.exp <- AverageExpression(data.merge)
write.csv(avg.exp$RNA,
          "Cluster_Transcriptomes_Combined_1.csv")

# DEGs
markers <- FindAllMarkers(data.merge)
markers <- markers %>% filter(p_val_adj < 0.05)

# Extract top 10 & top 15 per cluster
# Generate heatmaps


# ==============================================================
# 9️⃣ Mki67 PROLIFERATION ANALYSIS
# ==============================================================

# Identify Mki67+ cells
# Compute percentages:
#   - Global
#   - By sample
#   - By cluster

# Generate red-overlay UMAPs
# Save summary CSV


# ==============================================================
# 🔟 CLUSTER 15 RECLUSTERING
# ==============================================================

cluster15 <- subset(data.merge, idents = 15)

cluster15 <- NormalizeData(cluster15)
cluster15 <- FindVariableFeatures(cluster15)
cluster15 <- ScaleData(cluster15)
cluster15 <- RunPCA(cluster15)
cluster15 <- FindNeighbors(cluster15, dims = 1:20)

# Multi-resolution reclustering
for (res in c(0.1, 0.5, 0.8, 1.0, 1.2)) {
  cluster15 <- FindClusters(cluster15, resolution = res)
}

saveRDS(cluster15, "cluster15_reclustered.rds")


# ==============================================================
# 1️⃣1️⃣ SINGLE R ANNOTATION
# ==============================================================

library(celldex)
ref <- MouseRNAseqData()

pred <- SingleR(test = cluster15@assays$RNA@data,
                ref = ref,
                labels = ref$label.main)

cluster15$SingleR_label <- pred$labels

# Generate:
#   - SingleR-colored UMAPs
#   - Cell-type quantification tables
#   - Pseudobulk transcriptomes by condition


# ==============================================================
# 1️⃣2️⃣ PRO-INFLAMMATORY MODULE ANALYSIS
# ==============================================================

inflammatory.genes <- c("Il1b","Il6","Tnf","S100a8")

cluster15 <- AddModuleScore(cluster15,
                            features = list(inflammatory.genes),
                            name = "Inflammation")

# Compare Air vs PM10
# Extract significant DEGs
# Generate heatmaps and overlays


# ==============================================================
# 📂 OUTPUT SUMMARY
# ==============================================================

# Generated Outputs:
#   - Pre & post doublet Seurat objects (.rds)
#   - QC violin plots (PNG)
#   - Quantile tables (CSV)
#   - UMAPs across resolutions (PNG)
#   - Cluster highlight plots (PNG)
#   - Marker expression plots (PNG)
#   - Transcriptome summaries (CSV)
#   - DEG tables (CSV)
#   - Heatmaps (PNG)
#   - Mki67+ summary tables (CSV)
#   - Reclustering outputs (.rds + CSV)
#   - SingleR annotation summaries
#   - Pro-inflammatory module results

# ==============================================================
# 🔬 Author
# Sai Giridhar Reddy Bugulu
# M.S. Bioinformatics | scRNA-seq | Statistical Modeling
# ==============================================================

