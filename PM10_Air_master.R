#  Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(scDblFinder)  # Doublet detection
library(SingleCellExperiment)  # Required for scDblFinder
library(harmony)  # Batch correction

# Set working directory
setwd("//ad.wayne.edu/Users/hx8026/Desktop/PM10 Air scRNA")

#  Load PM10 and Air datasets
PM10 <- Read10X(data.dir = "//ad.wayne.edu/Users/hx8026/Desktop/PM10 Air scRNA/PM10")
Air <- Read10X(data.dir = "//ad.wayne.edu/Users/hx8026/Desktop/PM10 Air scRNA/Air")

#  Initialize Seurat objects
PM10 <- CreateSeuratObject(counts = PM10, project = "PM10", min.cells = 30, min.features = 500)
Air <- CreateSeuratObject(counts = Air, project = "Air", min.cells = 30, min.features = 500)

#  Save individual Seurat objects
saveRDS(PM10, file = "PM10.rds")
saveRDS(Air, file = "Air.rds")

#  Store in a list
data.list <- list("PM10" = PM10, "Air" = Air)

#  Calculate mitochondrial gene percentage
for (i in names(data.list)) {
  data.list[[i]][["percent.mt"]] <- PercentageFeatureSet(data.list[[i]], pattern = "^mt-")
}

#  Create QC plots directory
dir.create("./QC_plots", showWarnings = FALSE)

#  Generate QC plots
for (i in names(data.list)) {
  png(filename = paste0("./QC_plots/", i, ".png"), width = 350, height = 300)
  print(VlnPlot(data.list[[i]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  dev.off()
}

#  Filter based on nFeature_RNA and percent.mt
nFeature.list <- list("PM10" = c(6000, 500), "Air" = c(7000, 500))
percent.mt.list <- list("PM10" = 10, "Air" = 10)

for (i in names(data.list)) {
  data.list[[i]] <- subset(data.list[[i]], 
                           subset = nFeature_RNA > nFeature.list[[i]][2] & 
                             nFeature_RNA < nFeature.list[[i]][1] & 
                             percent.mt < percent.mt.list[[i]])
}

# Define quantiles to compute
quantile_probs <- c(0, 0.01, 0.05, 0.10, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)

# Initialize empty data frames for combined output
nFeature_quantiles <- data.frame(Quantile = names(quantile(0:1, probs = quantile_probs)))
nCount_quantiles <- data.frame(Quantile = names(quantile(0:1, probs = quantile_probs)))

# Loop through PM10 and Air
for (i in names(data.list)) {
  meta <- data.list[[i]]@meta.data
  
  gene_q <- quantile(meta$nFeature_RNA, probs = quantile_probs)
  count_q <- quantile(meta$nCount_RNA, probs = quantile_probs)
  
  nFeature_quantiles[[i]] <- as.numeric(gene_q)
  nCount_quantiles[[i]] <- as.numeric(count_q)
}

# Save as CSV
write.csv(nFeature_quantiles, "QC_plots/Gene_Number_Quantiles_PM10_Air.csv", row.names = FALSE)
write.csv(nCount_quantiles, "QC_plots/NCount_Quantiles_PM10_Air.csv", row.names = FALSE)

print("✅ Saved combined quantile summaries:")
print("- Gene number: QC_plots/Gene_Number_Quantiles_PM10_Air.csv")
print("- nCount: QC_plots/NCount_Quantiles_PM10_Air.csv")


# ✅ **Detect & Visualize Doublets BEFORE Filtering**
dir.create("./QC_plots/Doublet_Highlight", showWarnings = FALSE, recursive = TRUE)

for (i in names(data.list)) {
  print(paste("Processing doublet detection for:", i))
  
  # Convert to SingleCellExperiment
  sce <- as.SingleCellExperiment(data.list[[i]])
  
  # Run scDblFinder
  set.seed(1234)
  sce <- scDblFinder(sce)
  
  # Add doublet classification back to Seurat object metadata
  data.list[[i]]$scDblFinder.class <- sce$scDblFinder.class
}

# ✅ Merge datasets BEFORE filtering doublets
data.merge.pre_doublet <- merge(
  x = data.list[[1]],
  y = data.list[[2]],
  add.cell.ids = names(data.list)
)

# ✅ Normalize, Find Variable Features, Scale Data, and Run PCA
data.merge.pre_doublet <- NormalizeData(data.merge.pre_doublet)
data.merge.pre_doublet <- FindVariableFeatures(data.merge.pre_doublet, selection.method = "vst", nfeatures = 2000)
data.merge.pre_doublet <- ScaleData(data.merge.pre_doublet)
data.merge.pre_doublet <- RunPCA(data.merge.pre_doublet, features = VariableFeatures(object = data.merge.pre_doublet))

# ✅ Run UMAP BEFORE filtering doublets
set.seed(1234)
data.merge.pre_doublet <- RunUMAP(data.merge.pre_doublet, dims = 1:20)

# Function to generate UMAP plots for singlets, doublets, and both together on the merged dataset
generate_doublet_singlet_umap <- function(dataset_name) {
  # Get singlets & doublets for PM10 or Air in merged dataset
  singlet_cells <- WhichCells(data.merge.pre_doublet, expression = orig.ident == dataset_name & scDblFinder.class == "singlet")
  doublet_cells <- WhichCells(data.merge.pre_doublet, expression = orig.ident == dataset_name & scDblFinder.class == "doublet")
  
  plot_title_singlets <- paste("UMAP Singlets -", dataset_name)
  plot_title_doublets <- paste("UMAP Doublets -", dataset_name)
  plot_title_both <- paste("UMAP Singlets & Doublets -", dataset_name)
  
  file_singlets <- paste0("./QC_plots/Doublet_Highlight/Singlets_", dataset_name, ".png")
  file_doublets <- paste0("./QC_plots/Doublet_Highlight/Doublets_", dataset_name, ".png")
  file_both <- paste0("./QC_plots/Doublet_Highlight/Singlets_Doublets_", dataset_name, ".png")
  
  # Generate UMAP for Singlets Only
  png(filename = file_singlets, width = 1000, height = 800)
  plot_singlets <- DimPlot(
    data.merge.pre_doublet,
    reduction = "umap",
    cells.highlight = list(Singlets = singlet_cells),
    cols.highlight = c("blue"),
    cols = "gray80",
    pt.size = 1.8,
    sizes.highlight = 1.8
  ) +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 22, face = "bold"),
      axis.title = element_text(size = 22, face = "bold"),
      axis.line = element_line(size = 3),
      plot.title = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(size = 20, face = "bold"),
      axis.ticks = element_line(size = 2.5),
      axis.ticks.length = unit(8, "pt"),
      axis.text.y = element_text(size = 20, face = "bold")
    ) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    ggtitle(plot_title_singlets)
  
  print(plot_singlets)
  dev.off()
  
  # Generate UMAP for Doublets Only
  png(filename = file_doublets, width = 1000, height = 800)
  plot_doublets <- DimPlot(
    data.merge.pre_doublet,
    reduction = "umap",
    cells.highlight = list(Doublets = doublet_cells),
    cols.highlight = c("red"),
    cols = "gray80",
    pt.size = 1.8,
    sizes.highlight = 1.8
  ) +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 22, face = "bold"),
      axis.title = element_text(size = 22, face = "bold"),
      axis.line = element_line(size = 3),
      plot.title = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(size = 20, face = "bold"),
      axis.ticks = element_line(size = 2.5),
      axis.ticks.length = unit(8, "pt"),
      axis.text.y = element_text(size = 20, face = "bold")
    ) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    ggtitle(plot_title_doublets)
  
  print(plot_doublets)
  dev.off()
  
  # Generate UMAP for Both Singlets & Doublets
  png(filename = file_both, width = 1000, height = 800)
  plot_both <- DimPlot(
    data.merge.pre_doublet,
    reduction = "umap",
    cells.highlight = list(Singlets = singlet_cells, Doublets = doublet_cells),
    cols.highlight = c("blue", "red"),
    cols = "gray80",
    pt.size = 1.8,
    sizes.highlight = 1.8
  ) +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 22, face = "bold"),
      axis.title = element_text(size = 22, face = "bold"),
      axis.line = element_line(size = 3),
      plot.title = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(size = 20, face = "bold"),
      axis.ticks = element_line(size = 2.5),
      axis.ticks.length = unit(8, "pt"),
      axis.text.y = element_text(size = 20, face = "bold")
    ) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    ggtitle(plot_title_both)
  
  print(plot_both)
  dev.off()
}

# Generate UMAPs for PM10 (on merged dataset)
generate_doublet_singlet_umap("PM10")

# Generate UMAPs for Air (on merged dataset)
generate_doublet_singlet_umap("Air")


#  Save dataset BEFORE filtering doublets
saveRDS(data.merge.pre_doublet, file = "PM10_Air_merged_before_doublet_filter.rds")

#  **Remove Doublets**
data.merge <- subset(data.merge.pre_doublet, subset = scDblFinder.class == "singlet")

#  **Run Harmony Batch Correction**
data.merge <- RunHarmony(data.merge, group.by.vars = "orig.ident")

#  **Run UMAP with Harmony-Corrected Data**
data.merge <- RunUMAP(data.merge, reduction = "harmony", dims = 1:20)

#  **Find Neighbors and Clusters**
data.merge <- FindNeighbors(data.merge, reduction = "harmony", dims = 1:20)

#  **Generate UMAPs at Multiple Resolutions**
dir.create("./result", showWarnings = FALSE)

resolutions <- c(0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.875, 0.9, 1)

for (res in resolutions) {
  data.merge <- FindClusters(data.merge, resolution = res)
  
  png(filename = paste0("./result/Harmony_UMAP_res_", res, ".png"), width = 500, height = 500)
  
  plot_umap <- DimPlot(
    data.merge,
    group.by = paste0("RNA_snn_res.", res),
    reduction = "umap",
    label = TRUE
  ) +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 22, face = "bold"),
      axis.title = element_text(size = 22, face = "bold"),
      axis.line = element_line(size = 3),
      plot.title = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(size = 20, face = "bold"),
      axis.ticks = element_line(size = 2.5),
      axis.ticks.length = unit(8, "pt"),
      axis.text.y = element_text(size = 20, face = "bold")
    ) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    ggtitle(paste("UMAP Clusters - Resolution", res))
  
  print(plot_umap)
  dev.off()
}

print(" UMAP plots for all clustering resolutions saved successfully.")

#  **Save Final Processed Dataset**
saveRDS(data.merge, file = "PM10_Air_merged_final.rds")
print(" Final processed dataset saved successfully at: PM10_Air_merged_final.rds")

# ************************ 1 res dispersion plots ********************************

# Ensure the active identity is set to RNA_snn_res.1
Idents(data.merge) <- "RNA_snn_res.1"

# Extract unique cluster identifiers for resolution 1
clusters_1 <- levels(Idents(data.merge))

# Create directory for saving cluster-specific plots
dir.create("./QC plots/Cluster_Dispersion_1", showWarnings = FALSE, recursive = TRUE)

# Loop through each cluster and highlight it on the UMAP
for (cluster in clusters_1) {
  png(filename = paste0("./QC plots/Cluster_Dispersion_1/Cluster_", cluster, "_highlight.png"), width = 500, height = 500)
  
  print(
    DimPlot(
      data.merge,
      reduction = "umap",
      cells.highlight = WhichCells(data.merge, idents = cluster),
      cols.highlight = "red",
      cols = "lightgray",
      label = TRUE,  # Show cluster labels
      shuffle = TRUE
    ) +
      ggtitle(paste("UMAP Highlight - Cluster", cluster, "(Res 1)")) +
      labs(x = "UMAP 1", y = "UMAP 2") +
      theme(
        panel.grid = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 18, face = "bold"),
        axis.line = element_line(size = 2),
        axis.ticks = element_line(size = 2),
        axis.ticks.length = unit(5, "pt"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
      )
  )
  
  dev.off()
}

print(" UMAP cluster highlight plots at resolution **1** have been successfully saved ")


# *****************************Marker expression ***************
# Load necessary libraries
library(Seurat)
library(ggplot2)

# Load the saved dataset before any further analysis
data.merge <- readRDS("PM10_Air_merged_final.rds")
print(" Loaded dataset from saved file: PM10_Air_merged_final.rds")


# Ensure resolution 1 clustering is set
Idents(data.merge) <- data.merge$RNA_snn_res.1  # Use resolution 1 clusters

# Set RNA as the active assay for visualization
DefaultAssay(data.merge) <- "RNA"

# Ensure directory exists for marker expression plots
dir.create("./QC_plots/Marker_Expression", showWarnings = FALSE, recursive = TRUE)

# Define marker categories
marker_folders <- list(
  "CEpiC" = c("Krt12", "Pax6", "Cdh1", "Krt5", "Krt6a", "Krt7", "Krt13", "Krt14", "Krt15", 
              "Krt80", "Cldn4", "Muc1", "Muc4", "Muc20", "Krt19"),
  "CSKc" = c("Kera", "Lum", "Vim"),
  "CEndoc" = c("Aqp1", "NCAM1", "Tjp1", "Alcam", "Atp1a1", "Atp1b1"),
  "Immune_Cells" = c("Ptprc", "Cd11b", "Csf1r", "Lyz2", "Fcgr1", "Fcer1g", "Cd74", 
                     "H2-Aa", "H2-Ab1", "C1qa", "C1qb", "C1qc"),
  "Proliferation" = c("Mki67", "Pcna"),
  "Fibrocytes" = c("Cd34", "Cd45", "Col1a1", "Col3a1")
)

# Create directories
dir.create("./QC_plots/Marker_Expression", showWarnings = FALSE)
for (folder in names(marker_folders)) {
  dir.create(paste0("./QC_plots/Marker_Expression/", folder), showWarnings = FALSE)
}

# Generate FeaturePlots and ViolinPlots
for (category in names(marker_folders)) {
  for (gene in marker_folders[[category]]) {
    
    # Check if gene exists in dataset
    if (!(gene %in% rownames(data.merge))) {
      print(paste("Skipping:", gene, "- Not found in dataset."))
      next  
    }
    
    print(paste("Generating FeaturePlot and ViolinPlot for:", gene, "in", category))
    
    # Define file names
    featureplot_file <- paste0("./QC_plots/Marker_Expression/", category, "/", gene, "_FeaturePlot.png")
    violinplot_file <- paste0("./QC_plots/Marker_Expression/", category, "/", gene, "_ViolinPlot.png")
    
    # Save FeaturePlot
    png(featureplot_file, width = 600, height = 600)
    
    print(
      FeaturePlot(
        data.merge,
        features = gene,
        reduction = "umap",
        pt.size = 1.8,
        order = TRUE
      ) +
        scale_color_gradientn(colors = c("gray80", "orange", "darkred")) +
        theme_classic() +  
        theme(
          legend.position = "right",
          legend.text = element_text(size = 14, face = "bold"),
          axis.text = element_text(size = 18, face = "bold"),
          axis.title = element_text(size = 18, face = "bold"),
          axis.line = element_line(size = 2),
          axis.ticks = element_line(size = 2),
          axis.ticks.length = unit(6, "pt"),
          plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
        ) +
        ggtitle(paste(gene, "Expression"))
    )
    
    dev.off()
    
    # Save ViolinPlot
    png(violinplot_file, width = 600, height = 600)
    
    print(
      VlnPlot(
        data.merge,
        features = gene,
        pt.size = 0.2
      ) +
        theme_classic() +  
        theme(
          legend.position = "right",
          legend.text = element_text(size = 14, face = "bold"),
          axis.text = element_text(size = 18, face = "bold"),
          axis.title = element_text(size = 18, face = "bold"),
          axis.line = element_line(size = 2),
          axis.ticks = element_line(size = 2),
          axis.ticks.length = unit(6, "pt"),
          plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
        ) +
        ggtitle(paste(gene, "Expression (Violin Plot)"))
    )
    
    dev.off()
  }
}

print("All marker expression FeaturePlots and ViolinPlots saved successfully.")



# ********************Marker Expression**************************************

# Load necessary libraries
library(Seurat)
library(ggplot2)

#  Load the saved dataset before any further analysis
data.merge <- readRDS("PM10_Air_merged_final.rds")
print(" Loaded dataset from saved file: PM10_Air_merged_final.rds")

#  Ensure resolution 1 clustering is set
Idents(data.merge) <- data.merge$RNA_snn_res.1  # Use resolution 1 clusters

#  Set RNA as the active assay for visualization
DefaultAssay(data.merge) <- "RNA"

#  Ensure directory exists for marker expression plots
dir.create("./QC_plots/Marker_Expression", showWarnings = FALSE, recursive = TRUE)

#  Define marker categories and corresponding directories
marker_folders <- list(
  "CEpiC" = c("Krt12", "Pax6", "Cdh1", "Krt5", "Krt6a", "Krt7", "Krt13", "Krt14", "Krt15", 
              "Krt80", "Cldn4", "Muc1", "Muc4", "Muc20", "Krt19"),
  
  "CSKc" = c("Kera", "Lum", "Vim"),
  
  "CEndoc" = c("Aqp1", "NCAM1", "Tjp1", "Alcam", "Atp1a1", "Atp1b1"),
  
  "Immune_Cells" = c("Ptprc", "Cd34", "Cd45", "Col1a1", "Col1a2", "Csf1r", "Lyz2", 
                     "Fcgr1", "Fcer1g", "Cd74", "H2-Aa", "H2-Ab1", "C1qa", "C1qb", "C1qc"),
  
  "Proliferation" = c("Mki67", "Pcna"),  #  Ki67 (Mki67) and Pcna
  
  "Fibrocytes" = c("Cd34", "Cd45", "Col1a1", "Col3a1")  # CD34, CD45 (Ptprc), Collagen Type I & III
)

#  Retrieve available markers
available_markers <- rownames(data.merge[["RNA"]])

# Loop through each marker category and save FeaturePlots and ViolinPlots
for (folder in names(marker_folders)) {
  markers_to_plot <- intersect(marker_folders[[folder]], available_markers)  # ✅ Only plot available markers
  
  #  Create subdirectories for each marker category
  dir.create(paste0("./QC_plots/Marker_Expression/", folder), showWarnings = FALSE, recursive = TRUE)
  
  for (marker in markers_to_plot) {
    #  Ensure devices are closed before opening new ones
    while (dev.cur() > 1) dev.off()
    
    print(paste("Generating FeaturePlot and ViolinPlot for:", marker, "in", folder))
    
    #  Define file paths
    featureplot_file <- paste0("./QC_plots/Marker_Expression/", folder, "/", marker, "_FeaturePlot.png")
    violinplot_file <- paste0("./QC_plots/Marker_Expression/", folder, "/", marker, "_ViolinPlot.png")
    
    #  Generate FeaturePlot
    png(filename = featureplot_file, width = 600, height = 600)
    plot_feature <- FeaturePlot(
      data.merge,
      features = marker,
      reduction = "umap",
      cols = c("gray80", "orange", "darkred"),  
      pt.size = 1.8,  
      order = TRUE  
    ) +
      theme_classic() +
      theme(
        legend.position = "right",
        legend.text = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 16, face = "bold"),
        axis.line = element_line(size = 2),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
      ) +
      ggtitle(paste(marker, "Expression"))
    
    print(plot_feature)
    dev.off()
    
    #  Generate ViolinPlot
    png(filename = violinplot_file, width = 600, height = 600)
    plot_violin <- VlnPlot(
      data.merge,
      features = marker,
      pt.size = 0.2
    ) +
      theme_classic() +
      theme(
        legend.position = "right",
        legend.text = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 16, face = "bold"),
        axis.line = element_line(size = 2),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
      ) +
      ggtitle(paste(marker, "Expression (Violin Plot)"))
    
    print(plot_violin)
    dev.off()
  }
}

print(" All marker expression FeaturePlots and ViolinPlots saved successfully in 'QC_plots/Marker_Expression' folder.")

# ******************* Number and Percentage of Cells in Each Cluster (Resolution 1.0) *******************

# Load the final processed dataset
data.merge <- readRDS("PM10_Air_merged_final.rds")

# Print confirmation message
print("Successfully loaded PM10_Air_merged_final.rds")

# Load required libraries
library(dplyr)
library(openxlsx)

# Ensure the correct resolution is set
data.merge <- FindClusters(data.merge, resolution = 1.0)

# Get cluster cell counts separately for PM10 and Air
cluster_counts_PM10 <- table(Idents(subset(data.merge, subset = orig.ident == "PM10")))
cluster_counts_Air <- table(Idents(subset(data.merge, subset = orig.ident == "Air")))

# Ensure all clusters are represented, even if missing in one dataset
all_clusters <- unique(c(names(cluster_counts_PM10), names(cluster_counts_Air)))

# Convert to data frames and enforce numeric sorting
cluster_counts_PM10 <- as.data.frame(cluster_counts_PM10)
cluster_counts_Air <- as.data.frame(cluster_counts_Air)

# Convert cluster names to numeric (if possible) for correct sorting
cluster_counts_PM10$Var1 <- as.numeric(as.character(cluster_counts_PM10$Var1))
cluster_counts_Air$Var1 <- as.numeric(as.character(cluster_counts_Air$Var1))

# Convert tables to named vectors
cluster_counts_PM10 <- setNames(cluster_counts_PM10$Freq, cluster_counts_PM10$Var1)
cluster_counts_Air <- setNames(cluster_counts_Air$Freq, cluster_counts_Air$Var1)

# Fill in missing clusters with 0 counts
cluster_counts_PM10[setdiff(all_clusters, names(cluster_counts_PM10))] <- 0
cluster_counts_Air[setdiff(all_clusters, names(cluster_counts_Air))] <- 0

# Convert back to numeric for correct sorting
all_clusters <- as.numeric(all_clusters)

# Sort cluster counts numerically
cluster_counts_PM10 <- cluster_counts_PM10[order(as.numeric(names(cluster_counts_PM10)))]
cluster_counts_Air <- cluster_counts_Air[order(as.numeric(names(cluster_counts_Air)))]

# Calculate total cells for percentage calculations
total_cells_PM10 <- sum(cluster_counts_PM10)
total_cells_Air <- sum(cluster_counts_Air)

# Calculate percentages
cluster_percentages_PM10 <- (cluster_counts_PM10 / total_cells_PM10) * 100
cluster_percentages_Air <- (cluster_counts_Air / total_cells_Air) * 100

# Create a data frame where PM10 and Air are labeled in rows
cluster_summary <- data.frame(
  Clusters = as.character(names(cluster_counts_PM10)),  # Convert back to character for readability
  PM10_Cell_Counts = as.numeric(cluster_counts_PM10),
  Air_Cell_Counts = as.numeric(cluster_counts_Air),
  PM10_Percentage = round(as.numeric(cluster_percentages_PM10), 2),
  Air_Percentage = round(as.numeric(cluster_percentages_Air), 2)
)

# Save the table as CSV with PM10 and Air as rows
write.csv(cluster_summary, file = "Cluster_Summary_Resolution_1.0.csv", row.names = FALSE)

print("Cluster summary (number and percentage of cells for PM10 and Air) saved successfully in 'Cluster_Summary_Resolution_1.0.csv'")


# ************************* PM10 & Air Overlay on UMAP (Grey Background) **************************

# Create directory for greyed-out UMAP overlays if it doesn't exist
dir.create("./QC_plots/UMAP_Overlay_greyed", showWarnings = FALSE, recursive = TRUE)

# Define the sample groups (PM10 and Air)
samples <- c("PM10", "Air")

for (sample in samples) {
  # Identify cells belonging to the sample (PM10 or Air)
  highlighted_cells <- WhichCells(data.merge, expression = orig.ident == sample)
  
  if (length(highlighted_cells) > 0) {
    png(filename = paste0("./QC_plots/UMAP_Overlay_greyed/UMAP_Overlay_", sample, ".png"), width = 600, height = 600)
    
    print(
      DimPlot(
        data.merge, reduction = "umap",
        cells.highlight = highlighted_cells,
        cols.highlight = "blue",  # Highlighted cells in blue
        cols = "lightgray",       # Greyed-out background
        pt.size = 1.8,
        order = FALSE  # Ensures the highlighted cells are not plotted on top
      ) +
        ggtitle(paste("UMAP Overlay:", sample)) +
        labs(x = "UMAP 1", y = "UMAP 2") +
        theme(
          panel.grid = element_blank(),
          legend.position = "none",
          axis.text = element_text(size = 16, face = "bold"),
          axis.title = element_text(size = 18, face = "bold"),
          axis.line = element_line(size = 2),
          axis.ticks = element_line(size = 2),
          axis.ticks.length = unit(5, "pt"),
          plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
        )
    )
    
    dev.off()
    print(paste("UMAP overlay saved for:", sample))
  } else {
    print(paste("Warning: No cells found for", sample, "- skipping plot"))
  }
}

print("Individual UMAP overlays for PM10 and Air saved successfully in 'UMAP_Overlay_greyed' folder.")

# ******************* Transcriptomes of All Clusters in CSV *******************

# Ensure clustering at resolution 1
Idents(data.merge) <- "RNA_snn_res.1"

# Extract cluster transcriptomes (average expression per cluster)
cluster_transcriptomes <- AverageExpression(data.merge, assays = "RNA", slot = "data")

# Convert to a data frame
cluster_transcriptomes_df <- as.data.frame(cluster_transcriptomes$RNA)

# Save transcriptome data to CSV
write.csv(cluster_transcriptomes_df, file = "QC_plots/Cluster_Transcriptomes_Combined_1.csv", row.names = TRUE)

print("Transcriptomes of all clusters at resolution 1 have been saved successfully in 'QC_plots/Cluster_Transcriptomes_Combined_1.csv'.")


# ************** FIND & SAVE DEGs FOR ALL CLUSTERS AT RESOLUTION 1 (CSV ONLY) **************

# ✅ Ensure RNA is the active assay
DefaultAssay(data.merge) <- "RNA"

# ✅ Ensure all data layers are joined before running DE analysis
data.merge <- JoinLayers(data.merge)

# ✅ Ensure clustering at resolution 1
Idents(data.merge) <- "RNA_snn_res.1"

# ✅ Find DEGs for all clusters (PM10 & Air combined)
all_DEGs_combined <- FindAllMarkers(
  object = data.merge,
  assay = "RNA",
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# ✅ Check if DEGs were found
if (nrow(all_DEGs_combined) == 0) {
  stop("❌ Error: No differentially expressed genes (DEGs) were identified. Check clustering and input data.")
}

# ✅ Filter for significant DEGs (p_val_adj < 0.05)
all_DEGs_combined_filtered <- all_DEGs_combined %>%
  filter(p_val_adj < 0.05)

# ✅ Define the directory and ensure it exists
dir.create("QC_plots", showWarnings = FALSE, recursive = TRUE)

# ✅ Define file path for saving DEGs as CSV
deg_csv_file <- "QC_plots/DEGs_All_Clusters_Res_1.csv"

# ✅ Save the DEGs dataframe to a CSV file
write.csv(all_DEGs_combined_filtered, file = deg_csv_file, row.names = FALSE)

# ✅ Confirm the save
print(paste("✅ DEGs for all clusters at resolution 1 saved successfully in:", deg_csv_file))

# Load the final processed dataset
data.merge <- readRDS("PM10_Air_merged_final.rds")
print("Final processed dataset loaded: PM10_Air_merged_final.rds")


# ************** GENERATE HEATMAP & SAVE TOP 10 DEGs FOR EACH CLUSTER (CSV + PLOT) **************
# ✅ Load saved DEGs
all_DEGs_combined_filtered <- read.csv("QC_plots/DEGs_All_Clusters_Res_1.csv")

# ✅ Extract top 10 DEGs per cluster
library(dplyr)
top10_markers <- all_DEGs_combined_filtered %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

# ✅ Save top 10 DEGs to CSV
write.csv(top10_markers, file = "QC_plots/Top10_DEGs_Per_Cluster.csv", row.names = FALSE)

# ************** HEATMAP OF TOP 10 DEGs FOR EACH CLUSTER (DEFAULT + RESHUFFLED ORDER) **************

library(Seurat)
library(dplyr)
library(ggplot2)

# ✅ Load DEGs
all_DEGs_combined_filtered <- read.csv("QC_plots/DEGs_All_Clusters_Res_1.csv")

# ✅ Extract top 10 DEGs per cluster
top10_markers <- all_DEGs_combined_filtered %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

# ✅ Get unique top gene names
top_genes <- unique(top10_markers$gene)

# ✅ Filter top genes to those present in the scaled data layer (Seurat v5)
scaled_data_genes <- rownames(LayerData(data.merge, layer = "scale.data", assay = "RNA"))
valid_genes <- top_genes[top_genes %in% scaled_data_genes]

# ✅ Restore cluster 15 (or any missing ones) into factor levels
Idents(data.merge) <- "RNA_snn_res.1"
data.merge$RNA_snn_res.1 <- factor(data.merge$RNA_snn_res.1, levels = as.character(0:15))
Idents(data.merge) <- data.merge$RNA_snn_res.1

# ✅ Default order heatmap
png("QC_plots/Top10_DEGs_Heatmap_DefaultOrder.png", width = 3000, height = 2500, res = 200)
print(
  DoHeatmap(
    object = data.merge,
    features = valid_genes,
    slot = "scale.data",
    assay = "RNA",
    label = TRUE
  ) +
    scale_fill_gradientn(colors = c("blue", "white", "red")) +
    theme(
      axis.text.x = element_text(size = 6),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16)
    )
)
dev.off()
print("✅ Default cluster order heatmap saved as Top10_DEGs_Heatmap_DefaultOrder.png")

# ✅ Reshuffled cluster order heatmap
desired_order <- c("1", "8", "9", "11", "13", "14", "0", "2", "3", "4", "5", "6", "7", "10", "12", "15")
data.merge$seurat_clusters <- factor(Idents(data.merge), levels = desired_order)
Idents(data.merge) <- data.merge$seurat_clusters

png("QC_plots/Top10_DEGs_Heatmap_Reshuffled.png", width = 3000, height = 2500, res = 200)
print(
  DoHeatmap(
    object = data.merge,
    features = valid_genes,
    slot = "scale.data",
    assay = "RNA",
    label = TRUE
  ) +
    scale_fill_gradientn(colors = c("blue", "white", "red")) +
    theme(
      axis.text.x = element_text(size = 6),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16)
    )
)
dev.off()
print("✅ Reshuffled cluster order heatmap saved as Top10_DEGs_Heatmap_Reshuffled.png")

# ************** GENERATE HEATMAP & SAVE TOP 15 DEGs FOR EACH CLUSTER (CSV + PLOT) **************
# Load saved DEGs
all_DEGs_combined_filtered <- read.csv("QC_plots/DEGs_All_Clusters_Res_1.csv")

# Extract top 15 DEGs per cluster
library(dplyr)
top15_markers <- all_DEGs_combined_filtered %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 15) %>%
  ungroup()

# Save top 15 DEGs to CSV
write.csv(top15_markers, file = "QC_plots/Top15_DEGs_Per_Cluster.csv", row.names = FALSE)

# Load DEGs
all_DEGs_combined_filtered <- read.csv("QC_plots/DEGs_All_Clusters_Res_1.csv")

# Extract top 15 DEGs per cluster
top15_markers <- all_DEGs_combined_filtered %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 15) %>%
  ungroup()

# Get unique top gene names
top_genes <- unique(top15_markers$gene)

# Filter top genes to those present in the scaled data layer (Seurat v5)
scaled_data_genes <- rownames(LayerData(data.merge, layer = "scale.data", assay = "RNA"))
valid_genes <- top_genes[top_genes %in% scaled_data_genes]

# Restore all cluster levels 0 to 15
Idents(data.merge) <- "RNA_snn_res.1"
data.merge$RNA_snn_res.1 <- factor(data.merge$RNA_snn_res.1, levels = as.character(0:15))
Idents(data.merge) <- data.merge$RNA_snn_res.1

# Default order heatmap
png("QC_plots/Top15_DEGs_Heatmap_DefaultOrder.png", width = 3000, height = 2500, res = 200)
print(
  DoHeatmap(
    object = data.merge,
    features = valid_genes,
    slot = "scale.data",
    assay = "RNA",
    label = TRUE
  ) +
    scale_fill_gradientn(colors = c("blue", "white", "red")) +
    theme(
      axis.text.x = element_text(size = 6),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16)
    )
)
dev.off()
print("✅ Top 15 DEGs heatmap saved in default cluster order")

# Reshuffled cluster order heatmap
desired_order <- c("1", "8", "9", "11", "13", "14", "0", "2", "3", "4", "5", "6", "7", "10", "12", "15")
data.merge$seurat_clusters <- factor(Idents(data.merge), levels = desired_order)
Idents(data.merge) <- data.merge$seurat_clusters

png("QC_plots/Top15_DEGs_Heatmap_Reshuffled.png", width = 3000, height = 2500, res = 200)
print(
  DoHeatmap(
    object = data.merge,
    features = valid_genes,
    slot = "scale.data",
    assay = "RNA",
    label = TRUE
  ) +
    scale_fill_gradientn(colors = c("blue", "white", "red")) +
    theme(
      axis.text.x = element_text(size = 6),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16)
    )
)
dev.off()
print("✅ Top 15 DEGs heatmap saved in reshuffled cluster order")


# ******************* Percentage of Mki67+ Cells in Each Category for PM10 & Air *******************

# ✅ Load required libraries
library(Seurat)
library(dplyr)

# ✅ Load the processed dataset
data.merge <- readRDS("PM10_Air_merged_final.rds")
print("✅ Loaded dataset from saved file: PM10_Air_merged_final.rds")

# ✅ Ensure RNA is the active assay
DefaultAssay(data.merge) <- "RNA"

# ✅ Define the Mki67 marker
marker_gene <- "Mki67"

# ✅ Fetch expression values for Mki67
ki67_expression <- FetchData(data.merge, vars = marker_gene, layer = "data")

# ✅ Check if any expression values exist
if (nrow(ki67_expression) == 0) {
  stop(" Error: No Mki67 expression data found. Check if the marker exists in the dataset.")
}

# ✅ Remove NA values
ki67_expression <- ki67_expression[!is.na(ki67_expression), , drop = FALSE]

# ✅ Identify positive cells (cells with expression > 0)
data.merge$Mki67_positive <- ifelse(ki67_expression[, 1] > 0, "Positive", "Negative")

# ✅ Compute total cells and Mki67+ cells (Overall)
total_cells <- nrow(ki67_expression)
positive_cells <- sum(ki67_expression[, 1] > 0)

# ✅ Avoid division by zero
if (total_cells > 0) {
  positive_percentage <- round((positive_cells / total_cells) * 100, 2)
} else {
  positive_percentage <- 0
}

# ✅ Store overall results in a summary dataframe
ki67_summary <- data.frame(
  Category = "All Cells",
  Total_Cells = total_cells,
  Mki67_Positive_Cells = positive_cells,
  Percentage_Positive = positive_percentage
)

# ✅ Compute percentage by Sample (PM10 and Air)
sample_summary <- data.merge@meta.data %>%
  group_by(orig.ident) %>%
  summarise(
    Total_Cells = n(),
    Mki67_Positive_Cells = sum(Mki67_positive == "Positive"),
    Percentage_Positive = round((Mki67_Positive_Cells / Total_Cells) * 100, 2)
  ) %>%
  mutate(Category = paste("Sample:", orig.ident))

ki67_summary <- bind_rows(ki67_summary, sample_summary)

#  Compute percentage by Cluster for PM10 and Air separately
cluster_summary <- data.merge@meta.data %>%
  group_by(orig.ident, seurat_clusters) %>%
  summarise(
    Total_Cells = n(),
    Mki67_Positive_Cells = sum(Mki67_positive == "Positive"),
    Percentage_Positive = round((Mki67_Positive_Cells / Total_Cells) * 100, 2)
  ) %>%
  mutate(Category = paste("Cluster:", seurat_clusters, "- Sample:", orig.ident))

ki67_summary <- bind_rows(ki67_summary, cluster_summary)

#  Define directory and ensure it exists
dir.create("QC_plots", showWarnings = FALSE, recursive = TRUE)

#  Save results as a single CSV
ki67_csv_file <- "QC_plots/Mki67_Positive_Cells_Summary_PM10_Air.csv"
write.csv(ki67_summary, file = ki67_csv_file, row.names = FALSE)

#  Print confirmation message
if (file.exists(ki67_csv_file)) {
  print(paste("Mki67+ cell summary for PM10 & Air saved successfully in:", ki67_csv_file))
} else {
  print("Error: Mki67+ cell summary file was not created. Check directory permissions or file path.")
}

# ******************* UMAP Overlay of Mki67+ Cells for PM10 and Air (Resolution 1) *******************

# ✅ Load required libraries
library(Seurat)
library(ggplot2)

# ✅ Define Mki67-positive cells
mki67_positive_cells <- WhichCells(data.merge, expression = Mki67 > 0)

# ✅ Create output directory if not exists
dir.create("QC_plots/Mki67_UMAP_Overlay", showWarnings = FALSE, recursive = TRUE)

# ✅ Loop through samples (PM10 and Air)
for (sample in c("PM10", "Air")) {
  
  # Cells from this sample
  sample_cells <- WhichCells(data.merge, expression = orig.ident == sample)
  
  # Mki67+ cells in this sample
  sample_mki67_positive <- intersect(sample_cells, mki67_positive_cells)
  
  if (length(sample_mki67_positive) > 0) {
    png(filename = paste0("QC_plots/Mki67_UMAP_Overlay/UMAP_", sample, "_Mki67_Positive.png"), width = 600, height = 600)
    
    print(
      DimPlot(
        data.merge,
        reduction = "umap",
        cells.highlight = sample_mki67_positive,
        cols.highlight = "red",
        cols = "grey",
        pt.size = 1.8,
        sizes.highlight = 1.8
      ) +
        ggtitle(paste("Mki67+ Cells in", sample)) +
        labs(x = "UMAP 1", y = "UMAP 2") +
        theme_classic() +
        theme(
          panel.grid = element_blank(),
          legend.position = "none",
          axis.text = element_text(size = 20, face = "bold"),
          axis.title = element_text(size = 20, face = "bold"),
          axis.line = element_line(size = 2.5),
          axis.ticks = element_line(size = 2.5),
          axis.ticks.length = unit(7, "pt"),
          plot.title = element_text(size = 24, face = "bold", hjust = 0.5)
        )
    )
    
    dev.off()
    print(paste("✅ UMAP Mki67 overlay saved for:", sample))
  } else {
    print(paste("⚠️ No Mki67+ cells found in:", sample, "- skipping UMAP plot"))
  }
}

# **********************************************************************
# Reclustering Cluster 15 from Resolution 1 in PM10_Air_merged_final.rds
# **********************************************************************

library(Seurat)
library(ggplot2)

# Load final merged dataset
data.merge <- readRDS("PM10_Air_merged_final.rds")

# Set identity to resolution 1 and label it for clarity
Idents(data.merge) <- "RNA_snn_res.1"
data.merge$cluster_res1 <- Idents(data.merge)

# Subset cluster 15
cluster15 <- subset(data.merge, idents = "15")

# Normalize, find variable features, and scale
set.seed(1234)
cluster15 <- NormalizeData(cluster15)

set.seed(1234)
cluster15 <- FindVariableFeatures(cluster15, selection.method = "vst", nfeatures = 2000)

set.seed(1234)
cluster15 <- ScaleData(cluster15)

# Run PCA, neighbors, and UMAP
set.seed(1234)
cluster15 <- RunPCA(cluster15)

set.seed(1234)
cluster15 <- FindNeighbors(cluster15, dims = 1:20)

set.seed(1234)
cluster15 <- RunUMAP(cluster15, dims = 1:20)

# Create folder for output
dir.create("./QC_plots/reclustering_cluster15/multi_res", showWarnings = FALSE, recursive = TRUE)

# Try multiple resolutions
resolutions <- c(0.1, 0.5, 0.6, 0.8, 1.0)

cat("----- Number of clusters per resolution (cluster 15) -----\n")

for (res in resolutions) {
  set.seed(1234)
  cluster15 <- FindClusters(cluster15, resolution = res)
  
  group_col <- paste0("RNA_snn_res.", res)
  n_clusters <- length(unique(cluster15[[group_col]]))
  cat("Resolution", res, "→", n_clusters, "clusters\n")
  
  # Save UMAP plot
  png(paste0("./QC_plots/reclustering_cluster15/multi_res/UMAP_cluster15_res_", res, ".png"), width = 800, height = 800)
  print(
    DimPlot(cluster15, group.by = group_col, reduction = "umap", label = TRUE, pt.size = 1.8) +
      ggtitle(paste("Cluster 15 Reclustering - Resolution", res)) +
      labs(x = "UMAP 1", y = "UMAP 2") +
      theme(
        panel.grid = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 18, face = "bold"),
        axis.line = element_line(size = 2),
        axis.ticks = element_line(size = 2),
        axis.ticks.length = unit(5, "pt"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
      )
  )
  dev.off()
}

print("Reclustering of cluster 15 complete.")

# Save reclustered cluster 15 object
saveRDS(cluster15, file = "./QC_plots/reclustering_cluster15/cluster15_reclustered.rds")

# -------------------------------------------------------------
# Save number and percentage of cells in resolution 1 clusters
# -------------------------------------------------------------

# Set identity to resolution 1
Idents(cluster15) <- "RNA_snn_res.1"

# Tabulate cluster counts
res1_counts <- table(Idents(cluster15))
res1_df <- as.data.frame(res1_counts)
colnames(res1_df) <- c("Cluster", "Cell_Count")

# Calculate percentages
res1_df$Percentage <- round(100 * res1_df$Cell_Count / sum(res1_df$Cell_Count), 2)

# Save to CSV
write.csv(res1_df, file = "./QC_plots/reclustering_cluster15/cluster15_res1_cell_counts.csv", row.names = FALSE)

print("✅ Cell count and percentage per cluster (res.1) saved to CSV.")



# **********************************************************************
# Run SingleR to Annotate Reclustering of Cluster 15
# **********************************************************************

# Install/load if needed
if (!require("SingleR")) BiocManager::install("SingleR")
if (!require("celldex")) BiocManager::install("celldex")
library(SingleR)
library(celldex)

# Load mouse reference
ref <- celldex::MouseRNAseqData()

# Join layers (required for Seurat v5)
cluster15 <- JoinLayers(cluster15)

# Convert to SingleCellExperiment
cluster15_sce <- as.SingleCellExperiment(cluster15)

# Run SingleR
singleR_results <- SingleR(test = cluster15_sce, ref = ref, labels = ref$label.fine)

# Add annotations to Seurat metadata
cluster15$SingleR_label <- singleR_results$labels

# Save Annotated UMAP Plot (by SingleR labels)
png("./QC_plots/reclustering_cluster15/UMAP_cluster15_SingleR_labels.png", width = 800, height = 800)
print(
  DimPlot(cluster15, group.by = "SingleR_label", pt.size = 1.8) +
    ggtitle("SingleR Annotation - Reclustering of Cluster 15") +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme(
      panel.grid = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 16, face = "bold"),
      axis.title = element_text(size = 18, face = "bold"),
      axis.line = element_line(size = 2),
      axis.ticks = element_line(size = 2),
      axis.ticks.length = unit(5, "pt"),
      plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
    )
)
dev.off()

# Save Reclustering Object and Annotation Table
saveRDS(cluster15, file = "./QC_plots/reclustering_cluster15/cluster15_reclustered.rds")
write.csv(singleR_results, file = "./QC_plots/reclustering_cluster15/SingleR_annotations_cluster15.csv", row.names = TRUE)

print(" Reclustering + SingleR annotation complete for Cluster 15!")


# **************Number and Percentage of Cells in SIngle R*********************

# Load required libraries
library(Seurat)
library(dplyr)
library(openxlsx)  # For writing Excel files

# Load annotated object
cluster15 <- readRDS("./QC_plots/reclustering_cluster15/cluster15_reclustered.rds")

# Get SingleR label column
label_vector <- cluster15$SingleR_label

# Create summary: count + percentage
label_summary <- as.data.frame(table(label_vector))
colnames(label_summary) <- c("Cell_Type", "Cell_Count")
label_summary$Percentage <- round(100 * label_summary$Cell_Count / sum(label_summary$Cell_Count), 2)

# Save to Excel
write.xlsx(label_summary, file = "./QC_plots/reclustering_cluster15/SingleR_celltype_summary.xlsx", row.names = FALSE)

print("✅ Excel file with SingleR cell type counts and percentages saved.")
