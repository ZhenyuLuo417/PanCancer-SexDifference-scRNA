library(Seurat)
library(ggplot2)
library(harmony)
library(dplyr)

# -------- 1. Basic QC --------
basic_qc <- function(seurat_obj, min_genes=200, max_genes=5000, min_counts=300, max_counts=20000, pct_mt=15, output_dir="qc") {
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  seurat_obj[["percent.rp"]] <- PercentageFeatureSet(seurat_obj, pattern = "^RP[SL]")
  seurat_obj[["percent.hb"]] <- PercentageFeatureSet(seurat_obj, pattern = "^HB[^P]")

  if (!dir.exists(output_dir)) dir.create(output_dir)

  VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rp", "percent.hb"), ncol = 3) +
    ggsave(filename = file.path(output_dir, "violin_before_qc.pdf"))
  FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
    ggsave(filename = file.path(output_dir, "scatter_counts_vs_genes.pdf"))

  seurat_obj <- subset(seurat_obj,
                       subset = nFeature_RNA > min_genes & nFeature_RNA < max_genes &
                                nCount_RNA > min_counts & nCount_RNA < max_counts &
                                percent.mt < pct_mt & percent.rp > 3 & percent.hb < 1)

  seurat_obj <- seurat_obj[rowSums(seurat_obj@assays$RNA@counts > 0) >= 3, ]

  VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rp", "percent.hb"), ncol = 3) +
    ggsave(filename = file.path(output_dir, "violin_after_qc.pdf"))

  return(seurat_obj)
}

# -------- 2. Merge Datasets --------
merge_datasets <- function(file_list) {
  seurat_list <- lapply(names(file_list), function(name) {
    obj <- ReadH5AD(file_list[[name]])
    obj$orig.ident <- name
    CreateSeuratObject(counts = obj@assays$RNA@counts)
  })
  merged <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(file_list))
  return(merged)
}

# -------- 3. Run Harmony Integration --------
run_harmony <- function(seurat_obj, batch_key = "sample", resolutions = c(0.01, 0.1, 0.2, 0.5, 0.8, 1.0), output_dir = "harmony") {
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj, vars.to.regress = "percent.mt")
  seurat_obj <- RunPCA(seurat_obj, npcs = 30)

  seurat_obj <- RunHarmony(seurat_obj, group.by.vars = batch_key, assay.use = "RNA", reduction = "pca")
  seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:20)
  seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:20)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  for (res in resolutions) {
    seurat_obj <- FindClusters(seurat_obj, resolution = res)
    umap_plot <- DimPlot(seurat_obj, group.by = paste0("RNA_snn_res.", res), reduction = "umap")
    if (res <= 0.2) {
      ggsave(file.path(output_dir, paste0("resolution_low_", res, ".pdf")), umap_plot)
    } else {
      ggsave(file.path(output_dir, paste0("resolution_high_", res, ".pdf")), umap_plot)
    }
  }

  return(seurat_obj)
}

# ----------- 3. Marker Gene Detection and DotPlot -----------
marker_plot <- function(seurat_obj, res = 0.5, output_dir = "harmony") {
  cluster_col <- paste0("RNA_snn_res.", res)
  seurat_obj <- RenameIdents(seurat_obj, seurat_obj[[cluster_col]][,1])
  markers <- FindAllMarkers(seurat_obj, group.by = cluster_col, only.pos = TRUE)
  write.csv(markers, file = file.path(output_dir, paste0("markers_res_", res, ".csv")), row.names = FALSE)

  cgs <- list(
    Epi = c("CA9", "EPCAM", "SLC17A3", "KRT8", "KRT19"),
    Myeloid = c("CSF1R", "CD68", "CD163", "LYZ", "AIF1", "MS4A6A", "TPSAB1"),
    T_cell = c("CD3D", "CD3E", "CD3G", "CD2"),
    B_cell = c("CD19", "MZB1", "MS4A1", "CD79A", "CD79B"),
    NK_cell = c("NCAM1", "FCGR3A", "KLRB1", "NCR1"),
    Proliferation = c("MKI67", "CDK1", "STMN1"),
    Fibro = c("COL1A2", "COL3A1", "ACTA2", "DCN"),
    Endo = c("VWF", "FLT1", "RAMP2", "PECAM1", "CLDN5"),
    Mast_cells = c("KIT", "MS4A2", "GATA2"),
    RBCs = c("HBA1", "HBB", "HBD")
  )

  dot <- DotPlot(seurat_obj, features = unique(unlist(cgs)), group.by = cluster_col) + RotatedAxis()
  ggsave(file.path(output_dir, "dotplot_major_clusters.pdf"), dot)

  return(markers)
}

# ----------- 4. Subcluster Identification for Major Cell Types -----------


library(Seurat)
library(qs)
library(magrittr)
library(harmony)

# Define major cell types and their corresponding input/output paths
cell_types <- c("Epithelium", "T_cells", "Myeloid", "B_cells", "Fibroblast", "Endothelium")
input_paths <- paste0("/datadisk1/person/NICK/panCancer/", cell_types, ".qs")
output_paths <- paste0("Preprocess/", gsub("_cells|blast", "", cell_types), "_subcluster/", 
                       gsub("_cells|blast", "", cell_types), ".FindClusters.scRNAsub.qs")

# Define the tumor types (for factor ordering)
group_levels <- c("THCA","HNSC","LUAD","STAD","LIHC","PDAC","CRC","KIRC")

# Main processing loop
for (i in seq_along(cell_types)) {
  message("Processing: ", cell_types[i])
  
  # Load single-cell subset
  scRNAsub <- qread(input_paths[i], nthreads = 4)
  
  # Set group levels for consistency
  scRNAsub$Group <- factor(scRNAsub$Group, levels = group_levels)
  
  # Normalize and identify highly variable genes
  scRNAsub %<>% NormalizeData(normalization.method = "LogNormalize") %>%
    FindVariableFeatures(selection.method = "vst")
  
  # Scale the data and regress out mitochondrial content
  scRNAsub <- ScaleData(scRNAsub, vars.to.regress = c("percent.mt"))
  
  # Perform PCA
  scRNAsub <- RunPCA(scRNAsub, features = VariableFeatures(object = scRNAsub))
  
  # Batch correction using Harmony
  scRNAsub <- RunHarmony(scRNAsub, group.by.vars = "Sample")
  
  # UMAP and graph construction based on Harmony embeddings
  scRNAsub <- RunUMAP(scRNAsub, reduction = "harmony", dims = 1:15)
  scRNAsub <- FindNeighbors(scRNAsub, reduction = "harmony", dims = 1:15)
  
  # Identify clusters at multiple resolutions
  scRNAsub <- FindClusters(scRNAsub, resolution = c(0.5, 0.8, 1.0))
  
  # Save processed object
  qsave(scRNAsub, file = output_paths[i])
}
