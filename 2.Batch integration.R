############################################################
## Batch integration comparison: No integration vs Harmony vs fastMNN
## Outputs: iLISI/cLISI scores and summary table
############################################################

rm(list = ls())
gc()
options(stringsAsFactors = FALSE)

library(Seurat)
library(SeuratObject)
library(tidyverse)
library(SeuratWrappers)
library(lisi)

############################################################
## 1. Load data
############################################################

setwd("/datadisk1/person/LZY/Gender_New/")

load("GCMat.RData")
load("BarcodeSamplesCelltypeTab.RData")

meta <- BarcodeSamplesCelltypeTab
stopifnot(all(colnames(GCMat) %in% rownames(meta)))
meta <- meta[colnames(GCMat), , drop = FALSE]

############################################################
## 2. Common preprocessing function
############################################################

preprocess_seurat <- function(count_mat, meta_df, npcs = 50) {
  obj <- CreateSeuratObject(counts = count_mat, meta.data = meta_df)
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  obj <- FindVariableFeatures(
    obj,
    selection.method = "mean.var.plot",
    mean.cutoff = c(0.1, Inf),
    dispersion.cutoff = c(0.5, Inf)
  )
  obj <- ScaleData(obj, features = VariableFeatures(obj))
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = npcs, verbose = FALSE)
  return(obj)
}

calculate_lisi <- function(obj, reduction_name, method_name) {
  emb <- Embeddings(obj, reduction = reduction_name)
  md <- obj@meta.data
  md$Samples <- as.character(md$Samples)
  md$Celltype <- as.character(md$Celltype)
  
  ilisi <- compute_lisi(X = emb, meta_data = md, label_colnames = "Samples")
  clisi <- compute_lisi(X = emb, meta_data = md, label_colnames = "Celltype")
  
  res <- data.frame(
    method = method_name,
    cell = rownames(md),
    iLISI = ilisi$Samples,
    cLISI = clisi$Celltype
  )
  return(res)
}

############################################################
## 3. No integration
############################################################

obj_no <- preprocess_seurat(GCMat, meta, npcs = 50)
lisi_no <- calculate_lisi(obj_no, reduction_name = "pca", method_name = "No_integration")

############################################################
## 4. Harmony integration
############################################################

obj_harmony <- obj_no
obj_harmony[["RNA"]] <- split(obj_harmony[["RNA"]], f = obj_harmony$Samples)

obj_harmony <- IntegrateLayers(
  object = obj_harmony,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  dims = 1:20,
  verbose = FALSE
)

lisi_harmony <- calculate_lisi(obj_harmony, reduction_name = "harmony", method_name = "Harmony")

############################################################
## 5. fastMNN integration
############################################################

sample_ids <- unique(meta$Samples)
obj_list <- lapply(sample_ids, function(sid) {
  cells <- rownames(meta)[meta$Samples == sid]
  obj <- CreateSeuratObject(counts = GCMat[, cells, drop = FALSE])
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  obj <- ScaleData(obj)
  return(obj)
})
names(obj_list) <- sample_ids

obj_mnn <- RunFastMNN(object.list = obj_list)
obj_mnn@meta.data$Samples <- meta[colnames(obj_mnn), "Samples"]
obj_mnn@meta.data$Celltype <- meta[colnames(obj_mnn), "Celltype"]

lisi_mnn <- calculate_lisi(obj_mnn, reduction_name = "mnn", method_name = "fastMNN")

############################################################
## 6. Summarize and export LISI results
############################################################

lisi_all <- bind_rows(lisi_no, lisi_harmony, lisi_mnn)

lisi_summary <- lisi_all %>%
  group_by(method) %>%
  summarise(
    mean_iLISI = mean(iLISI, na.rm = TRUE),
    median_iLISI = median(iLISI, na.rm = TRUE),
    mean_cLISI = mean(cLISI, na.rm = TRUE),
    median_cLISI = median(cLISI, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(lisi_all, "Batch_integration_LISI_cell_level.csv", row.names = FALSE)
write.csv(lisi_summary, "Batch_integration_LISI_summary.csv", row.names = FALSE)

############################################################
## 7. Simple visualization
############################################################

p_ilisi <- ggplot(lisi_all, aes(x = method, y = iLISI)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_classic() +
  labs(x = NULL, y = "iLISI", title = "Batch mixing")

p_clisi <- ggplot(lisi_all, aes(x = method, y = cLISI)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_classic() +
  labs(x = NULL, y = "cLISI", title = "Cell-type separation")

pdf("Batch_integration_LISI_comparison.pdf", width = 8, height = 4)
print(p_ilisi + p_clisi)
dev.off()

############################################################
## 8. Save integrated objects if needed
############################################################

saveRDS(obj_no, "No_integration_seurat.rds")
saveRDS(obj_harmony, "Harmony_integrated_seurat.rds")
saveRDS(obj_mnn, "fastMNN_integrated_seurat.rds")

message("Done: batch integration comparison completed.")
