### Step 1: Load required libraries
library(NMF)
library(ComplexHeatmap)
library(reshape2)
library(tidyverse)
library(dplyr)
library(readxl)

### Step 2: Read and prepare metadata
metadata <- read.table("level_subset_all_cells_metadata.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
metadata <- subset(metadata, Celltype != "Epithelium")

### Step 3: Load subclustered single-cell objects
scRNAsub_list <- list(
  TNK    = qread("T_NK.subset.celltype.scRNAsub.qs"),
  Mye    = qread("Myeloid.subset.celltype.scRNAsub.qs"),
  B      = qread("B.subset.celltype.scRNAsub.qs"),
  Fibro  = qread("Fibro.subset.celltype.scRNAsub.qs"),
  Endo   = qread("Endo.subset.celltype.scRNAsub.qs")
)

### Step 4: Extract cell type annotations
map_list <- lapply(scRNAsub_list, function(obj) data.frame(cell = colnames(obj), type = obj$celltype))
map_df <- do.call(rbind, map_list) %>% distinct(cell, .keep_all = TRUE)
metadata$celltype <- map_df$type[match(rownames(metadata), map_df$cell)]

### Step 5: Calculate cell type frequencies per sample
df <- table(metadata$Sample, metadata$celltype)
ratio <- as.data.frame(df / rowSums(df))
colnames(ratio) <- c("Sample", "celltype", "Freq")

### Step 6: Merge sample info
sample.info <- metadata[, c("Group", "Project", "Gender", "Sample", "Age", "Stage")] %>% 
  distinct(Sample, .keep_all = TRUE)

ratio_cast <- dcast(ratio, Sample ~ celltype, value.var = "Freq")
rownames(ratio_cast) <- ratio_cast$Sample
ratio_cast <- ratio_cast[,-1]
ratio_cast[is.na(ratio_cast)] <- 0

### Step 7: Normalize cell type abundance
data_scaled <- apply(ratio_cast, 2, function(x) (x - min(x)) / (max(x) - min(x))) %>% t()

### Step 8: NMF to determine optimal rank
ranks <- 2:10
estim_nmf <- nmf(data_scaled, ranks, nrun = 100, method = "lee")

### Step 9: Run NMF with optimal rank (e.g., rank = 4)
set.seed(2025516)
nmf_result <- nmf(data_scaled, rank = 4, nrun = 200, method = "lee")

### Step 10: Extract features for each module
index <- extractFeatures(nmf_result, "max")
sig_genes <- unlist(index)
selected_matrix <- data_scaled[sig_genes, , drop = FALSE] %>% na.omit()

### Step 11: Assign modules to samples
group_assign <- predict(nmf_result)
group_assign <- factor(group_assign, levels = c("1", "2", "3"，"4"))

### Step 12: Prepare data for downstream plotting or statistical analysis
z_score_matrix <- scale(ratio_cast)/4 %>% t()
plot_matrix <- z_score_matrix[sig_genes, , drop = FALSE] %>% na.omit()

sample_metadata <- as.data.frame(t(selected_matrix))
sample_metadata$Sample <- rownames(sample_metadata)
sample_metadata$Group <- group_assign
sample_metadata <- merge(sample_metadata, sample.info, by = "Sample", all.x = TRUE)

### Step 13: Assign gene modules
gene_group <- sapply(rownames(selected_matrix), function(gene) {
  if (gene %in% rownames(data_scaled)[index[[1]]]) return("module1")
  if (gene %in% rownames(data_scaled)[index[[2]]]) return("module2")
  if (gene %in% rownames(data_scaled)[index[[3]]]) return("module3")
  if (gene %in% rownames(data_scaled)[index[[4]]]) return("module4")
})

