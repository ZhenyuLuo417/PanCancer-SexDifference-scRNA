# Load required libraries
library(Seurat)
library(GSVA)
library(clusterProfiler)
library(pheatmap)
library(org.Hs.eg.db)
library(stringr)
library(dplyr)
library(ggplot2)
library(limma)
library(AUCell)

#-------------------------------
# 1. GSVA Analysis - Immune Pathways
#-------------------------------
scRNAsub <- qread("your_path/scRNAsub.qs")

genesets <- read.gmt("your_path/PanCancer_Immune_Profiling.gmt")
genesets <- split(genesets$gene, genesets$term)

Idents(scRNAsub) <- "Gender"
expr <- AverageExpression(scRNAsub, assays = "RNA", slot = "data")[[1]]
expr <- expr[rowSums(expr) > 0, ]
gsva_res_gender <- gsva(as.matrix(expr), genesets, method = "gsva")

scRNAsub$Gender.Group <- factor(paste(scRNAsub$Gender, scRNAsub$Group, sep = "_"))
Idents(scRNAsub) <- "Gender.Group"
expr <- AverageExpression(scRNAsub, assays = "RNA", slot = "data")[[1]]
expr <- expr[rowSums(expr) > 0, ]
gsva_res_group <- gsva(as.matrix(expr), genesets, method = "gsva")

#-------------------------------
# 2. GO Enrichment + DEscore Analysis
#-------------------------------
markers <- read.table("your_path/markers.txt", header = TRUE, sep = "\t")
markers <- markers %>% filter(p_val_adj < 0.05)
markers$DE <- ifelse(markers$avg_log2FC > 0, "Female", "Male")

gene_group <- data.frame(gene = markers$gene, group = markers$cluster)
Gene_ID <- bitr(markers$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

merged_data <- merge(Gene_ID, gene_group, by.x = "SYMBOL", by.y = "gene")
go_result <- compareCluster(
  ENTREZID ~ group, data = merged_data, fun = "enrichGO", ont = "BP",
  OrgDb = org.Hs.eg.db, pvalueCutoff = 0.01, qvalueCutoff = 0.01
)
go_result <- setReadable(go_result, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
GO <- go_result@compareClusterResult

calculate_DE_score <- function(go_df, markers, celltypes) {
  go_all <- list()
  for (cell in celltypes) {
    subset_go <- GO[GO$Cluster == cell, ]
    gene_lists <- str_split(subset_go$geneID, "/")

    calc_stats <- lapply(seq_along(gene_lists), function(i) {
      genes <- gene_lists[[i]]
      up <- sum(genes %in% markers$gene[markers$cluster == cell & markers$DE == "Female"])
      down <- sum(genes %in% markers$gene[markers$cluster == cell & markers$DE == "Male"])
      all <- length(genes)
      data.frame(
        Description = subset_go$Description[i],
        Up = up, Down = down, Total = all,
        DE.score = (up - down) / (up + down + 1e-5),
        celltype = cell
      )
    })
    go_all[[cell]] <- do.call(rbind, calc_stats)
  }
  do.call(rbind, go_all)
}

celltypes <- unique(markers$cluster)
de_score_df <- calculate_DE_score(GO, markers, celltypes)

#-------------------------------
# 3. Metabolism Pathway Analysis (AUCell)
#-------------------------------
metabolism_set <- read.gmt("your_path/KEGG_metabolism_nc.gmt")
metabolism_set <- split(metabolism_set$gene, metabolism_set$term)
auc_score <- AUCell_run(scRNAsub@assays$RNA@counts, metabolism_set)@assays@data$AUC

compare_groups <- function(score_mat, meta_info, group_var, cell_var, contrast = "Female-Male") {
  res_list <- lapply(unique(meta_info[[cell_var]]), function(celltype) {
    group_data <- meta_info[meta_info[[cell_var]] == celltype, ]
    group <- setNames(group_data[[group_var]], rownames(group_data))

    design <- model.matrix(~0 + factor(group))
    colnames(design) <- levels(factor(group))
    contrast.mat <- makeContrasts(contrasts = contrast, levels = design)

    fit <- lmFit(score_mat[, names(group)], design)
    fit2 <- contrasts.fit(fit, contrast.mat)
    fit2 <- eBayes(fit2)
    top <- topTable(fit2, coef = 1, n = Inf, adjust.method = "bonferroni")
    top$Celltype <- celltype
    top$Pathway <- rownames(top)
    top
  })
  do.call(rbind, res_list)
}

DPs <- compare_groups(score, scRNAsub@meta.data, group_var = "Gender", cell_var = "celltype")

#-------------------------------
# 4. Celltype-Specific DE Analysis Between Sexes
#-------------------------------
scRNAsub$celltype_condition <- paste(scRNAsub$celltype, scRNAsub$Gender, sep = "_")
Idents(scRNAsub) <- "celltype_condition"

all_markers <- lapply(unique(scRNAsub$celltype), function(celltype) {
  res <- FindMarkers(
    scRNAsub, ident.1 = paste0(celltype, "_Female"),
    ident.2 = paste0(celltype, "_Male"), logfc.threshold = 0,
    test.use = "wilcox", min.pct = 0.1, only.pos = FALSE
  )
  res$gene <- rownames(res)
  res$cluster <- celltype
  res$condition <- ifelse(res$avg_log2FC > 0, paste0(celltype, "_Female"), paste0(celltype, "_Male"))
  res
})

final_markers <- do.call(rbind, all_markers)
#-------------------------------
# 5. Patient-Level Pseudobulk DE Analysis by Cell Type
#-------------------------------
# Purpose: patient/sample-level robustness analysis for sex-biased DE genes.
# Counts are aggregated by Sample x Celltype, and each sample is treated as a biological replicate.

library(qs)
library(edgeR)
library(limma)
library(tidyverse)

# ---- user settings ----
work_dir <- "/datadisk1/person/LZY/Gender_New/"
obj_file <- "Data/level.half.pancancer_major_celltype.qs"
out_file <- "/datadisk1/person/SHR/返修/Pseudobulk_limma_voom_results_withCI.csv"

sample_col <- "Sample"
gender_col <- "Gender"
celltype_col <- "Celltype"   # change to "celltype" if needed

setwd(work_dir)
sc_obj <- qread(obj_file)

# ---- build pseudobulk groups ----
meta <- sc_obj@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    pb_group = paste(.data[[sample_col]], .data[[celltype_col]], sep = "|")
  )

sc_obj$pb_group <- meta$pb_group[match(colnames(sc_obj), meta$cell)]

pb_counts <- AggregateExpression(
  sc_obj,
  group.by = "pb_group",
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)$RNA

pb_meta <- tibble(pb_group = colnames(pb_counts)) %>%
  tidyr::separate(pb_group, into = c("Sample", "Celltype"), sep = "\\|", remove = FALSE) %>%
  left_join(
    sc_obj@meta.data %>%
      dplyr::select(all_of(c(sample_col, gender_col))) %>%
      distinct() %>%
      rename(Sample = all_of(sample_col), Gender = all_of(gender_col)),
    by = "Sample"
  ) %>%
  filter(!is.na(Gender))

pb_counts <- pb_counts[, pb_meta$pb_group, drop = FALSE]
rownames(pb_meta) <- pb_meta$pb_group

# retain cell types with >=2 female and >=2 male samples
celltypes_keep <- pb_meta %>%
  count(Celltype, Gender) %>%
  tidyr::pivot_wider(names_from = Gender, values_from = n, values_fill = 0) %>%
  filter(Female >= 2, Male >= 2) %>%
  pull(Celltype)

# ---- run pseudobulk DE per cell type ----
run_pseudobulk_de <- function(ct) {
  idx <- pb_meta$Celltype == ct
  counts_ct <- pb_counts[, idx, drop = FALSE]
  meta_ct <- pb_meta[idx, , drop = FALSE]

  group <- factor(meta_ct$Gender, levels = c("Male", "Female"))
  keep <- rowSums(edgeR::cpm(counts_ct) > 1) >= ceiling(ncol(counts_ct) * 0.5)
  if (sum(keep) < 10) return(NULL)

  dge <- DGEList(counts = counts_ct[keep, , drop = FALSE], group = group)
  dge <- calcNormFactors(dge)

  design <- model.matrix(~ group)
  v <- voom(dge, design, plot = FALSE)
  fit <- lmFit(v, design)
  fit <- eBayes(fit)

  coef_name <- "groupFemale"
  res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  se <- fit$stdev.unscaled[, coef_name] * fit$sigma

  res %>%
    tibble::rownames_to_column("gene") %>%
    mutate(
      celltype = ct,
      log2FC = logFC,
      lfcSE = se[gene],
      CI_low = log2FC - 1.96 * lfcSE,
      CI_high = log2FC + 1.96 * lfcSE,
      direction = ifelse(log2FC > 0, paste0(ct, "_Female"), paste0(ct, "_Male")),
      n_Female = sum(group == "Female"),
      n_Male = sum(group == "Male")
    ) %>%
    dplyr::select(celltype, gene, log2FC, lfcSE, CI_low, CI_high,
                  AveExpr, t, P.Value, adj.P.Val, B, direction, n_Female, n_Male)
}

pseudobulk_results <- purrr::map_dfr(celltypes_keep, function(ct) {
  message("Running pseudobulk DE: ", ct)
  run_pseudobulk_de(ct)
})

write.csv(pseudobulk_results, out_file, row.names = FALSE, quote = FALSE)
message("Saved: ", out_file)
