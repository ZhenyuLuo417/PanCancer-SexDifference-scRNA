### =========================
### 1. inferCNV Analysis
### =========================

library(Seurat)
library(infercnv)
library(tidyverse)
library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(future)
library(zoo)
library(GeneNMF)
library(ComplexHeatmap)
library(clusterProfiler)
library(msigdbr)
library(fgsea)

# Loop through epithelial Seurat objects with matched reference cells
for (i in 1:length(scRNAlist)) {
  
  # Merge tumor epithelial cells with reference (immune/stromal)
  scCNV <- merge(scRNAlist[[i]], sce.refer)
  
  # Prepare raw count matrix
  rcm <- scCNV@assays$RNA@counts
  
  # Create cell annotation
  af <- FetchData(scCNV, c("infercnv_celltype", "cell_id")) %>%
    mutate(cell_id = str_replace_all(cell_id, ":", "_")) %>%
    select(cell_id, infercnv_celltype) %>%
    as_tibble()
  
  # Gene positional file (assumed pre-downloaded)
  gof <- read_table("gencode_v21_gen_pos.complete.txt", col_names = c("gene", "chr", "start", "end")) %>%
    separate(gene, into = 'gene', sep = '\\|') %>%
    distinct(gene, .keep_all = TRUE)

  # Set reference groups
  reference <- c("Immune cell", "Stromal cell")
  
  # Run inferCNV
  plan("multisession", workers = 8)
  cnv_obj <- CreateInfercnvObject(
    raw_counts_matrix = rcm,
    annotations_file = af,
    gene_order_file = gof,
    ref_group_names = reference
  )
  
  cnv_obj <- infercnv::run(
    cnv_obj,
    cutoff = 0.1,
    cluster_by_groups = TRUE,
    denoise = TRUE,
    HMM = FALSE,
    num_threads = 16
  )
}

### =========================
### 2. Identify Malignant Cells via CNV Score + K-means
### =========================

for (i in 1:length(scRNAlist)) {
  cnv_obj <- readRDS(paste0("cnv_obj_", i, ".rds"))
  expr <- as.matrix(cnv_obj@expr.data)
  
  # K-means clustering
  set.seed(123)
  kmeans_res <- kmeans(t(expr), 8)
  cluster_df <- data.frame(CB = colnames(expr), kmeans = kmeans_res$cluster)
  
  # Compute CNV score
  expr2 <- (expr - 1)^2
  CNV_score <- rowMeans(expr2)
}

### =========================
### 3. GeneNMF Meta-program Analysis
### =========================

scRNAsub <- qread("Epithelial_subcluster/Malignant_Epi.qs")
seu.list <- SplitObject(scRNAsub, split.by = "Group")

# Run NMF across multiple groups
geneNMF.programs <- multiNMF(seu.list, k = 4:10, min.exp = 0.05, nfeatures = 2000)

# Extract metaprograms
geneNMF.meta <- getMetaPrograms(geneNMF.programs, nMP = 9, max.genes = 200)

# Extract genes for enrichment
MP_genes <- unlist(geneNMF.meta$metaprograms.genes)
MP_annot <- data.frame(gene = MP_genes, MP = rep(names(geneNMF.meta$metaprograms.genes), lengths(geneNMF.meta$metaprograms.genes)))

# GO enrichment
gene_entrez <- bitr(MP_annot$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
data <- merge(gene_entrez, MP_annot, by.x = 'SYMBOL', by.y = 'gene')

data_GO <- compareCluster(
  ENTREZID ~ MP,
  data = data,
  fun = "enrichGO",
  OrgDb = "org.Hs.eg.db",
  ont = "BP",
  pvalueCutoff = 0.05
)

dotplot(data_GO, showCategory = 5)

