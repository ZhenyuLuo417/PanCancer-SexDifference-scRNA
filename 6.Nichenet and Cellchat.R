# Load necessary libraries
library(nichenetr)
library(Seurat)
library(SeuratObject)
library(tidyverse)

# Load ligand-receptor network and related matrices
lr_network <- readRDS("Nichenet/nichent-human-network/lr_network_human_21122021.rds") %>% distinct(from, to)
ligand_target_matrix <- readRDS("Nichenet/nichent-human-network/ligand_target_matrix_nsga2r_final.rds")
weighted_networks <- readRDS("Nichenet/nichent-human-network/weighted_networks_nsga2r_final.rds")

# Load and filter scRNA-seq object
scRNAsub <- qread("Cellchat_CAF_TAM_scRNAsub.qs", nthreads = 4)
scRNAsub <- subset(scRNAsub, !celltype %in% c("Macro_FOLR2", "Macro_SPP1", "Macro_RPS27",
                                              "Macro_C1QC", "Macro_CXCL10", "Macro_HSPA6", "Mye_MKI67"))
Idents(scRNAsub) <- "celltype"

# Define sender and receiver cell types
receiver <- "Macro_FABP4"
sender <- c("myoCAF_CTHRC1", "iCAF_IDO1", "iCAF_IL6", "iCAF_FOSL1",
            "rCAF_OGN", "nCAF_NRG1", "rpCAF_RPL10", "CAF_MKI67")

# Identify receiver-specific expressed genes
scRNAsub$cell_cluster <- ifelse(scRNAsub$celltype == receiver, receiver, "other_cells")
DEG_receiver <- FindMarkers(scRNAsub, ident.1 = receiver, ident.2 = "other_cells", 
                            only.pos = TRUE, logfc.threshold = 0.2, group.by = "cell_cluster")
expressed_genes_receiver <- get_expressed_genes(receiver, scRNAsub, pct = 0.1)
expressed_genes_receiver <- intersect(expressed_genes_receiver, rownames(DEG_receiver))

# Identify sender expressed genes
expressed_genes_sender <- sender %>% unique() %>% lapply(get_expressed_genes, scRNAsub, 0.1) %>% unlist() %>% unique()

# Select potential ligands
expressed_ligands <- intersect(unique(lr_network$from), expressed_genes_sender)
expressed_receptors <- intersect(unique(lr_network$to), expressed_genes_receiver)
potential_ligands <- lr_network %>% 
  filter(from %in% expressed_ligands, to %in% expressed_receptors) %>% 
  pull(from) %>% unique()

# Define DEGs between conditions in receiver cell type
seurat_receiver <- subset(scRNAsub, idents = receiver)
DE_table <- FindMarkers(seurat_receiver, ident.1 = "Female", ident.2 = "Male", group.by = "Gender", min.pct = 0.1) %>%
  rownames_to_column("gene")
geneset_oi <- DE_table %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.25) %>% pull(gene)
geneset_oi <- intersect(geneset_oi, rownames(ligand_target_matrix))

# Define background genes
background_genes <- intersect(expressed_genes_receiver, rownames(ligand_target_matrix))

# Run NicheNet analysis
ligand_activities <- predict_ligand_activities(
  geneset = geneset_oi,
  background_expressed_genes = background_genes,
  ligand_target_matrix = ligand_target_matrix,
  potential_ligands = potential_ligands
)

ligand_activities <- ligand_activities %>% arrange(desc(pearson)) %>% mutate(rank = rank(desc(pearson)))
best_ligands <- ligand_activities %>% top_n(20, pearson) %>% pull(test_ligand)

# Extract top ligand-target links
ligand_target_links <- best_ligands %>%
  lapply(get_weighted_ligand_target_links, geneset = geneset_oi, ligand_target_matrix = ligand_target_matrix, n = 200) %>%
  bind_rows() %>% drop_na()

# Extract ligand-receptor links
ligand_receptor_links <- get_weighted_ligand_receptor_links(best_ligands, expressed_receptors, lr_network, weighted_networks$lr_sig)

# CellChat analysis by gender
scRNA_chat <- qread("Malignant.pancancer_major_celltype.qs", nthreads = 4)
scRNAlist <- SplitObject(scRNA_chat, split.by = "Gender")

for (i in seq_along(scRNAlist)) {
  meta <- scRNAlist[[i]]@meta.data
  data_input <- as.matrix(scRNAlist[[i]]@assays$RNA@data)
  cellchat <- createCellChat(object = data_input, meta = meta, group.by = "celltype")
  cellchat@DB <- CellChatDB.human

  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.human)
  cellchat <- computeCommunProb(cellchat)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
}

