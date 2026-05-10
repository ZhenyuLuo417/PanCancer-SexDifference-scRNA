############################################################
options(stringsAsFactors = FALSE)
rm(list = ls()); gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(zoo)
})

## =========================
## 1. User settings
## =========================
work_dir <- "/datadisk1/person/LZY/Gender_New/"
setwd(work_dir)

sex_col     <- "Gender"
patient_col <- "Patient"
cancer_col  <- "Group"

male_label   <- "Male"
female_label <- "Female"

threshold_vec <- c(0.7, 0.8, 0.9, 1.0)
main_threshold <- 1.0

min_cells_per_patient_celltype <- 10
min_pct_y_detectable <- 1

GENE_POS_FILE <- "Epithelial_subcluster/Infercnv/CRC/Processed Data/gencode_v21_gen_pos.complete_modi.txt"
XCI_FILE      <- "gmt/XCI.csv"
out_dir       <- "返修/LOY_XCI_key_steps"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

compartment_info <- tibble::tribble(
  ~celltype,      ~object_path,
  "Epithelial",  "Epithelial_subcluster/after_infercnv_Epi_scRNAsub.qs",
  "TNK",         "T_NK_subcluster/T_NK.subset.celltype.scRNAsub.qs",
  "Myeloid",     "Myeloid_subcluster/Myeloid.subset.celltype.scRNAsub.qs",
  "B",           "B_subcluster/B.subset.celltype.scRNAsub.qs",
  "Fibroblast",  "Fibroblast_subcluster/Fibroblast.subset.celltype.scRNAsub.qs",
  "Endothelium", "Endothelium_subcluster/Endothelium.subset.celltype.scRNAsub.qs"
)

Y_GENES <- c("RPS4Y1", "ZFY", "PCDH11Y", "TBL1Y", "USP9Y", "DDX3Y",
             "UTY", "TMSB4Y", "NLGN4Y", "KDM5D", "EIF1AY", "RPS4Y2")

gene_pos <- fread(GENE_POS_FILE, col.names = c("gene", "chr", "start", "end")) %>%
  distinct(gene, .keep_all = TRUE)

XCI_GENES <- read.csv(XCI_FILE, check.names = FALSE)$XCI.escape %>%
  unique() %>% na.omit() %>% as.character()

## =========================
## 2. Helper functions
## =========================
add_score <- function(obj, genes, name) {
  genes <- intersect(genes, rownames(obj))
  stopifnot(length(genes) > 0)
  obj <- AddModuleScore(obj, features = list(genes), name = name)
  list(obj = obj, col = paste0(name, "1"), genes = genes)
}

add_y_smooth_peak <- function(obj, gene_pos, window_size = 10) {
  y_order <- gene_pos %>%
    filter(chr %in% c("chrY", "Y")) %>%
    arrange(start) %>%
    pull(gene) %>%
    intersect(rownames(obj))
  stopifnot(length(y_order) >= 2)
  expr <- GetAssayData(obj, assay = "RNA", slot = "data")[y_order, , drop = FALSE]
  w <- min(window_size, nrow(expr))
  obj$LOY_smooth_peak <- apply(expr, 2, function(x) {
    max(zoo::rollapply(as.numeric(x), width = w, mean, align = "center", fill = NA), na.rm = TRUE)
  })
  obj
}

summarise_by_threshold <- function(meta, status_prefix, positive_label, th_vec, cancer_col) {
  bind_rows(lapply(th_vec, function(th) {
    status_col <- paste0(status_prefix, th)
    overall <- data.frame(
      threshold = th,
      group = "Overall",
      n_total = nrow(meta),
      n_positive = sum(meta[[status_col]] == positive_label, na.rm = TRUE),
      pct_positive = mean(meta[[status_col]] == positive_label, na.rm = TRUE) * 100
    )
    by_cancer <- meta %>%
      group_by(.data[[cancer_col]]) %>%
      summarise(
        n_total = n(),
        n_positive = sum(.data[[status_col]] == positive_label, na.rm = TRUE),
        pct_positive = mean(.data[[status_col]] == positive_label, na.rm = TRUE) * 100,
        .groups = "drop"
      ) %>%
      rename(group = .data[[cancer_col]]) %>%
      mutate(threshold = th) %>%
      select(threshold, group, n_total, n_positive, pct_positive)
    bind_rows(overall, by_cancer)
  }))
}

patient_celltype_prop <- function(meta_all, status_col, positive_label) {
  meta_all %>%
    group_by(patient, celltype) %>%
    summarise(
      n_cells = n(),
      pct_positive = mean(.data[[status_col]] == positive_label, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    filter(n_cells >= min_cells_per_patient_celltype)
}

spearman_matrix <- function(prop_df) {
  wide <- prop_df %>%
    select(patient, celltype, pct_positive) %>%
    pivot_wider(names_from = celltype, values_from = pct_positive)
  mat <- as.data.frame(wide)
  rownames(mat) <- mat$patient
  mat$patient <- NULL
  cor(mat, method = "spearman", use = "pairwise.complete.obs")
}

## =========================
## 3. Main analysis
## =========================
loy_meta_all <- list()
xci_meta_all <- list()
summary_all  <- list()

for (i in seq_len(nrow(compartment_info))) {
  celltype <- compartment_info$celltype[i]
  obj_path <- compartment_info$object_path[i]
  message("Processing: ", celltype)

  obj0 <- qread(obj_path)

  ## ---------- 3.1 LOY calling in male cells ----------
  obj_m <- subset(obj0, subset = .data[[sex_col]] == male_label)
  if (ncol(obj_m) > 0) {
    y_use <- intersect(Y_GENES, rownames(obj_m))
    counts_y <- GetAssayData(obj_m, assay = "RNA", slot = "counts")[y_use, , drop = FALSE]
    obj_m$Y_detected_n <- Matrix::colSums(counts_y > 0)
    obj_m$celltype_simple <- celltype

    ## Patient-celltype evaluability filter for sparse Y-linked expression
    keep_patient <- obj_m@meta.data %>%
      mutate(patient = .data[[patient_col]], Y_detectable = Y_detected_n > 0) %>%
      group_by(patient) %>%
      summarise(n_cells = n(), pct_y = mean(Y_detectable) * 100, .groups = "drop") %>%
      filter(n_cells >= min_cells_per_patient_celltype, pct_y >= min_pct_y_detectable) %>%
      pull(patient)
    obj_m <- subset(obj_m, subset = .data[[patient_col]] %in% keep_patient)

    score <- add_score(obj_m, Y_GENES, "LOY_score")
    obj_m <- score$obj
    obj_m <- add_y_smooth_peak(obj_m, gene_pos)

    ref <- obj_m@meta.data
    score_mean <- mean(ref[[score$col]], na.rm = TRUE)
    score_sd   <- sd(ref[[score$col]], na.rm = TRUE)
    peak_mean  <- mean(ref$LOY_smooth_peak, na.rm = TRUE)
    peak_sd    <- sd(ref$LOY_smooth_peak, na.rm = TRUE)

    for (th in threshold_vec) {
      obj_m[[paste0("LOY_status_sd", th)]] <- ifelse(
        obj_m@meta.data[[score$col]] < score_mean - th * score_sd &
          obj_m$LOY_smooth_peak < peak_mean - th * peak_sd,
        "LOY", "Normal"
      )
    }

    meta_m <- obj_m@meta.data %>%
      mutate(patient = .data[[patient_col]], celltype = celltype)
    loy_meta_all[[celltype]] <- meta_m

    summary_all[[paste0(celltype, "_LOY")]] <- summarise_by_threshold(
      meta_m, "LOY_status_sd", "LOY", threshold_vec, cancer_col
    ) %>% mutate(analysis = "LOY", celltype = celltype)

    qsave(obj_m, file.path(out_dir, paste0(celltype, "_male_LOY_called.qs")))
  }

  ## ---------- 3.2 XCI-escape calling in female cells ----------
  score_x <- add_score(obj0, XCI_GENES, "EscapeScore")
  obj0 <- score_x$obj

  x_genes <- gene_pos %>%
    filter(chr %in% c("chrX", "X")) %>%
    pull(gene) %>%
    intersect(rownames(obj0))
  obj0 <- PercentageFeatureSet(obj0, features = x_genes, col.name = "pct_X")
  obj0 <- PercentageFeatureSet(obj0, features = score_x$genes, col.name = "pct_X_escape")
  obj0$X_escape_ratio <- obj0$pct_X_escape / obj0$pct_X
  obj0$X_escape_ratio[is.infinite(obj0$X_escape_ratio)] <- NA

  ref_male <- obj0@meta.data[obj0@meta.data[[sex_col]] == male_label, , drop = FALSE]
  obj_f <- subset(obj0, subset = .data[[sex_col]] == female_label)

  if (ncol(obj_f) > 0 && nrow(ref_male) > 0) {
    score_mean <- mean(ref_male[[score_x$col]], na.rm = TRUE)
    score_sd   <- sd(ref_male[[score_x$col]], na.rm = TRUE)
    ratio_mean <- mean(ref_male$X_escape_ratio, na.rm = TRUE)
    ratio_sd   <- sd(ref_male$X_escape_ratio, na.rm = TRUE)

    for (th in threshold_vec) {
      obj_f[[paste0("XCI_status_sd", th)]] <- ifelse(
        obj_f@meta.data[[score_x$col]] > score_mean + th * score_sd &
          obj_f$X_escape_ratio > ratio_mean + th * ratio_sd,
        "Escape", "Normal"
      )
    }

    meta_f <- obj_f@meta.data %>%
      mutate(patient = .data[[patient_col]], celltype = celltype)
    xci_meta_all[[celltype]] <- meta_f

    summary_all[[paste0(celltype, "_XCI")]] <- summarise_by_threshold(
      meta_f, "XCI_status_sd", "Escape", threshold_vec, cancer_col
    ) %>% mutate(analysis = "XCI_escape", celltype = celltype)

    qsave(obj_f, file.path(out_dir, paste0(celltype, "_female_XCI_called.qs")))
  }
}

## =========================
## 4. Output summary tables
## =========================
summary_df <- bind_rows(summary_all) %>%
  select(analysis, celltype, threshold, group, n_total, n_positive, pct_positive)
write.csv(summary_df, file.path(out_dir, "LOY_XCI_threshold_sensitivity_summary.csv"), row.names = FALSE)

loy_meta <- bind_rows(loy_meta_all)
xci_meta <- bind_rows(xci_meta_all)

write.csv(loy_meta, file.path(out_dir, "LOY_cell_metadata_main.csv"), row.names = FALSE)
write.csv(xci_meta, file.path(out_dir, "XCI_cell_metadata_main.csv"), row.names = FALSE)

## =========================
## 5. Within-patient concordance
## =========================
main_th <- as.character(main_threshold)

loy_prop <- patient_celltype_prop(loy_meta, paste0("LOY_status_sd", main_th), "LOY")
xci_prop <- patient_celltype_prop(xci_meta, paste0("XCI_status_sd", main_th), "Escape")

loy_cor <- spearman_matrix(loy_prop)
xci_cor <- spearman_matrix(xci_prop)

write.csv(loy_prop, file.path(out_dir, "LOY_patient_celltype_proportion.csv"), row.names = FALSE)
write.csv(xci_prop, file.path(out_dir, "XCI_patient_celltype_proportion.csv"), row.names = FALSE)
write.csv(loy_cor,  file.path(out_dir, "LOY_within_patient_spearman_matrix.csv"))
write.csv(xci_cor,  file.path(out_dir, "XCI_within_patient_spearman_matrix.csv"))

message("Done. Results saved to: ", normalizePath(out_dir))
