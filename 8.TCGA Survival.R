## =========================================================
rm(list = ls())
options(stringsAsFactors = FALSE)
Sys.setenv(LANGUAGE = "en")

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readxl)
  library(GSVA)
  library(clusterProfiler)
  library(survival)
  library(survminer)
  library(ggplot2)
})

## 1. Paths -------------------------------------------------
setwd("/datadisk1/person/LZY/Gender_New/")   # edit if needed

anno_file     <- "merged_sample_quality_annotations.tsv"
clinical_file <- "TCGA-CDR-SupplementalTableS1.xlsx"
surv_file     <- "Survival_SupplementalTable_S1_20171025_xena_sp"
expr_file     <- "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"

outdir <- "TCGA_survival_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## 2. Helper functions --------------------------------------
stage_to_numeric <- function(x) {
  x <- toupper(trimws(as.character(x)))
  out <- rep(NA_real_, length(x))
  out[grepl("STAGE IV|^IV", x)] <- 4
  out[grepl("STAGE III|^III", x)] <- 3
  out[grepl("STAGE II|^II", x) & is.na(out)] <- 2
  out[grepl("STAGE I|^I", x) & is.na(out)] <- 1
  out
}

read_expr <- function(file) {
  expr <- fread(file, sep = "\t", check.names = FALSE, data.table = FALSE)
  gene <- sapply(strsplit(expr[[1]], "|", fixed = TRUE), `[`, 1)
  expr <- expr[, -1]
  expr$gene <- gene
  expr <- expr[!duplicated(expr$gene), ]
  rownames(expr) <- expr$gene
  expr <- expr[, -ncol(expr)]
  colnames(expr) <- substr(colnames(expr), 1, 15)
  expr[expr < 0] <- 0
  expr[] <- lapply(expr, as.numeric)
  as.matrix(expr[rowSums(expr) > 0, ])
}

read_clinical_anno <- function(sex_keep) {
  anno <- read.delim(anno_file, sep = "\t", check.names = FALSE) %>%
    mutate(simple_barcode = substr(aliquot_barcode, 1, 15)) %>%
    distinct(simple_barcode, .keep_all = TRUE) %>%
    filter(`cancer type` != "", `cancer type` != "LAML") %>%
    select(patient_barcode, cancer_type = `cancer type`, simple_barcode)
  
  clinical <- read_excel(clinical_file, sheet = 1) %>%
    transmute(
      patient_barcode = bcr_patient_barcode,
      gender,
      age = as.numeric(age_at_initial_pathologic_diagnosis),
      stage_num = stage_to_numeric(ajcc_pathologic_tumor_stage)
    )
  
  inner_join(anno, clinical, by = "patient_barcode") %>%
    filter(gender == sex_keep)
}

make_survival_input <- function(sex_keep, gmt_file, prefix) {
  anno <- read_clinical_anno(sex_keep)
  expr <- read_expr(expr_file)
  surv <- read.delim(surv_file, sep = "\t", row.names = 1, check.names = FALSE) %>%
    transmute(futime = as.numeric(OS.time), fustat = as.numeric(OS))
  
  common <- Reduce(intersect, list(colnames(expr), anno$simple_barcode, rownames(surv)))
  common <- common[substr(common, 14, 14) == "0"]  # primary tumor samples
  
  anno <- anno %>% filter(simple_barcode %in% common)
  expr <- expr[, anno$simple_barcode, drop = FALSE]
  
  genesets <- read.gmt(gmt_file) %>% split(.$gene, .$term)
  score <- gsva(expr, genesets, method = "ssgsea", kcdf = "Gaussian", abs.ranking = TRUE)
  score <- as.data.frame(t(score))
  
  meta <- anno %>%
    select(id = simple_barcode, cancer_type, age, stage_num) %>%
    distinct(id, .keep_all = TRUE)
  rownames(meta) <- meta$id
  
  shared <- Reduce(intersect, list(rownames(score), rownames(surv), rownames(meta)))
  dat <- cbind(
    id = shared,
    surv[shared, , drop = FALSE],
    meta[shared, c("cancer_type", "age", "stage_num"), drop = FALSE],
    score[shared, , drop = FALSE]
  )
  
  if (prefix == "XCI" && all(c("Estrogen_early", "Estrogen_late") %in% colnames(dat))) {
    dat$Estrogen <- rowMeans(dat[, c("Estrogen_early", "Estrogen_late")], na.rm = TRUE)
  }
  
  write.table(dat, file.path(outdir, paste0(prefix, "_survival_input.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  dat
}

signature_cols <- function(dat) {
  setdiff(colnames(dat), c("id", "futime", "fustat", "cancer_type", "age", "stage_num"))
}

## 3. Continuous Cox models ---------------------------------
run_continuous_cox <- function(dat, prefix) {
  res <- lapply(signature_cols(dat), function(sig) {
    df <- dat[, c("futime", "fustat", "age", "stage_num", sig)] %>% na.omit()
    if (nrow(df) < 20 || length(unique(df$fustat)) < 2) return(NULL)
    
    use_stage <- length(unique(df$stage_num)) >= 2
    form <- if (use_stage) {
      as.formula(paste0("Surv(futime, fustat) ~ `", sig, "` + age + stage_num"))
    } else {
      as.formula(paste0("Surv(futime, fustat) ~ `", sig, "` + age"))
    }
    
    fit <- coxph(form, data = df)
    s <- summary(fit)
    data.frame(
      Signature = sig,
      Model = ifelse(use_stage, "Continuous Cox adjusted for age + stage", "Continuous Cox adjusted for age"),
      N = nrow(df),
      HR = s$conf.int[1, "exp(coef)"],
      CI_low = s$conf.int[1, "lower .95"],
      CI_high = s$conf.int[1, "upper .95"],
      P_value = s$coefficients[1, "Pr(>|z|)"]
    )
  }) %>% bind_rows()
  
  write.table(res, file.path(outdir, paste0(prefix, "_continuous_cox.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  res
}

## 4. Median-based KM curves --------------------------------
plot_median_km <- function(dat, prefix) {
  dat$futime_years <- as.numeric(dat$futime) / 365
  pdf(file.path(outdir, paste0(prefix, "_median_KM.pdf")), width = 6, height = 6, onefile = TRUE)
  
  for (sig in signature_cols(dat)) {
    df <- dat %>%
      filter(!is.na(.data[[sig]]), !is.na(futime_years), !is.na(fustat)) %>%
      mutate(group = factor(ifelse(.data[[sig]] > median(.data[[sig]], na.rm = TRUE), "High", "Low"),
                            levels = c("Low", "High")))
    if (nrow(df) < 20 || length(unique(df$group)) < 2 || length(unique(df$fustat)) < 2) next
    
    fit <- survfit(Surv(futime_years, fustat) ~ group, data = df)
    p <- ggsurvplot(
      fit, data = df, risk.table = TRUE, pval = TRUE,
      xlim = c(0, 10), break.time.by = 2,
      xlab = "Time (years)", ylab = "Overall survival probability",
      legend.title = sig, legend.labs = c("Low", "High"),
      ggtheme = theme_classic(base_size = 14)
    )
    print(p)
  }
  dev.off()
}

## 5. Adjusted median-group Cox and adjusted curves ----------
plot_adjusted_median_curves <- function(dat, prefix) {
  dat$futime_years <- as.numeric(dat$futime) / 365
  pdf(file.path(outdir, paste0(prefix, "_adjusted_median_curves.pdf")), width = 6.5, height = 5.8, onefile = TRUE)
  
  for (sig in signature_cols(dat)) {
    df <- dat %>%
      filter(!is.na(.data[[sig]]), !is.na(futime_years), !is.na(fustat), !is.na(age)) %>%
      mutate(group = factor(ifelse(.data[[sig]] > median(.data[[sig]], na.rm = TRUE), "High", "Low"),
                            levels = c("Low", "High")))
    if (nrow(df) < 20 || length(unique(df$group)) < 2 || length(unique(df$fustat)) < 2) next
    
    use_stage <- sum(!is.na(df$stage_num)) > 0 && length(unique(na.omit(df$stage_num))) >= 2
    if (use_stage) {
      df <- df %>% filter(!is.na(stage_num))
      fit <- coxph(Surv(futime_years, fustat) ~ group + age + stage_num, data = df)
    } else {
      fit <- coxph(Surv(futime_years, fustat) ~ group + age, data = df)
    }
    
    s <- summary(fit)
    row_id <- grep("^group", rownames(s$coefficients))[1]
    label <- sprintf("HR = %.2f (%.2f–%.2f), p = %.4g",
                     s$conf.int[row_id, "exp(coef)"],
                     s$conf.int[row_id, "lower .95"],
                     s$conf.int[row_id, "upper .95"],
                     s$coefficients[row_id, "Pr(>|z|)"])
    
    p <- ggadjustedcurves(fit, data = df, variable = "group", method = "average") +
      coord_cartesian(xlim = c(0, 10), ylim = c(0, 1)) +
      labs(title = sig, x = "Time (years)", y = "Adjusted overall survival probability") +
      annotate("text", x = 0.5, y = 0.08, label = label, hjust = 0, size = 4) +
      theme_classic(base_size = 14) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "top")
    print(p)
  }
  dev.off()
}

## 6. Optional: paired high/low adjusted curves --------------
plot_pair_curves <- function(dat, prefix, pairs) {
  dat$futime_years <- as.numeric(dat$futime) / 365
  pdf(file.path(outdir, paste0(prefix, "_paired_adjusted_curves.pdf")), width = 7, height = 6, onefile = TRUE)
  
  for (pair in pairs) {
    v1 <- pair[1]; v2 <- pair[2]
    if (!all(c(v1, v2) %in% colnames(dat))) next
    
    df <- dat %>%
      filter(!is.na(.data[[v1]]), !is.na(.data[[v2]]), !is.na(futime_years), !is.na(fustat), !is.na(age)) %>%
      mutate(
        group = factor(
          paste0(ifelse(.data[[v1]] > median(.data[[v1]], na.rm = TRUE), "High", "Low"), "_",
                 ifelse(.data[[v2]] > median(.data[[v2]], na.rm = TRUE), "High", "Low")),
          levels = c("Low_Low", "Low_High", "High_Low", "High_High")
        )
      ) %>% droplevels()
    if (nrow(df) < 20 || nlevels(df$group) < 2 || length(unique(df$fustat)) < 2) next
    
    use_stage <- sum(!is.na(df$stage_num)) > 0 && length(unique(na.omit(df$stage_num))) >= 2
    if (use_stage) {
      df <- df %>% filter(!is.na(stage_num))
      fit <- coxph(Surv(futime_years, fustat) ~ group + age + stage_num, data = df)
    } else {
      fit <- coxph(Surv(futime_years, fustat) ~ group + age, data = df)
    }
    
    p <- ggadjustedcurves(fit, data = df, variable = "group", method = "average") +
      coord_cartesian(xlim = c(0, 10), ylim = c(0, 1)) +
      labs(title = paste(v1, "and", v2), x = "Time (years)", y = "Adjusted overall survival probability") +
      theme_classic(base_size = 14) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "top")
    print(p)
  }
  dev.off()
}

## 7. Run ----------------------------------------------------
## Male cohort: LOY-related signatures
male_dat <- make_survival_input(sex_keep = "MALE", gmt_file = "LOY.gmt", prefix = "LOY")
run_continuous_cox(male_dat, "LOY")
plot_median_km(male_dat, "LOY")
plot_adjusted_median_curves(male_dat, "LOY")
plot_pair_curves(male_dat, "LOY", list(
  c("LOY+CD8T", "Exhausted state"),
  c("LOY+CD8T", "Androgen response")
))

## Female cohort: XCI-related signatures
female_dat <- make_survival_input(sex_keep = "FEMALE", gmt_file = "XCI.gmt", prefix = "XCI")
run_continuous_cox(female_dat, "XCI")
plot_median_km(female_dat, "XCI")
plot_adjusted_median_curves(female_dat, "XCI")
plot_pair_curves(female_dat, "XCI", list(
  c("XCI+Macro", "M2_state"),
  c("XCI+Macro", "Estrogen")
))

message("Done.")
