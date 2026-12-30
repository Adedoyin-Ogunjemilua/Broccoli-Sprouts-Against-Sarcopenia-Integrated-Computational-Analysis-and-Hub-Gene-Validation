# =====================================================================
# Validation of hub genes in human skeletal-muscle GEO datasets
# (old vs young muscle, used as a proxy for sarcopenia)
# Steps: download -> annotate -> limma differential expression ->
#        boxplots -> ROC/AUC -> summary tables
# Run one dataset at a time with run_gse(); compare direction across datasets.
# =====================================================================

# ---- 0. Packages -----------------------------------------------------
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc <- c("GEOquery", "limma")
cran <- c("dplyr", "tidyr", "ggplot2", "pROC", "readr", "tibble")
for (p in bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE)
for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(c(bioc, cran), library, character.only = TRUE))
options(timeout = 600)
dir.create("geo_output", showWarnings = FALSE)

# ---- 1. Settings: edit these -----------------------------------------
hub_genes <- c("AKT1", "EGFR", "TNF", "MMP9", "STAT3", "PTGS2", "CTNNB1", "NFKB1", "BCL2", "CASP 3")   # <- your hub genes (official symbols)

# ---- 2. Helpers ------------------------------------------------------
# find the gene-symbol column in the platform annotation
get_symbol <- function(fd) {
  cand <- c("Gene Symbol", "Gene symbol", "GENE_SYMBOL", "Symbol", "gene_assignment", "ILMN_Gene")
  hit <- cand[cand %in% colnames(fd)]
  if (!length(hit)) stop("No gene-symbol column found. Columns are: ",
                         paste(colnames(fd), collapse = ", "))
  s <- as.character(fd[[hit[1]]])
  s <- sub(" ///.*", "", s)                 # keep first symbol if several
  s <- trimws(s); s[s %in% c("", "---", "NA")] <- NA
  s
}

# collapse probes to genes: keep the probe with highest mean expression
collapse_to_genes <- function(mat, sym) {
  keep <- !is.na(sym)
  mat <- mat[keep, , drop = FALSE]; sym <- sym[keep]
  ord <- order(rowMeans(mat), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]; sym <- sym[ord]
  mat <- mat[!duplicated(sym), , drop = FALSE]
  rownames(mat) <- sym[!duplicated(sym)]
  mat
}

# ---- 3. Main function ------------------------------------------------
# old_pattern / young_pattern: regular expressions matched (case-insensitive)
# against ALL sample annotation text. Check the printed group table, because
# the wording differs between datasets. If a dataset also has exercise or
# other conditions, use extra_exclude to drop those samples (baseline only).
run_gse <- function(gse_id, old_pattern = "older|elderly|\\baged\\b", young_pattern = "young",
                    extra_exclude = NULL, gpl = NULL, group_fn = NULL,
                    file = NULL, annot_pkg = NULL) {
  # file      : path to a locally downloaded series matrix, e.g.
  #             "geo_data/GSE1428_series_matrix.txt.gz" (no internet needed)
  # annot_pkg : Bioconductor annotation package used to turn probe IDs into
  #             gene symbols: "hgu133a.db" for GPL96, "hgu133plus2.db" for GPL570
  # group_fn (optional): your own function(pd) returning a vector of "Old",
  # "Young" or NA for every sample, e.g. based on an age column. If given, it
  # replaces the pattern matching above.
  message("\n===== ", gse_id, " =====")
  if (!is.null(file)) {
    stopifnot(file.exists(file))
    gset <- getGEO(filename = file, GSEMatrix = TRUE, AnnotGPL = FALSE)
    if (is.list(gset)) gset <- gset[[1]]
  } else {
    gl <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE)
    if (length(gl) > 1) {
      message("Several platforms in this series: ", paste(names(gl), collapse = ", "))
      gset <- if (!is.null(gpl)) gl[[grep(gpl, names(gl))[1]]] else gl[[1]]
    } else gset <- gl[[1]]
  }

  pd  <- pData(gset)
  txt <- apply(pd, 1, function(r) paste(r, collapse = " | "))
  grp <- ifelse(grepl(old_pattern, txt, ignore.case = TRUE), "Old",
         ifelse(grepl(young_pattern, txt, ignore.case = TRUE), "Young", NA))
  # a sample matching BOTH patterns is ambiguous -> drop it
  both <- grepl(old_pattern, txt, ignore.case = TRUE) & grepl(young_pattern, txt, ignore.case = TRUE)
  grp[both] <- NA
  if (!is.null(extra_exclude)) grp[grepl(extra_exclude, txt, ignore.case = TRUE)] <- NA
  if (!is.null(group_fn)) grp <- group_fn(pd)

  message("Group assignment (CHECK THIS against the GEO sample descriptions):")
  print(table(grp, useNA = "ifany"))
  print(head(data.frame(title = pd$title, group = grp), 8))
  if (sum(grp == "Old", na.rm = TRUE) < 3 || sum(grp == "Young", na.rm = TRUE) < 3) {
    message("\n--- DIAGNOSTIC: how this dataset describes its samples ---")
    message("Annotation columns: ", paste(colnames(pd), collapse = " | "))
    print(head(pd[, intersect(c("title", "source_name_ch1"), colnames(pd)), drop = FALSE], 10))
    ch <- grep("characteristics", colnames(pd), value = TRUE)
    for (cc in ch) { message("\nValues in ", cc, ":"); print(table(pd[[cc]])) }
    stop("Fewer than 3 samples in a group. Use the printed sample descriptions to ",
         "change old_pattern/young_pattern, or supply group_fn (see comments).")
  }

  keep <- !is.na(grp)
  ex <- exprs(gset)[, keep, drop = FALSE]
  grp <- factor(grp[keep], levels = c("Young", "Old"))

  # log2 transform if values look unlogged
  qx <- as.numeric(quantile(ex, c(0, .25, .5, .75, .99, 1), na.rm = TRUE))
  if (qx[5] > 100 || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
    ex[ex <= 0] <- NA; ex <- log2(ex); message("Applied log2 transform.")
  }

  # probes -> gene symbols
  if (!is.null(annot_pkg)) {
    if (!requireNamespace(annot_pkg, quietly = TRUE)) BiocManager::install(annot_pkg, ask = FALSE)
    if (!requireNamespace("AnnotationDbi", quietly = TRUE)) BiocManager::install("AnnotationDbi", ask = FALSE)
    library(annot_pkg, character.only = TRUE)
    sym <- suppressMessages(AnnotationDbi::mapIds(get(annot_pkg), keys = rownames(ex),
             column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))
    sym <- as.character(sym[rownames(ex)])
  } else {
    sym <- get_symbol(fData(gset))[match(rownames(ex), rownames(fData(gset)))]
  }
  ex <- collapse_to_genes(ex, sym)
  ex <- ex[complete.cases(ex), , drop = FALSE]
  message("Genes after annotation: ", nrow(ex), " | samples: ", ncol(ex))

  found <- intersect(hub_genes, rownames(ex))
  if (length(setdiff(hub_genes, found)))
    warning("Hub genes not on this platform: ", paste(setdiff(hub_genes, found), collapse = ", "))

  # ---- limma: Old vs Young (genome-wide, so adjusted p is meaningful) --
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(ex, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  hub_res <- tt[tt$gene %in% found, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  hub_res <- hub_res[order(hub_res$P.Value), ]
  hub_res$direction <- ifelse(hub_res$logFC > 0, "up in old", "down in old")
  hub_res$dataset <- gse_id
  write_csv(hub_res, sprintf("geo_output/%s_hub_gene_DE.csv", gse_id))
  print(hub_res)

  # ---- boxplots --------------------------------------------------------
  long <- as.data.frame(t(ex[found, , drop = FALSE])) %>%
    mutate(group = grp) %>% pivot_longer(-group, names_to = "gene", values_to = "expr")
  lab <- hub_res %>% mutate(label = sprintf("p = %s", formatC(P.Value, format = "g", digits = 2))) %>%
    dplyr::select(gene, label)   # dplyr:: needed because AnnotationDbi also defines select()
  p1 <- ggplot(long, aes(group, expr, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = .75, width = .6) +
    geom_jitter(width = .12, size = 1.4, alpha = .7) +
    facet_wrap(~gene, scales = "free_y") +
    geom_text(data = lab, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE,
              vjust = 1.4, size = 3.3) +
    scale_fill_manual(values = c(Young = "#0072B2", Old = "#D55E00")) +
    labs(title = paste0(gse_id, ": hub gene expression"), x = NULL,
         y = "log2 expression") +
    theme_classic(base_size = 12) + theme(legend.position = "none")
  ggsave(sprintf("geo_output/%s_boxplots.pdf", gse_id), p1, width = 9, height = 6)
  ggsave(sprintf("geo_output/%s_boxplots.png", gse_id), p1, width = 9, height = 6, dpi = 600)

  # ---- ROC / AUC (Old = case) -----------------------------------------
  roc_tab <- lapply(found, function(g) {
    r <- roc(grp, ex[g, ], levels = c("Young", "Old"), direction = "auto", quiet = TRUE)
    ci <- ci.auc(r)
    data.frame(gene = g, AUC = as.numeric(auc(r)), CI_low = ci[1], CI_high = ci[3],
               dataset = gse_id)
  }) %>% bind_rows() %>% arrange(desc(AUC))
  write_csv(roc_tab, sprintf("geo_output/%s_hub_gene_ROC.csv", gse_id))
  print(roc_tab)

  rocs <- lapply(found, function(g) roc(grp, ex[g, ], levels = c("Young", "Old"),
                                        direction = "auto", quiet = TRUE))
  names(rocs) <- found
  p2 <- ggroc(rocs, legacy.axes = TRUE, linewidth = 0.9) +
    geom_abline(linetype = 2, colour = "grey50") +
    labs(title = paste0(gse_id, ": ROC of hub genes"),
         x = "1 - Specificity", y = "Sensitivity", colour = "Gene") +
    theme_classic(base_size = 12)
  ggsave(sprintf("geo_output/%s_ROC.pdf", gse_id), p2, width = 6, height = 5.5)
  ggsave(sprintf("geo_output/%s_ROC.png", gse_id), p2, width = 6, height = 5.5, dpi = 600)

  print(p1); print(p2)   # also show the plots in the RStudio Plots pane
  message("Saved to geo_output/: ", gse_id, "_hub_gene_DE.csv, _hub_gene_ROC.csv, _boxplots.png/pdf, _ROC.png/pdf")
  invisible(list(de = hub_res, roc = roc_tab))
}

# ---- 4. Run ----------------------------------------------------------
# Start with well-annotated Affymetrix datasets (GPL96 / GPL570).
# Inspect each dataset's sample descriptions on its GEO page first; the
# patterns below are only a starting point and may need editing.
res1428 <- run_gse("GSE1428",
                   file = "geo_data/GSE1428_series_matrix.txt.gz",  # downloaded by hand
                   annot_pkg = "hgu133a.db",                        # GSE1428 = GPL96
                   old_pattern = "Older", young_pattern = "Young")  # descriptions: "Young (18-25 years old)" / "Older (70-80 years old)"
# res9103 <- run_gse("GSE9103")
# res38718 <- run_gse("GSE38718")
# GSE28422 also contains exercise-training samples: keep baseline only, e.g.
# res28422 <- run_gse("GSE28422", extra_exclude = "post|train|after|week")

# ---- 5. Combine datasets for a consistency table ---------------------
# all_de <- bind_rows(res1428$de, res9103$de, res38718$de)
# write_csv(all_de, "geo_output/all_datasets_hub_gene_DE.csv")
# Consistent direction and p < 0.05 across datasets = stronger validation.
