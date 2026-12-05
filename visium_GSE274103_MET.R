#!/usr/bin/env Rscript

# ============================================================================
# Spatial expression of MET across five PDAC Visium slices (GSE274103)
# ============================================================================

# Libraries --------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(scales)
})

# ---------------- Settings ----------------------------------------------------
# Change these paths to match your local setup
base_dir <- "data"                          # folder containing GSM*/ subfolders
out_dir  <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

gene <- "MET"

samples <- tibble::tribble(
  ~name,   ~gsm,         ~file,
  "PDAC1", "GSM8443449", "GSM8443449_PDAC-p1_filtered_feature_bc_matrix.h5",
  "PDAC2", "GSM8443450", "GSM8443450_PDAC-p2_filtered_feature_bc_matrix.h5",
  "PDAC3", "GSM8443451", "GSM8443451_PDAC-p3_filtered_feature_bc_matrix.h5",
  "PDAC4", "GSM8443452", "GSM8443452_PDAC-p4_filtered_feature_bc_matrix.h5",
  "PDAC5", "GSM8443453", "GSM8443453_PDAC-p5_filtered_feature_bc_matrix.h5"
)

# ---------------- Load one slice ----------------------------------------------
load_slice <- function(name, gsm, file) {
  message("Loading ", name, " (", gsm, ")")
  
  data_dir <- file.path(base_dir, gsm)
  if (!dir.exists(data_dir)) {
    stop("Directory not found: ", data_dir)
  }
  
  obj <- Load10X_Spatial(
    data.dir      = data_dir,
    filename      = file,
    assay         = "Spatial",
    slice         = paste0("slice_", name),
    filter.matrix = TRUE,
    to.upper      = FALSE
  )
  
  obj$sample <- name
  
  # Remove empty spots
  obj <- subset(obj, subset = nCount_Spatial > 0 & nFeature_Spatial > 0)
  
  # Normalize independently
  obj <- SCTransform(obj, assay = "Spatial", verbose = FALSE)
  obj
}

obj_list <- pmap(samples, load_slice)
names(obj_list) <- samples$name

# ---------------- Check the gene exists ---------------------------------------
has_gene <- sapply(obj_list, function(x) gene %in% rownames(x))
if (!all(has_gene)) {
  missing <- names(has_gene)[!has_gene]
  stop("Gene '", gene, "' is missing from slice(s): ", paste(missing, collapse = ", "))
}
message("Gene '", gene, "' found in all slices.")

# ---------------- Common color scale ------------------------------------------
all_expr <- unlist(lapply(obj_list, function(x) {
  GetAssayData(x, assay = "SCT", layer = "data")[gene, ]
}))
max_val <- quantile(all_expr, 0.99, na.rm = TRUE)
message("Shared color scale upper limit (99th percentile): ", round(max_val, 3))

# ---------------- Plot each slice ---------------------------------------------
plots <- lapply(names(obj_list), function(nm) {
  SpatialFeaturePlot(
    obj_list[[nm]],
    features       = gene,
    pt.size.factor = 1.6
  ) +
    scale_fill_gradientn(
      colors = c("lightgrey", "yellow", "red"),
      limits = c(0, max_val),
      oob    = scales::squish,
      name   = "Expression"
    ) +
    ggtitle(nm) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
})

combined <- wrap_plots(plots, ncol = 3, guides = "collect") +
  plot_annotation(title = paste(gene, "expression across 5 PDAC slices"))

ggsave(file.path(out_dir, paste0(gene, "_5slices.png")),
       combined, width = 16, height = 10, dpi = 300)
ggsave(file.path(out_dir, paste0(gene, "_5slices.pdf")),
       combined, width = 16, height = 10)

# Individual plots
for (i in seq_along(plots)) {
  ggsave(
    file.path(out_dir, paste0(gene, "_", names(obj_list)[i], ".png")),
    plots[[i]], width = 6, height = 6, dpi = 300
  )
}

# ---------------- Quantitative summary ----------------------------------------
summary_df <- map_dfr(names(obj_list), function(nm) {
  expr <- GetAssayData(obj_list[[nm]], assay = "SCT", layer = "data")[gene, ]
  tibble(
    sample         = nm,
    n_spots        = length(expr),
    mean_expr      = mean(expr, na.rm = TRUE),
    pct_expressing = mean(expr > 0, na.rm = TRUE) * 100
  )
})

print(summary_df)
write.csv(summary_df,
          file.path(out_dir, paste0(gene, "_summary.csv")),
          row.names = FALSE)

# Save processed objects
saveRDS(obj_list, file.path(out_dir, "PDAC_slices_SCT.RDS"))

# Session info for reproducibility
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Done. Results written to: ", out_dir)
