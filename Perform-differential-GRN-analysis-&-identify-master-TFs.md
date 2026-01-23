# Differential GRN analysis and topic modeling

This page documents Step 3 of the current pipeline: computing per-condition
contrasts, filtering delta links, and running topic analysis.

---

## What this step does
1. Build per-condition contrasts from `step2_per_condition_index.csv`.
2. Compute delta links for each contrast.
3. Filter delta links with expression and delta thresholds.
4. Run topic modeling on filtered delta links (optional).

---

## Quick start
```r
step2_out_dir <- file.path(base_dir, "connect_tf_target_genes")

step2_specs <- build_cellwise_contrasts_from_index(
  index_csv = file.path(step2_out_dir, "step2_per_condition_index.csv"),
  out_dir = step2_out_dir,
  prefix = "step2",
  ctrl_tag = "10_FBS",
  clean_names = FALSE
)

delta_link <- 1
regulated_genes <- 1.5

run_links_deltas_driver(
  specs = step2_specs,
  clean_names = FALSE,
  parallel = TRUE,
  restrict_to_active_both = FALSE,
  edge_change_min = delta_link,
  keep_all_cols = TRUE
)

step2_delta_csvs <- list.files(step2_out_dir, "_delta_links.csv", full.names = TRUE)
step2_de_gene_log2_abs_min <- if (regulated_genes == 1.5) 0.585 else if (regulated_genes == 2) 1 else NA_real_

step2_bulk <- episcope::filter_links_deltas_bulk(
  step2_delta_csvs,
  gene_expr_min = threshold_gene_expr,
  tf_expr_min = threshold_tf_expr,
  fp_min = threshold_fp_score,
  link_min = threshold_link_score,
  abs_delta_min = delta_link,
  apply_de_gene = TRUE,
  de_gene_log2_abs_min = step2_de_gene_log2_abs_min,
  enforce_link_expr_sign = TRUE,
  expr_dir_col = "log2FC_gene_expr",
  workers = 20
)
```

---

## Topic analysis (optional)
```r
utils_path <- file.path("R", "utils_grn_topic_tf_docs_warplda.R")
source(utils_path)

delta_links_csv <- list.files(step2_out_dir, "_delta_links\\.csv$", full.names = TRUE)
edges_all <- load_delta_links_many(delta_links_csv, keep_original = TRUE)
topic_root <- file.path(base_dir, "topic_models")

motif_path <- file.path("inst", "extdata", "genome", "JASPAR2024.txt")
motif_info <- build_tf_cluster_map_from_motif(motif_path)

k_grid_default <- c(2:15, 20, 25, 35, 40, 45, 50, 60, 70, 80, 90, 100)
k_single_map <- list(HPAFII = 12L, Panc1 = 13L, AsPC1 = 10L)
celllines <- c("AsPC1", "HPAFII", "Panc1")

run_vae_ctf_multivi(
  edges_all = edges_all,
  out_root = topic_root,
  celllines = celllines,
  tf_cluster_map = motif_info$tf_cluster_map,
  tf_exclude = motif_info$tf_exclude,
  k_grid_default = k_grid_default,
  k_single_map = k_single_map
)

run_vae_doc_topic_heatmaps(topic_root)
run_vae_topic_delta_network_plots(topic_root, step2_out_dir = step2_out_dir)
run_vae_topic_delta_network_pathway(topic_root)
```

---

## Outputs
- `*_delta_links.csv` and filtered variants
- Topic model outputs under `topic_models/`
