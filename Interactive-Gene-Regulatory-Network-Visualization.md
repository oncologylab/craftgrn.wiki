# Interactive Gene Regulatory Network Visualization

This page describes the current visualization outputs produced by the topic
analysis module and how to browse them.

---

## Inputs
- Delta link CSVs from Step 3.
- Topic model outputs under `topic_models/`.

---

## Outputs
- Doc-topic heatmaps (per cell line and K).
- Topic delta subnet plots.
- Pathway summary reports.

---

## Generate interactive Topic & TF regulatory hub subnetworks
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
