# Connect TFs to target genes

This page documents Step 2 of the current pipeline: linking TF-occupied
enhancers to target genes using GeneHancer priors and FP-gene correlations,
then generating per-condition TF-gene link tables.

---

## What this step does
1. Load GeneHancer priors (or windowed TSS priors).
2. Compute FP-gene correlations (Pearson and Spearman) with caching.
3. Filter by TF annotation and RNA criteria, then combine methods.
4. Build a link-status matrix and keep active links.
5. Recompute correlations on kept links and prepare basal links.
6. Light links per condition and write outputs to `connect_tf_target_genes/`.

---

## Prerequisites
- Step 0 and Step 1 complete (`grn_set` exists).
- `motif_db` and `tf_list` initialized.
- Thresholds loaded from `episcope_grn.yaml`.

---

## Quick start
```r
gh_std <- load_genehancer_panc(
  file.path("inst", "extdata", "GeneHancer_v5.24_elite_panc.csv")
)

fp_res_full_pearson <- correlate_fp_to_genes(
  grn_set = grn_set,
  gh_tbl = gh_std,
  gene_mode = "both",
  fp_score_tbl = grn_set$fp_score_condition_qn,
  rna_tbl = grn_set$rna_condition,
  fdr = threshold_fp_gene_corr_p,
  r_abs_min = threshold_fp_gene_corr_abs_r,
  method = "pearson",
  workers = 20,
  cache_dir = file.path(base_dir, "cache", "fp_gene_corr"),
  cache_tag = "nutrient_genehancer_pearson",
  cache_chunk_size = 5000L,
  cache_verbose = TRUE
)

fp_res_full_spearman <- correlate_fp_to_genes(
  grn_set = grn_set,
  gh_tbl = gh_std,
  gene_mode = "both",
  fp_score_tbl = grn_set$fp_score_condition_qn,
  rna_tbl = grn_set$rna_condition,
  fdr = threshold_fp_gene_corr_p,
  r_abs_min = threshold_fp_gene_corr_abs_r,
  method = "spearman",
  workers = 30,
  cache_dir = file.path(base_dir, "cache", "fp_gene_corr"),
  cache_tag = "nutrient_genehancer_spearman",
  cache_chunk_size = 5000L,
  cache_verbose = TRUE
)

step2_out_dir <- file.path(base_dir, "connect_tf_target_genes")
dir.create(step2_out_dir, recursive = TRUE, showWarnings = FALSE)

fp_gene_corr_pearson_filt <- filter_fp_gene_corr_by_tf_annotation(
  fp_gene_corr_full = fp_res_full_pearson$fp_gene_corr_full,
  fp_annotation = grn_set$fp_annotation,
  r_thr = threshold_fp_gene_corr_abs_r,
  p_adj_thr = threshold_fp_gene_corr_p
)

fp_gene_corr_spearman_filt <- filter_fp_gene_corr_by_tf_annotation(
  fp_gene_corr_full = fp_res_full_spearman$fp_gene_corr_full,
  fp_annotation = grn_set$fp_annotation,
  r_thr = threshold_fp_gene_corr_abs_r,
  p_adj_thr = threshold_fp_gene_corr_p
)

fp_links_combined <- combine_fp_gene_corr_methods(
  fp_pearson = fp_gene_corr_pearson_filt,
  fp_spearman = fp_gene_corr_spearman_filt,
  rna_tbl = grn_set$rna_condition,
  rna_method = "pearson",
  rna_cores = 20
)

fp_links_filtered <- filter_links_by_fp_rna_criteria(
  fp_links_combined,
  fp_p_adj_thr = 0.01,
  fp_r_thr = 0.3,
  require_pos_rna = TRUE
)

status_res <- build_link_status_matrix(
  links = fp_links_filtered$links,
  fp_bound = grn_set$fp_bound_condition,
  rna_expressed = grn_set$rna_expressed,
  tf_col = "TF",
  gene_col = "gene_key",
  peak_col = "peak_ID",
  out_file = file.path(step2_out_dir, sprintf("tf_gene_link_status_matrix_%s.csv", db)),
  chunk_size = 50000L,
  return_keep = TRUE,
  filter_any = TRUE,
  verbose = TRUE
)

fp_links_kept <- fp_links_filtered$links[status_res$keep, , drop = FALSE]
readr::write_csv(fp_links_kept,
  file.path(step2_out_dir, sprintf("tf_gene_links_filtered_%s.csv", db)))

fp_gene_corr_use <- fp_res_full_pearson$fp_gene_corr_full |>
  dplyr::semi_join(
    fp_links_kept |> dplyr::select(peak_ID, gene_key),
    by = c("fp_peak" = "peak_ID", "gene_key" = "gene_key")
  )

if (is.null(grn_set$fp_variance) || is.null(grn_set$rna_variance)) {
  hv_variance <- precompute_hvf_hvg_variance(grn_set, cores = 20, chunk_size = 50000L)
  grn_set$fp_variance <- hv_variance$fp_variance
  grn_set$rna_variance <- hv_variance$rna_variance
}

basal_links_step2 <- make_basal_links(
  fp_gene_corr_kept = fp_gene_corr_use,
  fp_annotation = grn_set$fp_annotation,
  out_dir = file.path(step2_out_dir, "basal_links_tmp"),
  prefix = "step2",
  rna_tbl = grn_set$rna_condition,
  rna_method = "pearson",
  rna_cores = 20,
  fp_variance = grn_set$fp_variance,
  rna_variance = grn_set$rna_variance
)

grn_set_cond <- prepare_grn_set_for_light_by_condition(
  grn_set,
  label_col = "strict_match_rna"
)

light_by_condition(
  ds = grn_set_cond,
  basal_links = basal_links_step2,
  out_dir = step2_out_dir,
  prefix = "step2",
  label_col = "strict_match_rna",
  link_score_threshold = 0,
  fp_score_threshold = 0,
  tf_expr_threshold = 0,
  fp_bound_tbl = grn_set$fp_bound_condition,
  rna_expressed_tbl = grn_set$rna_expressed,
  require_fp_bound = TRUE,
  require_gene_expr = TRUE,
  gene_expr_threshold = 1L,
  filter_active = FALSE,
  use_parallel = TRUE,
  workers = 8,
  fp_variance_tbl = grn_set$fp_variance,
  rna_variance_tbl = grn_set$rna_variance
)
```

---

## Outputs
- `connect_tf_target_genes/`
  - `tf_gene_links_filtered_{db}.csv`
  - `tf_gene_link_status_matrix_{db}.csv`
  - `step2_overall_tf_gene_links.csv`
  - `step2_cond-{label}_tf_gene_links.csv`
  - `step2_per_condition_index.csv`

---

## Key parameters
- `threshold_fp_gene_corr_p`, `threshold_fp_gene_corr_abs_r`
- `threshold_gene_expr`, `threshold_tf_expr`, `threshold_fp_score`
- `fp_p_adj_thr`, `fp_r_thr`, `require_pos_rna`
