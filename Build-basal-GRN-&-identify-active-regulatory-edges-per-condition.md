# Build basal GRN and light edges per condition

This page covers the basal link assembly and per-condition lighting that now
occur inside Step 2 after TF-gene links are filtered.

---

## What this step does
1. Build basal TF-peak-gene links from the kept FP-gene correlations.
2. Add variance terms (if missing) for use in later scoring.
3. Prepare a condition-aware GRN set.
4. Light links per condition and write per-condition tables.

---

## Inputs
- `grn_set` from Step 0 and Step 1.
- `fp_gene_corr_use` from Step 2 filtering.
- Variance tables from `precompute_hvf_hvg_variance()` (computed on demand).

---

## Quick start
```r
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
- `step2_overall_tf_gene_links.csv`
- `step2_cond-{label}_tf_gene_links.csv`
- `step2_per_condition_index.csv`

---

## Notes
- `link_score_threshold`, `fp_score_threshold`, and `tf_expr_threshold` are set
  to zero in the current pipeline and can be tightened later.
- `require_fp_bound` and `require_gene_expr` are enforced to gate activity.