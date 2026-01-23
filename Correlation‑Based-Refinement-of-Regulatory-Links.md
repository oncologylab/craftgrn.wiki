# Correlation-based refinement of regulatory links

This page documents the current correlation-based refinement steps in
`episcope`, focused on FP-gene correlation and method combination.

---

## Concept
1. Use GeneHancer (or windowed TSS) priors as the candidate TF-peak-gene space.
2. Compute FP-gene correlations across samples (Pearson and Spearman).
3. Filter by TF annotation and RNA criteria.
4. Combine methods and keep links that pass the evidence rules.

---

## Inputs
- `grn_set` with `fp_score_condition_qn`, `rna_condition`, and `fp_annotation`.
- GeneHancer priors (`load_genehancer_panc()`).
- Thresholds from `episcope_grn.yaml`.

---

## Core API
```r
correlate_fp_to_genes(
  grn_set,
  gh_tbl,
  gene_mode = "both",
  fp_score_tbl,
  rna_tbl,
  fdr,
  r_abs_min,
  method = c("pearson", "spearman"),
  workers,
  cache_dir,
  cache_tag,
  cache_chunk_size
)
```

```r
filter_fp_gene_corr_by_tf_annotation(
  fp_gene_corr_full,
  fp_annotation,
  r_thr,
  p_adj_thr
)
```

```r
combine_fp_gene_corr_methods(
  fp_pearson,
  fp_spearman,
  rna_tbl,
  rna_method = "pearson",
  rna_cores
)
```

```r
filter_links_by_fp_rna_criteria(
  links,
  fp_p_adj_thr,
  fp_r_thr,
  require_pos_rna
)
```

---

## Typical workflow
```r
fp_res_full_pearson <- correlate_fp_to_genes(..., method = "pearson")
fp_res_full_spearman <- correlate_fp_to_genes(..., method = "spearman")

fp_gene_corr_pearson_filt <- filter_fp_gene_corr_by_tf_annotation(...)
fp_gene_corr_spearman_filt <- filter_fp_gene_corr_by_tf_annotation(...)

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
```

---

## Notes
- Pearson and Spearman are both run to stabilize link selection.
- Caching is recommended for large FP-gene correlation runs.
