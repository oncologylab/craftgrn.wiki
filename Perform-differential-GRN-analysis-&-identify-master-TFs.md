This quick-start guide shows how to compute cond1 - cond2 differential TF->gene links, filter by multi-evidence rules, annotate topics with LDA, and rank master TFs.

---

## TL;DR (single contrast)

```r
# Inputs: two per-condition link CSVs with columns:
# tf, gene_key, peak_id, link_score, link_sign (+/-), optional: fp_bed_score, tf_expr, gene_expr, r_gene, r_tf

delta <- episcope::compare_links_two_conditions(
  "cond1_links.csv", "cond2_links.csv",
  cond1_name = "stress", cond2_name = "ctrl",
  clean_names = FALSE, dedupe = TRUE, sign_policy = "error", pseudocount = 1
)

filtered <- episcope::filter_links_deltas(
  delta,
  gene_expr_min = 4, tf_expr_min = 4, fp_min = 4, link_min = 2, abs_delta_min = 2,
  apply_de_gene = TRUE, de_gene_log2_abs_min = 1,
  enforce_link_expr_sign = TRUE, expr_dir_col = "log2FC_gene_expr"
)

annotated <- episcope::annotate_links_with_lda_topic(
  filtered, K = 20, which = "abs", min_df = 2, gamma_cutoff = 0.2, seed = 1
)

summary <- episcope::summarize_lda_annotations(
  annotated, edge_filter_min = 2, use_tf_r_weight = TRUE
)

invisible(episcope::plot_from_summary_bulk(
  summary_csvs = c("stress_vs_ctrl_delta_links_filtered_lda_K20_summary.csv")
))
```

---

## Bulk over many contrasts

Make a specs tibble with 1 row per contrast:

```
cond1_label,cond2_label,cond1_source,cond2_source,cond1_name,cond2_name,out_file
stress_A,ctrl_A,/path/links_stress_A.csv,/path/links_ctrl_A.csv,stress_A,ctrl_A,/path/stress_A_vs_ctrl_A_delta_links.csv
```

Then:

```r
invisible(episcope::compare_links_bulk(specs, parallel = TRUE, plan = "multisession", workers = 20))

delta_csvs <- specs$out_file
bulk_filter <- episcope::filter_links_deltas_bulk(
  delta_csvs,
  gene_expr_min = 4, tf_expr_min = 4, fp_min = 4, link_min = 2, abs_delta_min = 2,
  apply_de_gene = TRUE, de_gene_log2_abs_min = 1,
  enforce_link_expr_sign = TRUE, expr_dir_col = "log2FC_gene_expr",
  parallel = TRUE, workers = 20
)
filtered_csvs <- bulk_filter$filtered_paths

lda_out <- episcope::annotate_links_with_lda_topic_bulk(
  filtered_csvs, K = 20, which = "abs", min_df = 2,
  gamma_cutoff = 0.2, parallel = TRUE, workers = 20, seed = 1
)
annotated_csvs <- lda_out$assigned_paths

sum_out <- episcope::summarize_lda_annotations_bulk(
  annotated_csvs,
  edge_filter_min = 2, use_tf_r_weight = TRUE,
  parallel = TRUE, workers = 20
)
summary_csvs <- sum_out$summary_paths

episcope::plot_from_summary_bulk(
  summary_csvs,
  top_tf_per_topic = 20,
  parallel = TRUE, workers = 20, color_sigma = 2
)
```

---

## Outputs

- *_delta_links.csv - differential table (per contrast)
- *_delta_links_filtered.csv - evidence-filtered edges
- *_delta_links_filtered_lda_K{K}.csv - LDA-annotated edges
- *_delta_links_filtered_lda_K{K}_summary.csv - per-topic TF summaries and hub metrics
- PDFs: _bubble_byExpr_(activate|repress|nocancel).pdf, .tf_hubs(_activate|_repress|_noncancel).pdf

---

## Notes

- Sign policy: activator +, repressor -. Summary step is strict about sign consistency.
- Thresholds: start with gene_expr_min=tf_expr_min=4, fp_min=4, link_min=2, abs_delta_min=2; tune per dataset.
- DE gate (optional): |log2FC| >= 1 to require gene change consistency.
- Reproducibility: set seed in LDA; filenames capture K/which/gamma_cutoff.
