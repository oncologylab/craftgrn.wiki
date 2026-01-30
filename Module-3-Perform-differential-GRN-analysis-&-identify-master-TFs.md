# Step 3: Differential GRN analysis and topic modeling

This page documents Step 3 of the current pipeline: differential link
computation, filtering with automatic QC, and topic modeling.

---

## What this step does
1. Compute differential links across conditions with `find_differential_links()`.
2. Apply filtering and QC (default `qc = TRUE`).
3. Run topic modeling and generate condition-level plots.

---

## Quick start (Step 3 only)
```r
diff_links <- find_differential_links(active_links, qc = TRUE)

# Model selection metrics, then topic modeling
run_model_selection(diff_links)
run_topic_model(diff_links)

# Condition-level visualizations
run_condition_heatmap(diff_links)
run_condition_pathway(diff_links)
run_condition_grn_plot(diff_links)
run_custom_grn_plot(diff_links)
```

---

## Outputs (summary)
- differential link tables per contrast
- filtered links with QC annotations
- topic model outputs and condition-level visualizations

## Notes
- `find_differential_links()` wraps `run_links_deltas_driver()` and
  `filter_links_deltas_bulk()` internally.
- `run_model_selection()` computes metrics; plots are optional if enabled.
