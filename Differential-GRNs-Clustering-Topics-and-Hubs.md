> **Scope:** Compute differential TF→gene networks between two conditions, filter by evidence, cluster edges, learn latent topics (LDA), and rank TF hubs within topics.

This page documents the differential GRN workflow with precise APIs, consistent parameter names, and example code. It follows your current logic (delta from a *single comparison table or two per‑condition tables*, strict sign handling, evidence filters, topic modeling on edge matrices, and HITS/degree‑based hub scoring), but tightens naming and organization for clarity.

![Differential GRN pipeline](https://github.com/oncologylab/episcope/raw/main/figures/compare_grn.png)

---

## TL;DR — One‑liner pipeline

```r
# Inputs: either two per-condition link tables or a single comparison CSV
D   <- grn_diff_compare(cond1, cond2, cond1_name="str", cond2_name="ctrl",
                        quantile_normalize = TRUE)

Df  <- grn_diff_filter(D,
                       gene_expr_min=4, tf_expr_min=4, fp_min=4, link_min=2,
                       link_delta_min=2,
                       de_gene_log2_abs_min=1, apply_de_gene=TRUE,
                       enforce_link_expr_sign=TRUE)

# Optional structure before topics (graph-based TF clusters)
TFcl <- grn_cluster_edges(Df, min_abs_for_edges=1)

# Topics (LDA over |delta_edge| per TF document)
Da  <- grn_topics_fit(Df, K=20, which="abs", gamma_cutoff=0.20, multi_sep=";")

# Per-topic hub ranking (HITS with fallback to out-degree)
Hs  <- grn_hubs_rank(Da, edge_delta_min=0.25)
```

---

## Data model (columns)

All functions assume **TF–gene–peak** keys and harmonized columns:
- **IDs:** `tf`, `gene_key`, `peak_id`
- **Per-condition metrics (suffixed):** `link_score_*`, `link_sign_*`, `fp_bed_score_*`, `tf_expr_*`, `gene_expr_*`, `active_*`, `r_tf_*`
- **Deltas (cond1 − cond2):** `delta_link_score`, `delta_fp_bed_score`, `delta_tf_expr`, `delta_gene_expr`
- **Log2FC:** `log2FC_tf_expr`, `log2FC_gene_expr`
- **LDA topics:** `LDA_K{K}_topic` (semicolon‑separated multi‑topics)

> If `link_sign_*` are absent, sign is derived from correlation or `link_score` sign; `link_score` is then converted to **magnitude** and sign stored separately (`+`/`−`).

---

## API

### 1) Differential network

#### `grn_diff_compare()`
Compute deltas between two conditions. Wraps your `compare_links_two_conditions()` with a compact, consistent interface.

**Signature**
```r
grn_diff_compare(
  cond1, cond2,
  cond1_name = NULL, cond2_name = NULL,
  strict = TRUE,
  dedupe = TRUE, dedupe_method = c("max_link_score","first"),
  sign_policy = c("error","prefer_cond1","prefer_max_magnitude","drop"),
  quantile_normalize = TRUE,
  qn_fields = c("link_score","fp_bed_score"),
  qn_id_col = "peak_id",
  qn_tie_method = c("average","first"),
  pseudocount = 1,
  verbose = TRUE
)
```

**Key behavior**
- **Delta definition:** `cond1 − cond2` (e.g., stress − control).
- **Two‑sample QN** (optional) happens **before** dedupe and sign reconciliation.
- **Strict sign check:** requires consistent `link_sign_*` or reconciles per `sign_policy`.
- Returns a tibble with per‑condition metrics, deltas, and `log2FC_*` columns.

**Drop‑in:** identical results to your current `compare_links_two_conditions()`.

---

### 2) Evidence‑based filtering

#### `grn_diff_filter()`
Multi‑criterion filter with optional DE gates and sign‑consistency check.

**Signature**
```r
grn_diff_filter(
  x,
  gene_expr_min = 4, tf_expr_min = 4, fp_min = 4, link_min = 2,
  link_delta_min = 2,
  apply_de_gene = FALSE, de_gene_log2_abs_min = NULL,
  apply_de_tf   = FALSE, de_tf_log2_abs_min   = NULL,
  enforce_link_expr_sign = TRUE,
  expr_dir_col = "log2FC_gene_expr",
  save_csv = FALSE, out_file = NULL,
  verbose = TRUE
)
```

**Logic** (AND across criteria):
- ≥1 condition passes **expression** (`tf_expr_*`, `gene_expr_*`) and **footprint** (`fp_bed_score_*`) and **link** (`link_score_*`) thresholds.
- |`delta_link_score`| ≥ `link_delta_min`.
- Optional **DE gates**: |`log2FC_gene_expr`| and/or |`log2FC_tf_expr`| ≥ thresholds.
- **Sign consistency** (optional): oriented by `link_sign_*` (activator/repressor) vs. gene change direction.

**Bulk**: `grn_diff_filter_bulk(delta_csvs, ...)` mirrors your existing bulk driver with manifest outputs.

---

### 3) Graph clustering (pre‑topic structure; optional)

#### `grn_cluster_edges()`
Graph‑based TF community labels via Louvain on a bipartite TF–gene graph (edge weight = |delta|).

**Signature**
```r
grn_cluster_edges(
  edges_df,
  min_abs_for_edges = 1,
  lda_tf_expr_threshold = 4,
  lda_gene_expr_threshold = 4
)
```
**Returns**: tibble `TF, cluster_lab` (`C1`, `C2`, …; `C0` if unassigned).

---

### 4) Topic modeling (LDA)

#### `grn_topics_fit()`
Annotate each edge row with multi‑topic TF assignments from LDA fitted on TF‑by‑gene/edge weights.

**Signature**
```r
grn_topics_fit(
  x,
  K = 20,
  which = c("abs","gain","loss"),
  min_df = 2,
  method = c("VEM","Gibbs"),
  seed = 1,
  gamma_cutoff = 0.20,
  multi_sep = ";",
  save_csv = TRUE,
  out_file = NULL,
  verbose = TRUE
)
```

**Behavior**
- **Document = TF**; term weights from `|delta_link_score|` (or gain/loss only).
- Multi‑topic assignment per TF using `gamma_cutoff`; stored in `LDA_K{K}_topic` (semicolon‑separated).
- Bulk mode: `grn_topics_fit_bulk(filtered_csvs, ...)` with manifest.

**Link to wiki page:** see extended notes and examples here → <https://github.com/oncologylab/episcope/wiki/topic_model_grn>

---

### 5) Topic‑aware TF hubs

#### `grn_hubs_rank()`
Summarize per‑topic TF activity and compute **hub scores** (HITS hub centrality with fallback to out‑degree).

**Signature**
```r
grn_hubs_rank(
  x,
  topic_col = NULL,       # auto-detect: ^LDA_K\\d+_topic$
  multi_sep = ";",
  edge_delta_min = 0.25,  # filter |delta| before aggregation
  use_tf_r_weight = FALSE,
  tf_r_col = NULL,        # e.g., "r_tf_ctrl" or "r_tf_str"
  save_csv = TRUE, out_file = NULL,
  verbose = TRUE
)
```

**Outputs** (per TF × topic):
- `tf_delta_sum` (oriented by strict regulatory sign), `tf_delta_sum_{activate,repress}`, absolute counterparts, counts (`tf_n_links_*`).
- `tf_expr_max`, `tf_log2_fc` (from per‑condition columns when available).
- `tf_hits_hub` ∈ [0,1] within topic (HITS hub score; fallback to normalized out‑degree if HITS is degenerate).
- Topic‑level stats: `topic_mean_abs_delta`, `topic_n_TFs`, `topic_n_links`, `topic_rank`.

**Bulk**: `grn_hubs_rank_bulk(annotated_csvs, ...)` writes `*_summary.csv` per input with a manifest.

---

## Consistent parameter names (old → new)

| Old name / pattern                          | New (concise & consistent)         |
|---------------------------------------------|------------------------------------|
| `abs_delta_min`                              | `link_delta_min`                   |
| `apply_de_gene`, `de_gene_log2_abs_min`      | same (kept as‑is)                  |
| `apply_de_tf`, `de_tf_log2_abs_min`          | same                               |
| `edge_filter_min` (plots/summaries)          | `edge_delta_min`                   |
| `topic` column auto‑detect                   | `topic_col` (with auto if NULL)    |
| `K` (topics)                                 | `K` (unchanged; standard in LDA)   |
| `gamma_cutoff`                               | same                               |
| `min_abs_for_edges` (Louvain)                | same                               |

---

## Examples

### A. Differential + filter + topics + hubs (single contrast)

```r
D <- grn_diff_compare(
  "aspc1_str_links.csv", "aspc1_ctrl_links.csv",
  cond1_name="str", cond2_name="ctrl",
  quantile_normalize=TRUE
)

Df <- grn_diff_filter(
  D, gene_expr_min=4, tf_expr_min=4, fp_min=4, link_min=2,
  link_delta_min=2, apply_de_gene=TRUE, de_gene_log2_abs_min=1,
  enforce_link_expr_sign=TRUE
)

Da <- grn_topics_fit(Df, K=20, which="abs", gamma_cutoff=0.2)

Hs <- grn_hubs_rank(Da, edge_delta_min=0.25)
```

### B. Bulk drivers with manifests

```r
# After building specs via your index helper
cmp <- compare_links_bulk(specs, quantile_normalize=TRUE)
delta_csvs <- vapply(cmp, function(x) attr(x, "out_file"), character(1))  # or specs$out_file

# Filter many delta CSVs
fil <- grn_diff_filter_bulk(
  delta_csvs,
  gene_expr_min=4, tf_expr_min=4, fp_min=4, link_min=2, link_delta_min=2,
  apply_de_gene=TRUE, de_gene_log2_abs_min=1,
  enforce_link_expr_sign=TRUE,
  parallel=TRUE, workers=20
)
filtered_csvs <- fil$filtered_paths

# LDA topics in bulk
lda <- grn_topics_fit_bulk(filtered_csvs, K=20, which="abs",
                           gamma_cutoff=0.2, parallel=TRUE, workers=20)
annotated_csvs <- lda$assigned_paths

# Topic hubs summary (per file)
sumr <- grn_hubs_rank_bulk(annotated_csvs, edge_delta_min=0.25,
                           parallel=TRUE, workers=20)
summary_csvs <- sumr$summary_paths
```

---

## Notes & pitfalls

- **Sign correctness dominates**: make sure `link_sign_*` reflect biology (activator vs repressor). The pipeline **orients** deltas by this sign when aggregating.
- **Quantile normalization** is rank‑preserving within condition and happens **before** dedupe; this matches your current implementation and stabilizes delta magnitudes.
- **Multi‑topic TFs**: `gamma_cutoff` controls how broad a TF’s topic membership is. For sparse edges, raise the cutoff; for promiscuous TFs, lower it.
- **HITS fallback**: if HITS degenerates (e.g., sinks), the code falls back to normalized out‑degree to keep hub ranking informative.
- **Reproducibility**: set `seed` in `grn_topics_fit()`; record `K`, `which`, and `gamma_cutoff` in downstream filenames/manifests.

---

## File artifacts

- `*_delta_links.csv` — output of `grn_diff_compare()` (or your existing driver).
- `*_delta_links_filtered.csv` — output of `grn_diff_filter()`/bulk.
- `*_delta_links_filtered_lda_K{K}.csv` — output of `grn_topics_fit()`/bulk.
- `*_summary.csv` — output of `grn_hubs_rank()`/bulk (TF×topic hub tables).
- Plots (optional; from your plotting utilities) can be driven off the `*_summary.csv` files.

---

## See also

- Extended topic modeling page: <https://github.com/oncologylab/episcope/wiki/topic_model_grn>
- Figures directory (used above): `figures/compare_grn.png`
