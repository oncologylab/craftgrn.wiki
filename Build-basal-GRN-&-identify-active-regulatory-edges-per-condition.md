Assemble a dataset‑specific **basal** TF→(enhancer/peak)→gene network, then “light” (activate) edges **per condition** using thresholds on TF expression, footprint score, and link score. Produces per‑condition link tables and an index for downstream contrasts.

---

## Contents
- [What this step does](#what-this-step-does)
- [Inputs & prerequisites](#inputs--prerequisites)
- [Schematic](#schematic)
- [Quick start](#quick-start-exact-commands)
- [Outputs](#outputs)
- [How lighting works](#how-lighting-works)
- [Recommended parameters](#recommended-parameters)
- [Quality checks](#quality-checks)
- [Common issues](#common-issues)
- [API surface](#api-surface)
- [File naming summary](#file-naming-summary)
- [Changelog](#changelog)

---

## What this step does

1. **Basal network assembly** — collapse correlation‑kept footprint→gene pairs into a TF→peak→gene edge list, carrying both **gene‑correlation stats** and **TF–footprint stats** per edge.
2. **Condition lighting** — for each condition/label, combine **footprint score**, **TF expression**, and **gene expression** to compute a **link score** and an **active flag**, yielding condition‑specific link tables.

This stage is **condition‑aware** but **model‑free** (purely data‑driven thresholds).

> Upstream requirements: completed *Predict TF binding sites* and *Connect TF‑occupied enhancers to target genes* (ATAC→gene and FP→gene correlations).

---

## Inputs & prerequisites

- `fp_res$fp_gene_corr_kept` — footprint→gene pairs that passed FDR and |r| cutoffs.
  - Must include: `fp_peak`, `tfs`, `gene_key`, `r_fp`, `p_fp`, `p_adj_fp`, `n_fp`.
- `strict_set` — working dataset bundle from previous steps, containing:
  - `fp_annotation` mapping `fp_peak` ⇄ `atac_peak`, with `tfs`, `motifs`, and TF–FP correlation stats (`corr_fp_tf_r`, `corr_fp_tf_p`, `corr_fp_tf_p_adj`).
  - `fp_score` (rows: `peak_ID`; columns: matched samples), `rna` (HGNC/ENSEMBL + samples),
    and `sample_metadata_used` with an `id` column and a label field (e.g., `strict_match_rna`).
- Thresholds (from your YAML or environment): `link_score_threshold`, `fp_score_threshold`, `threshold_tf_expr`.

---

## Schematic

![Basal GRN assembly schematic](https://github.com/oncologylab/episcope/raw/main/figures/build_basal_grn.png)

![Condition lighting overview](https://github.com/oncologylab/episcope/raw/main/figures/light_condition_grn.png)

---

## Quick start

```r
# Step 3. Build basal GRN & identify active regulatory edges per condition ----

# Basal edges (condition-agnostic scaffold)
basal <- make_basal_links(
  fp_gene_corr_kept = fp_res$fp_gene_corr_kept,
  fp_annotation     = strict_set$fp_annotation,
  out_dir           = lighting_folder,
  prefix            = "lighting"
)

# Light edges per condition/label
light_by_condition(
  ds          = strict_set,
  basal_links = basal,
  out_dir     = lighting_folder,
  prefix      = "lighting",
  label_col   = "strict_match_rna",
  link_score_threshold = link_score_threshold,
  fp_score_threshold   = fp_score_threshold,
  tf_expr_threshold    = threshold_tf_expr,
  use_parallel = TRUE,
  workers = 4
)
```

---

## Outputs

**Basal**
- `{prefix}_overall_tf_gene_links.csv` — one row per `(TF, gene_key, peak_ID)` with:
  - `edge_weight` (initialized to `1` and later re‑normalized during lighting)
  - Gene evidence: `r_gene`, `p_gene`, `p_adj_gene`, `n_used_tf`
  - TF–FP evidence: `r_tf`, `p_tf`, `p_adj_tf`, `motif`

**Per condition**
- `{prefix}_cond-{label}_tf_gene_links.csv` — link table with per‑condition columns:
  - `fp_score`, `tf_expr`, `gene_expr`, `link_score`, `active_link` (+ all basal fields)
- `{prefix}_per_condition_index.csv` — label → row count manifest for quick navigation.

---

## How lighting works

For each **condition label** defined by `label_col` (e.g., `strict_match_rna`):

1. Join basal links with condition‑specific **footprint score** (`fp_score`), **TF expression** (`tf_expr`), and **gene expression** (`gene_expr`). Missing values are set to 0.
2. **Normalize edge weights** within each `(peak_ID, gene_key)` fan using non‑negative TF expression to apportion multi‑TF fans:
   - `edge_weight = max(tf_expr, 0) / sum_{TF in fan} max(tf_expr, 0)` (0 if denominator is 0).
3. Compute **link score** as the signed correlation to gene scaled by footprint strength:
   - `link_score = r_gene × fp_score`.
4. Flag **active_link** if all hold:
   - `fp_score ≥ fp_score_threshold`
   - `|link_score| ≥ link_score_threshold`
   - `tf_expr ≥ tf_expr_threshold`

This yields a sparse, condition‑specific network without changing basal evidence fields.

---

## Recommended parameters

| Parameter               | Typical value | Notes |
|---|---:|---|
| `fp_score_threshold`    | ≥ 1           | Avoid weak/noisy footprints. Scale = your FP normalization. |
| `tf_expr_threshold`     | ≥ 10          | Ensures TF is expressed; scale depends on your RNA normalization. |
| `link_score_threshold`  | > 0           | Raise to tighten active edges; zero keeps sign‑only gating. |
| `label_col`             | `strict_match_rna` | Uses strict replicate consensus; swap for broader pooling (e.g., `cell_stress_type`). |
| `workers`               | available cores/2 | Parallelize across labels; memory‑aware. |

> Thresholds are typically externalized to YAML and loaded by your `load_episcope_config()` helper.

---

## Quality checks

- **Row sync:** `TF`, `gene_key`, and `peak_ID` triplets in basal tables must be unique.
- **Sample overlap:** `strict_set$fp_score`, `strict_set$rna`, and `sample_metadata_used$id` share the same sample IDs.
- **Counts sanity:** `{prefix}_per_condition_index.csv` should reflect total rows emitted per label.
- **Edge density:** If too sparse or too dense, tune the three thresholds above.

---

## Common issues

- **Empty condition outputs.** Usually due to too‑strict thresholds or missing sample IDs. Relax thresholds and verify `label_col` exists in `sample_metadata_used`.
- **All `fp_score` near zero.** Check that upstream **quantile normalization** was applied on aligned footprints and that the correct matrix is being used.
- **Unexpected negatives in `link_score`.** Negative `r_gene` is allowed (putative repression). If undesired, filter by `r_gene > 0` before lighting.
- **Many duplicated `(TF, gene_key, peak_ID)` rows.** Ensure basal construction used `.distinct()` and that `fp_annotation` does not contain duplicated TF–peak pairs.

---

## API surface

- `make_basal_links(fp_gene_corr_kept, fp_annotation, out_dir, prefix)` → basal edge table (CSV written + tibble returned).
- `light_by_condition(ds, basal_links, out_dir, prefix, label_col, link_score_threshold, fp_score_threshold, tf_expr_threshold, use_parallel, workers)` → per‑condition CSVs + index tibble (also written).

---

## File naming summary

- **Basal GRN**: `{prefix}_overall_tf_gene_links.csv`  
- **Per‑condition links**: `{prefix}_cond-{label}_tf_gene_links.csv`  
- **Per‑condition index**: `{prefix}_per_condition_index.csv`

---

## Changelog

- **2025‑11‑10** — Consolidated basal assembly and condition lighting into a single page; clarified link‑score definition, edge‑weight normalization, and outputs. Removed legacy perturbation‑validation section from this step.