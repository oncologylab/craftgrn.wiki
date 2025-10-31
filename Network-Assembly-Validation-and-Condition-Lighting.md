This page documents the final three steps that turn correlation‑screened links into a **condition‑aware gene regulatory network (GRN)** and benchmark it against **TF perturbation datasets**.

**Functions (public API style):**

- `build_basal_grn()` – assemble a dataset‑specific **basal** TF→(enhancer/peak)→gene network from correlation‑kept pairs.
- `validate_grn_perturbation()` – evaluate GRN edges using KO/KD/OE datasets stored in a compact **SQLite** database.
- `light_condition_grn()` – “light up” active edges **per condition** using footprint strength and TF/gene expression (replicate pooling or strict replicate consensus).

> See also: upstream correlation stage in **Correlation‑Based Refinement** (ATAC→gene, FP→gene).

---

## 1) Build the basal GRN: `build_basal_grn()`

**Purpose.** Collapse per‑peak correlations into a TF→gene edge list with per‑edge evidence carried along (peak, motif, TF–FP stats; gene correlation stats). The basal GRN is *condition‑agnostic* and serves as the scaffold for condition lighting.

![Basal GRN assembly schematic](https://github.com/oncologylab/episcope/raw/main/figures/build_basal_grn.png)

### Inputs
- `fp_gene_corr_kept` — table of footprint‑to‑gene pairs that passed multiple‑testing and |r| cutoffs (from the FP→gene correlation step).
  - Required columns: `fp_peak` (peak_ID), `tfs` (TF symbol), `gene_key` (HGNC/ENSG), `r_fp`, `p_fp`, `p_adj_fp`, `n_fp`.
- `fp_annotation` — per‑footprint metadata aligned to ATAC peaks.
  - Expected columns: `fp_peak`, `tfs`, `motifs`, `corr_fp_tf_r`, `corr_fp_tf_p`, `corr_fp_tf_p_adj`.
- `out_dir`, `prefix` — output location and filename stem.

### Outputs
CSV: `{prefix}_overall_tf_gene_links.csv` with one row per **(TF, gene_key, peak_ID)** carrying:

- `edge_weight` (initialized to `1`; later re‑normalized per condition)
- Gene‑level correlation evidence: `r_gene`, `p_gene`, `p_adj_gene`, `n_used_tf`
- TF–FP evidence: `r_tf`, `p_tf`, `p_adj_tf`, `motif`

### Example (R)

```r
# Build basal (condition-agnostic) edges
basal <- build_basal_grn(
  fp_gene_corr_kept = fp_res$fp_gene_corr_kept,
  fp_annotation     = strict_set$fp_annotation,
  out_dir           = "inst/extdata/lighting_strict",
  prefix            = "lighting"
)
```

> **Implementation note.** In the current codebase this is provided by `make_basal_links()`; in docs we refer to it as `build_basal_grn()` for clarity/consistency.

---

## 2) Validate against perturbation data: `validate_grn_perturbation()`

**Purpose.** Check whether predicted targets of a TF **shift in the expected direction** following TF knockdown/knockout (negative control) or overexpression/CRISPRa (positive control). Backed by a small, reproducible **SQLite** database constructed from public DE results.

![Validation flow using perturbation DB](https://github.com/oncologylab/episcope/raw/main/figures/validate_grn_perturbation.png)

### Two parts

**A. Build / update the SQLite database (once):**
- `init_perturbation_db(db)` – create tables.
- `ingest_tf_dir(base_dir, db)` – auto‑ingest per‑dataset CSVs (`*_counts.csv` + `*_metadata.csv` **or** `*_results.csv`).
    - Robust ID standardization: HGNC/ENSEMBL repair, version stripping, alias fallback.
    - DE engines: **DESeq2** (counts) or **limma‑voom/limma‑trend** (pre‑normalized), with volcano/hist quick‑checks saved alongside inputs.
- Convenience readers: `db_list_datasets()`, `db_query_perturbation()`.

**B. Run validation on your GRN:**
- `validate_all_pairs(cfg, predicted_grn)` – batch validation for all (TF, subtype) pairs available in DB.
  - Produces **per‑gene signed effects** tables and **publication‑style plots** (e.g., gene‑level bar panels).

### Expected agreement rule (per gene)
Let `r_gene` be the FP→gene correlation sign. For a **KD/KO/CRISPRi**, *activator* targets (r>0) should **down‑regulate** (negative log2FC), *repressor* targets (r<0) should **up‑regulate** (positive log2FC). For **OE/CRISPRa**, the direction flips. We score a **signed effect** as:
```
signed_effect = log2FC * sign(r_gene) * sign(perturbation)
```
and summarize per TF.

### Minimal usage (R)

```r
# 1) Build DB (do once)
init_perturbation_db("tf_perturb.db")
ingest_tf_dir(base_dir = "inst/extdata/tf_pertubation_input", db_path = "tf_perturb.db")

# 2) Validate GRN (B-panel gene bars per TF/subtype)
cfg <- list(
  db_path   = "tf_perturb.db",
  out_dir   = "inst/extdata/tf_pertubation_output_fp_gene_p_adj_0.01",
  seed      = 42,
  tfs_in_db = NULL
)
predicted_grn <- readr::read_csv("inst/extdata/lighting/lighting_overall_tf_gene_links.csv")
predicted_grn$TF    <- predicted_grn$tfs
predicted_grn$r_gene<- predicted_grn$r_fp
validate_all_pairs(cfg, predicted_grn %>% dplyr::filter(p_adj_fp < 0.01))
```

> **Implementation note.** The public name `validate_grn_perturbation()` maps to the current driver `validate_all_pairs()` plus helpers (`run_perturbation_validation_plot()`, etc.).

---

## 3) Light edges by condition: `light_condition_grn()`

**Purpose.** Convert the basal GRN into **condition‑specific networks** by combining (i) TF expression, (ii) footprint score at the peak, and (iii) gene expression into a **link score** and **active flag** for each condition/replicate label.

### Inputs
- `ds` — the dataset bundle with matrices and metadata:
  - `fp_score` (rows: `peak_ID`; cols: samples), `rna` (HGNC/ENSG + samples),
  - `sample_metadata_used` with an `id` column and a label field (e.g., `strict_match_rna`).
- `basal_links` — output from `build_basal_grn()`.
- Thresholds: `link_score_threshold`, `fp_score_threshold`, `tf_expr_threshold`.
- Labeling: `label_col` selects grouping (`"strict_match_rna"` or `"cell_stress_type"`).
- Parallelism: `use_parallel`, `workers`.

### Scoring logic (per condition)
For each **condition label**:
1. Join basal links with condition‑specific **FP score** (`fp_score`), **TF expression** (`tf_expr`), and **gene expression** (`gene_expr`) and fill missing with 0.
2. Compute normalized **edge_weight** within each (peak_ID, gene_key) fan using non‑negative TF expression (soft allocation).
3. Compute **link_score = r_gene × fp_score** (gene‑correlation sign modulated by footprint strength).  
4. Flag **active_link** if:  
   `fp_score ≥ fp_score_threshold` **and** `|link_score| ≥ link_score_threshold` **and** `tf_expr ≥ tf_expr_threshold`.

Writes one CSV per condition:
```
{prefix}_cond-{label}_tf_gene_links.csv
```
and an index:
```
{prefix}_per_condition_index.csv
```

### Example (R)

```r
light_condition_grn(
  ds          = strict_set,
  basal_links = basal,
  out_dir     = "inst/extdata/lighting_strict",
  prefix      = "lighting",
  label_col   = "strict_match_rna",
  link_score_threshold = link_score_threshold,
  fp_score_threshold   = fp_score_threshold,
  tf_expr_threshold    = threshold_tf_expr,
  use_parallel = TRUE,
  workers = 4
)
```

> **Implementation note.** In the current code this is provided by `light_by_condition()`; we refer to the API as `light_condition_grn()` in user‑facing docs.

---

## Parameter recommendations

| Stage | Key parameter | Typical value | Notes |
|---|---|---:|---|
| Basal | none (edge_weight init) | `1` | Re‑normalized per condition; keep simple at build time. |
| Lighting | `fp_score_threshold` | `≥ 1` | Avoid weak/noisy footprints. |
| Lighting | `tf_expr_threshold` | `≥ 10` | Ensures TF is expressed. Scale depends on your RNA normalization. |
| Lighting | `link_score_threshold` | `> 0` | Increase to tighten active edges. |
| Validation | DE filtering | none | The pipeline uses the full DE universe and per‑gene p‑values in plots; adjust external filters as needed. |

---

## File naming summary

- **Basal GRN**: `{prefix}_overall_tf_gene_links.csv`
- **Per‑condition links**: `{prefix}_cond-{label}_tf_gene_links.csv`
- **Per‑condition index**: `{prefix}_per_condition_index.csv`
- **Validation outputs** (per TF/subtype):
  - Plots: `{TF}_{Subtype}_{Perturbation}_{GSE}_B_gene_bars_all.pdf`
  - Tables: `{TF}_{Subtype}_{Perturbation}_{GSE}__per_gene.tsv`
  - Batch manifest: `ALL__pdf_manifest.tsv`, `ALL__per_gene.tsv`

---

## FAQs / Notes

- **HGNC vs ENSEMBL.** All stages accept either; IDs are harmonized upstream. Prefer HGNC for readability in figures; keep ENSEMBL alongside for stable joins.
- **Multiple peaks per gene.** The basal table preserves **per‑peak** granularity; lighting normalizes edge weights within (peak_ID, gene_key) to apportion multi‑peak fans.
- **Replicates.** Use `label_col = "strict_match_rna"` for strict replicate consensus; or a broader label (e.g., `cell_stress_type`) to pool replicates by condition.
- **Speed.** All heavy per‑pair computations are parallel‑ready (future/furrr). Increase `workers` only as far as memory/cores allow.

---

## See also

- **Upstream step:** *Correlation‑Based Refinement* (ATAC→gene and FP→gene).  
- **Function reference:** [`build_basal_grn` wiki page](https://github.com/oncologylab/episcope/wiki/Network-Assembly-Validation-and-Condition-Lighting).

