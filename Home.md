Welcome to the episcope wiki!
# load_footprints

> **Goal.** Import footprint scores and annotations from mainstream pipelines (fp-tools, TOBIAS), harmonize identifiers, **align motif-redundant footprints to consensus sites**, and apply footprint **signal correction + peak-wise quantile normalization** to prepare inputs for episcope’s ATAC–RNA GRN pipeline.

---

## Figure
![alt](![Footprint alignment and correction workflow](https://github.com/oncologylab/episcope/blob/main/figures/footprint-alignment.png))

```markdown
![Footprint alignment and correction workflow](https://github.com/oncologylab/episcope/blob/main/figures/footprint-alignment.png)
```

(Use the provided illustration to show how multiple motif-redundant footprint calls collapse to a consensus per site, followed by normalization.)

---

## What this module does

1. **Ingest** footprint *scores*, *bound flags*, and *annotations* exported by **fp-tools** or **TOBIAS** (see supported formats below).
2. **Validate & harmonize** column names and required fields; map legacy columns to episcope’s schema.
3. **Align motif-redundant footprints** to a **consensus footprint ID** per site (within each ATAC peak), using similarity of score vectors and a small genomic tolerance around the signal midpoint.
4. **Broadcast aligned IDs** back to all tables so that `fp_score`, `fp_bound`, and `fp_annotation` stay row-synchronized.
5. **Correct footprint intensities** (depth/bias) and **quantile-normalize by unique `peak_ID`**, then broadcast normalized values to all duplicate rows.
6. Emit tidy, analysis-ready tibbles for downstream TF assignment, prior building, and GRN construction.

---

## Inputs

### Supported sources (mainstream only)

- **fp-tools** (recommended): <https://github.com/oncologylab/fptools>  
  - native outputs of `fp_tools` (corrected score bigWigs summarized on motif/peak sets)
- **TOBIAS** (backward compatible): <https://github.com/loosolab/TOBIAS>  
  - `ScoreBigwig` / `BINDetect` derived tables

> **Note.** Arbitrary/custom formats are not supported here. Convert to one of the two sources above.

### Required files (per motif database)

- **Footprint score table** (`fp_score`):  
  - columns: `peak_ID`, then one column per sample (numeric)
- **Footprint bound table** (`fp_bound`):  
  - columns: `peak_ID`, then one column per sample (integer 0/1)
- **Footprint annotation table** (`fp_annotation`):  
  - columns (min): `fp_peak`, `atac_peak`, `motifs` (or equivalent legacy names)  
  - property: **1:1 mapping** of `fp_peak` → `atac_peak`
- (Optional) **Manifest** with file paths and counts per motif (used by the alignment step)

### Required consistency

- Sample columns must be present and consistently named across `fp_score` / `fp_bound`.  
- Each `fp_peak` must map to exactly one `atac_peak` (enforced during alignment).  
- Genomic coordinates must be parsable from `peak_ID` as `chr:start-end` (common for both fp-tools and TOBIAS exports).

---

## Outputs

`load_footprints()` returns a list of tibbles:

- `fp_score` — footprint scores, **aligned & normalized**, one row per consensus `peak_ID`
- `fp_bound` — footprint bound flags (0/1), aligned to the same `peak_ID` set
- `fp_annotation` — original annotation table (row order preserved), with updated `fp_peak`
- `id_map` — mapping of legacy → consensus IDs with group sizes and `atac_peak`

All outputs are row-synchronized according to `fp_annotation` to ensure consistent joins downstream.

---

## Quick start (typical use)

```r
library(episcope)

fp <- load_footprints(
  score_path      = "inst/extdata/fp/score_table.csv.gz",
  bound_path      = "inst/extdata/fp/bound_table.csv.gz",
  annot_path      = "inst/extdata/fp/annotation_table.csv.gz",
  source          = c("fptools", "tobias"),   # choose one
  align           = TRUE,                     # run motif-redundant alignment
  correct_signal  = TRUE,                     # run bias/depth correction
  quantile_norm   = TRUE,                     # unique-peak quantile normalization
  mid_slop        = 10L,                      # bp tolerance around midpoint
  round_digits    = 1L,                       # signature rounding for score vectors
  score_match_pct = 0.80,                     # fraction of sample-columns that must match
  tie_method      = c("average","first")      # for quantile normalization
)

# Access tables
fp$fp_score
fp$fp_bound
fp$fp_annotation
fp$id_map
```

---

## Detailed workflow

### 1) Ingestion & schema harmonization

- Detect source (`fptools` vs `tobias`) and remap legacy columns to:
  - `fp_score`: `peak_ID`, `<sample_1>`, `<sample_2>`, …
  - `fp_bound`: `peak_ID`, `<sample_1>`, `<sample_2>`, …
  - `fp_annotation`: `fp_peak`, `atac_peak`, `motifs`
- Coerce types: scores to `numeric`, bound flags to `integer`.

### 2) Motif-redundant alignment → **consensus footprints**

Many motifs (subfamilies/variants) are scored over the **same physical footprint**.  
We collapse those to a single **consensus `peak_ID`** per site by:

- Rounding each sample’s score (e.g., to **1 decimal**) to form a *signature* vector.
- Within each **ATAC peak** (and chromosome), grouping footprint rows whose signature vectors match in at least **`score_match_pct`** of samples (e.g., **80%**).
- Merging rows whose midpoints fall within **`mid_slop`** bp into a connected component.
- Assigning a **new `peak_ID`** (`chr:new_start-new_end`) to the merged component.

**Outputs updated in place:**  
`fp_score$peak_ID`, `fp_bound$peak_ID`, and `fp_annotation$fp_peak` reflect the consensus ID. `id_map` records old→new mappings and group sizes.

> **Sanity checks enforced**  
> - 1:1 `fp_peak` → `atac_peak` (required)  
> - synchronized row order among outputs  
> - no duplicated `peak_ID` after merge

### 3) Signal correction and normalization

- **Bias/depth correction** (source-aware) rescales footprint intensities across samples.  
- **Quantile normalization by unique `peak_ID`** (`quantile_normalize_fp_unique()`):  
  - Build a reference distribution from **unique peaks** only.  
  - Map each sample’s values to the reference with **tie-aware** assignment.  
  - **Broadcast** normalized values back to all rows sharing that `peak_ID`.  
  - **Row order remains identical** to input annotation.

---

## Recommended parameters

| Parameter | Default | Notes |
|---|---:|---|
| `source` | `"fptools"` | Use `"tobias"` for TOBIAS exports. |
| `align` | `TRUE` | Turn off only for debugging. |
| `correct_signal` | `TRUE` | Performs bias/depth normalization before quantile step. |
| `quantile_norm` | `TRUE` | Recommended for multi-sample panels. |
| `mid_slop` | `10L` | bp tolerance for merging within a peak; 5–20 is typical. |
| `round_digits` | `1L` | Affects signature sensitivity; 0–2 commonly used. |
| `score_match_pct` | `0.80` | Stricter (0.9–1.0) reduces merges; looser (0.6–0.7) increases. |
| `tie_method` | `"average"` | `"first"` is faster but less stable across ties. |

---

## Minimal example (fp-tools)

```r
fp <- load_footprints(
  score_path      = "fp_filtered/CEBPB_score.csv.gz",
  bound_path      = "fp_filtered/CEBPB_bound.csv.gz",
  annot_path      = "fp_filtered/CEBPB_annot.csv.gz",
  source          = "fptools",
  align           = TRUE,
  correct_signal  = TRUE,
  quantile_norm   = TRUE
)

# Ready for TF mapping and prior building:
tf_map   <- map_tf_to_footprints(fp$fp_score, rna_table)
priors   <- build_regulation_priors(method = "genehancer")
refined1 <- correlate_atac_to_gene(priors, atac_score, rna_table)
refined2 <- correlate_fp_to_gene(refined1, fp$fp_score, rna_table)
```

---

## Output contracts (downstream expectations)

- `fp$fp_score$peak_ID` = `fp$fp_bound$peak_ID` = `fp$fp_annotation$fp_peak` (identical order & length).
- Sample columns in `fp_score`/`fp_bound` **exactly** match episcope’s internal sample IDs used by ATAC/RNA tables.
- No duplicated `peak_ID` rows in `fp_score` / `fp_bound` after alignment.

---

## Quality checks & diagnostics

- **Merging rate:** fraction of original footprint rows that were merged → inspect `id_map$group_size` distribution.
- **1:1 mapping:** assert no `fp_annotation$fp_peak` maps to multiple `atac_peak`.
- **Normalization effect:** per-sample quantiles before/after; variance stabilized across samples.
- **Edge cases:** peaks with extremely sparse signal may form singletons (allowed).

---

## Performance & parallelization

- Alignment uses **per-peak** grouping and can parallelize across peaks.  
- Favor **multicore** on Linux; `multisession` on macOS/Windows.  
- Memory scales with *rows × samples*; enable chunking for very large panels.

---

## Common issues

- **“No sample columns detected”** → verify your score/bound tables have numeric columns beyond `peak_ID`.  
- **“Multiple atac_peak per fp_peak”** → fix annotation export; episcope requires 1:1 mapping.  
- **“Mismatched sample names”** → ensure ATAC/RNA sample IDs match episcope’s metadata mapping before loading.

---

## See also

- [`map_tf_to_footprints`](../map_tf_to_footprints) — correlate footprint scores to TF expression for regulator assignment  
- [`build_regulation_priors`](../build_regulation_priors) — GeneHancer / TSS ±30 kb / Hi-C prior graphs  
- [`correlate_atac_to_gene`](../correlate_atac_to_gene) & [`correlate_fp_to_gene`](../correlate_fp_to_gene) — correlation refinement  
- [`plot_*`](../plot_tf_network) — TF/topic pairwise & delta visualizations

---

**Last updated:** 2025-10-30 · Maintainer: Yaoxiang Li (oncologylab)
