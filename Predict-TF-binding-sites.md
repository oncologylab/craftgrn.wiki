This page documents the **exact footprint workflow** used in *episcope*:
1) **Load** per‑motif footprint scores/bound flags/annotations from **fp‑tools** or **TOBIAS**.  
2) **Align** motif‑redundant footprints to **consensus sites** within ATAC peaks.  
3) **Quantile‑normalize** footprint scores peak‑wise across matched samples.  
4) **Map TFs to footprints** by TF‑RNA vs footprint‑score correlation and expand to **TF→enhancer→gene** priors.

> **Why this matters.** Multiple motif family members often call the **same physical footprint**. Collapsing to consensus IDs prevents double‑counting, stabilizes correlation estimates, and yields cleaner GRN edges.

---

## Contents
- [What this module does](#what-this-module-does)
- [Supported input sources](#supported-input-sources)
- [Required on‑disk files (per motif)](#required-on-disk-files-per-motif)
- [Quick start (exact pipeline)](#quick-start-exact-pipeline)
- [Outputs](#outputs)
- [Alignment logic](#alignment-logic)
- [Quantile normalization (`qn_footprints`)](#quantile-normalization-qn_footprints)
- [Strict RNA–ATAC sample matching & normalization](#strict-rnaatac-sample-matching--normalization)
- [Map TFs to footprints (correlation route)](#map-tfs-to-footprints-correlation-route)
- [End‑to‑end: filter → correlate → combine → GRN build](#end-to-end-filter--correlate--combine--grn-build)
- [Recommended parameters](#recommended-parameters)
- [Quality checks](#quality-checks)
- [Common issues](#common-issues)
- [API surface](#api-surface)
- [Changelog](#changelog)

---

## What this module does

![Footprint alignment workflow](https://github.com/oncologylab/episcope/blob/main/figures/footprint-alignment.png)

1. **Stream & ingest** `_overview.txt` outputs from **TOBIAS** or pre‑summarized outputs from **fp‑tools** across **all samples** and **all motifs**, writing **per‑motif CSV triplets**:
   - `<motif>_score.csv` (numeric scores), `<motif>_bound.csv` (0/1 flags), `<motif>_annotation.csv` (fp↔ATAC mapping + motif name).  
   - Function: `load_footprints()` → **manifest** (one row per motif with paths).  
2. **(Optional) Clean up** leading underscores in motif names and fix path/name inconsistencies.  
   - Functions: `fp_manifest_trim()`, `fp_manifest_trim_annots()`.  
3. **Align motif‑redundant footprints to consensus sites** within each ATAC peak using **rounded score signatures**, **midpoint tolerance**, and **signature match fraction**.  
   - Function: `align_footprints()` → `fp_score`, `fp_bound`, `fp_annotation`, `id_map`.  
4. **Quantile‑normalize by unique `peak_ID`** and broadcast back to duplicates while preserving row order.  
   - Function: `qn_footprints()`.  
5. **Save aligned/normalized results** back to per‑motif CSVs and return a manifest for downstream GRN.  
   - Function: `save_footprints()`.

> **Note.** Separate bias/depth correction is not performed here; we standardize via **quantile normalization** after alignment. If you already corrected footprints upstream (e.g., **fp‑tools**), this remains compatible.

---

## Supported input sources

- **fp‑tools** (recommended): native motif/peak‑level summaries are ingested directly.  
- **TOBIAS** (backward compatible): uses `*_overview.txt` tables from `ScoreBigwig`/`BINDetect`.

Arbitrary/custom formats are **not** supported; convert to the above first.

---

## Required on‑disk files (per motif)

The loader writes three CSVs per motif:

- **Score** — `<motif>_score.csv`  
  Columns: `peak_ID`, then one column per **ATAC sample** (numeric).  
- **Bound** — `<motif>_bound.csv`  
  Columns: `peak_ID`, then one column per **ATAC sample** (integer 0/1).  
- **Annotation** — `<motif>_annotation.csv`  
  Columns: `fp_peak`, `atac_peak`, `motifs`. Must be a **1:1** mapping `fp_peak → atac_peak`.

These are produced by `load_footprints()` and consumed downstream.

---

## Quick start (exact pipeline)

```r
# Assumes: episcope is installed and on search path
# Tip: externalize thresholds to YAML and source via your episcope_config.R if desired.

db <- "jaspar2024"  # or "hocomocov13"

# Step 1 — Stream per‑motif score/bound/annotation CSVs
fp_manifest <- load_footprints(
  root_dir   = "/data/homes/cy232/cutntag/humanPDAC/Nutrients_basal/TOBIAS_merged_peaks",
  db_name    = "JASPAR2024",
  out_dir    = "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024",
  n_workers  = 20,
  verbose    = TRUE
)
readr::write_csv(fp_manifest, "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024_manifest.csv")
fp_manifest <- readr::read_csv("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024_manifest.csv")

# Step 1b — Normalize motif names & annotation files (optional but recommended)
fp_manifest <- fp_manifest_trim(fp_manifest)  # may rename files on disk
summary_tbl <- fp_manifest_trim_annots(fp_manifest, n_workers = 18, verbose = TRUE)
dplyr::count(summary_tbl, status)
sum(summary_tbl$n_fixed, na.rm = TRUE)

# Step 2 — Align motif‑redundant footprints to consensus IDs
options(future.globals.maxSize = 32 * 1024^3)
fp_aligned <- align_footprints(
  fp_filtered_manifest = fp_manifest,
  mid_slop        = 10L,  # midpoint tolerance (bp)
  round_digits    = 1L,   # round scores before comparing vectors
  score_match_pct = 0.8   # fraction of sample columns that must match
)

# Step 3 — Quantile normalize by unique peak_ID (tie‑aware), then save as per‑motif CSVs
fp_aligned_normalized <- fp_aligned
fp_aligned_normalized$fp_score <- qn_footprints(fp_aligned_normalized$fp_score, id_col = "peak_ID")
readr::write_csv(fp_aligned_normalized$fp_score, "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_scores_qn_jaspar2024.csv")

fp_aligned_normalized_manifest <- save_footprints(
  fp_aligned_normalized,
  out_dir = "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_jaspar2024"
)
readr::write_csv(fp_aligned_normalized_manifest, "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_manifest_jaspar2024.csv")
```

---

## Outputs

### From `load_footprints()`
A **manifest tibble** with one row per motif and the paths to the three CSVs:  
`motif, n_peaks, score, bound, annot`.

### From `align_footprints()`
A **list** with synchronized tables (aligned to `fp_annotation` row order):
- `fp_score` — scores with **consensus** `peak_ID`s (one row per `fp_annotation` entry).  
- `fp_bound` — bound flags aligned to the same `peak_ID` set.  
- `fp_annotation` — original annotation with updated `fp_peak` (consensus) and a backup `fp_peak_bak`.  
- `id_map` — mapping of legacy → consensus IDs, group sizes, and `atac_peak`.

### From `save_footprints()`
A **manifest** pointing to per‑motif CSVs emitted from the aligned/normalized triplet:  
`motif, n_rows, score, bound, annot`.

---

## Alignment logic

**Goal:** collapse redundant motif hits over the same physical footprint.

1. **Signature** — Round each sample’s footprint score to `round_digits` and treat the vector as a signature.  
2. **Similarity** — Within each **ATAC peak** (and chromosome), group rows whose signature vectors match in at least **`score_match_pct`** of samples.  
3. **Spatial tolerance** — Merge rows whose midpoints fall within **`mid_slop`** bp into a connected component.  
4. **Consensus coordinates** — For each component, compute the union interval and assign a **new `peak_ID`** (`chr:new_start-new_end`).  
5. **Rewrite IDs** — Broadcast the consensus `peak_ID` to `fp_score$peak_ID`, `fp_bound$peak_ID`, and `fp_annotation$fp_peak`.  
6. **Synchronize** — Re‑index `fp_score`/`fp_bound` **exactly** to the row order of `fp_annotation`.

**Sanity checks**

- Enforce **1:1** `fp_peak → atac_peak` in `fp_annotation` (error if violated).  
- No duplicated consensus `peak_ID` in returned `fp_score` / `fp_bound`.  
- Identical row counts/order across all three tables.

---

## Quantile normalization (`qn_footprints`)

- Build a **reference** from **unique `peak_ID`s only** (first occurrence).  
- Map each sample’s values to the reference via rank mapping; with `tie_method="average"` assign the **mean** of reference values across each tie block.  
- **Broadcast** normalized unique values back to all duplicated rows while keeping original row order.

---

## Strict RNA–ATAC sample matching & normalization

The correlation step requires **sample‑wise matched** RNA and ATAC matrices, and footprint scores aligned to those same sample IDs.

```r
# Thresholds (can be YAML‑driven via episcope_config.R)
threshold_tf_expr            <- 10
threshold_gene_expr          <- 4
threshold_fp_tf_corr_p       <- 0.05
threshold_fp_tf_corr_r       <- 0.30  # use |r| >= 0.30 if allowing repressors

# Load sample metadata and define strict RNA↔ATAC matching
sample_metadata <- readxl::read_excel("/data/homes/yl814/episcope_test/nutrient_stress/sample_metadata.xlsx", na = "NA")
strict_metadata <- dplyr::filter(sample_metadata, !is.na(strict_match_rna))

# Motif database and TF list
motif_db <- if (tolower(db) == "jaspar2024") {
  readr::read_tsv("inst/extdata/genome/JASPAR2024.txt")
} else {
  readr::read_tsv("inst/extdata/genome/HOCOMOCOv13.txt")
}
tf_list <- motif_db |>
  tidyr::separate_rows(HGNC, sep = "::") |>
  dplyr::filter(!is.na(HGNC), HGNC != "") |>
  dplyr::distinct(HGNC) |>
  dplyr::pull(HGNC)

# Load ATAC (master table with narrowPeak rows; columns are sample IDs)
atac_data    <- readr::read_tsv("/data/homes/yl814/episcope_test/nutrient_stress/All_ATAC.master_table.narrowpeaks.10mil.txt")
atac_out     <- load_atac(atac_data, sort_peaks = TRUE)
atac_score   <- atac_out$score      # matrix/tibble with ATAC sample columns
atac_overlap <- atac_out$overlap

# Load RNA and prepare strict‑matched expression matrix
rna <- readr::read_csv("/data/homes/yl814/episcope_test/nutrient_stress/HPAFII_AsPC1_Panc1_combined_smallestGroupSize_3_reads_5_filtered_DESeq2_median_of_ratios_normalized.csv")
rna <- clean_hgnc(rna)  # standardize HGNC column
rna <- filter_rna_expr(
  rna, tf_list,
  hgnc_col  = "HGNC",
  gene_min  = threshold_gene_expr,
  tf_min    = threshold_tf_expr,
  min_samples = 1L
)

# Rename RNA columns to ATAC IDs using strict map
smap <- dplyr::transmute(strict_metadata, old = strict_match_rna, new = id)
strict_rna <- rna |>
  dplyr::select(c("ensembl_gene_id", "HGNC", smap$old))
nm <- names(strict_rna); nm[match(smap$old, nm)] <- smap$new
strict_rna <- strict_rna |>
  `names<-`(nm) |>
  dplyr::as_tibble()

# Build argument bundle used by downstream helpers
strict_build_args <- list(
  atac_score    = atac_score,
  atac_overlap  = atac_overlap,
  rna           = strict_rna,
  metadata      = strict_metadata,
  tf_list       = tf_list,
  motif_db      = motif_db,
  label_col     = "strict_match_rna",
  expected_n    = 23        # set to your expected matched sample count
)
```

**Requirements**
- ATAC columns must be **library‑normalized** (e.g., rp10m, CPM) and matched to RNA sample IDs after renaming.  
- RNA table must contain `ensembl_gene_id`, `HGNC`, and one column per matched sample ID.  
- All correlation steps operate on the **intersection** of matched sample columns.

---

## Map TFs to footprints (correlation route)

![TF assignment by footprint–TF correlation](https://github.com/oncologylab/episcope/raw/main/figures/map_tf_to_footprints.png)

Two options, depending on scale:

### A) In‑memory (all motifs at once) — `map_tf_to_footprints()`
Inputs:  
- `fp_score` (rows = consensus `peak_ID`, cols = matched ATAC sample IDs)  
- `rna_table` (rows = genes, cols = matched RNA sample IDs)  
- `motif_db` (motif‑cluster → TF symbols, dimers as `A::B`)  
- `tf_list` (candidate TF symbols; often `unique(motif_db$HGNC)`)  
- `metadata` (optional mapping of RNA↔ATAC IDs if names differ)

Method (per footprint):  
1. Gather candidate TFs from its motif cluster.  
2. Correlate footprint score (across samples) vs each candidate TF RNA (Pearson/Spearman).  
3. Keep pairs passing thresholds (e.g., `p ≤ 0.05`, `r ≥ 0.30` for activators; |r| ≥ 0.30 if allowing repressors).  
4. Assign the **best TF** by highest |r|; record effect sign (+/−).  
5. Project footprint to **genes** using chosen prior(s) (GeneHancer ELITE, TSS window, Hi‑C), creating TF→enhancer→gene triplets.

### B) Scalable/streaming — `filter_footprints()` → `tf_corr_footprints()` → `tf_corr_footprints_filter()`
Use when motif sets are large and per‑motif triplets are preferred. The functions iterate motif‑by‑motif using the manifest written by `load_footprints()` / `save_footprints()`.

> Downstream GRN construction can then enforce directionality and combine with differential ATAC/RNA to score edges (e.g., **GRN_ELITE_PANC_HIGHCORR** mode).

---

## End‑to‑end: filter → correlate → combine → GRN build

```r
# Start from aligned+QN manifest
fp_aligned_normalized_manifest <- readr::read_csv(
  "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_manifest_jaspar2024.csv"
)

# 1) Filter footprints by TF expression and optional ATAC evidence
fp_aligned_normalized_filtered_manifest <- filter_footprints(
  fp_manifest       = fp_aligned_normalized_manifest,
  out_dir           = "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_jaspar2024",
  build_args        = strict_build_args,
  n_workers         = 20,
  skip_existing     = FALSE,
  threshold_tf_expr = threshold_tf_expr,
  verbose           = TRUE
)
readr::write_csv(
  fp_aligned_normalized_filtered_manifest,
  "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_manifest_jaspar2024.csv"
)

# 2) Correlate TF RNA vs footprint scores per motif
fp_corr_manifest <- tf_corr_footprints(
  fp_manifest = fp_aligned_normalized_filtered_manifest,
  out_dir     = "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_corr_jaspar2024",
  build_args  = strict_build_args,
  n_workers   = 15,
  cor_method  = "pearson",
  min_non_na  = 5L
)
readr::write_csv(
  fp_corr_manifest,
  "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_corr_manifest_jaspar2024.csv"
)

# (Optional) Per‑TF all‑TFBS predictions for benchmarking (example: HNF4A)
tf_vec <- strict_rna |>
  dplyr::filter(HGNC == "HNF4A") |>
  dplyr::select(-ensembl_gene_id, -HGNC) |>
  simplify2array()
pred_all_tfbs <- tf_corr_footprints_all_tfbs(
  fp_manifest = fp_aligned_normalized_filtered_manifest,
  tf_name     = "HNF4A",
  tf_expr     = tf_vec,
  out_dir     = "/data/homes/yl814/episcope_test/benchmark_tf_binding_sites_prediction/predicted_all_tfbs"
)
pred_all_tfbs$files

# 3) Combine correlations across motifs with thresholds and write BEDs/CSVs
combined <- tf_corr_footprints_filter(
  fp_corr_manifest,
  p_thr      = threshold_fp_tf_corr_p,
  r_thr      = threshold_fp_tf_corr_r,
  output_bed = "/data/homes/yl814/episcope_test/nutrient_stress"
)

fp_score      <- combined$fp_score
fp_bound      <- combined$fp_bound
fp_annotation <- combined$fp_annotation

readr::write_csv(fp_score,      "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_score_strict_tf_filtered_corr_jaspar2024.csv")
readr::write_csv(fp_bound,      "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_bound_strict_tf_filtered_corr_jaspar2024.csv")
readr::write_csv(fp_annotation, "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_annotation_strict_tf_filtered_corr_jaspar2024.csv")

# 4) Build GRN inputs (TF→enhancer→gene) and enforce minimal support
strict_set <- build_grn_set(
  fp_score      = fp_score,
  fp_bound      = fp_bound,
  fp_annotation = fp_annotation,
  atac_score    = atac_score,
  atac_overlap  = atac_overlap,
  rna           = strict_rna,        # strict matched RNA subset
  metadata      = strict_metadata,   # strict metadata table
  tf_list       = tf_list,
  motif_db      = motif_db,
  label_col     = "strict_match_rna",
  expected_n    = 23
)
strict_set <- filter_by_min_bound(strict_set, min_bound = 1L)
```

---

## Recommended parameters

| Parameter | Default | Notes |
|---|---:|---|
| `mid_slop` | `10L` | 5–20 bp typical merging tolerance. |
| `round_digits` | `1L` | 0–2 common; higher = fewer merges. |
| `score_match_pct` | `0.80` | 0.9–1.0 stricter; 0.6–0.7 looser. |
| TF–RNA corr `p` | `≤ 0.05` | Benjamini–Hochberg FDR correction recommended. |
| TF–RNA corr `|r|` | `≥ 0.30` | Use `r ≥ 0.30` for activators; `|r| ≥ 0.30` if allowing repressors. |

> Thresholds can be externalized to a YAML config and read by your `episcope_config.R` loader.

---

## Quality checks

- **Merging rate** — inspect `fp_aligned$id_map$group_size`.  
- **1:1 mapping** — confirm no `fp_annotation$fp_peak` maps to multiple `atac_peak`.  
- **Normalization effect** — compare per‑sample quantiles before vs after QN.  
- **Sample match** — verify RNA↔ATAC ID mapping used in correlations.  
- **Reproducibility** — manifests written to disk allow exact re‑runs.

---

## Common issues

- **“No sample columns detected.”** Ensure score/bound CSVs have columns beyond the key.  
- **“Multiple `atac_peak` per `fp_peak`.”** Fix the annotation export; module requires 1:1.  
- **“Mismatched sample names.”** ATAC sample IDs must match IDs used by RNA/metadata.  
- **Very sparse peaks.** Will remain singletons; allowed.

---

## API surface

- `load_footprints()` → manifest (per‑motif CSV triplets)  
- `fp_manifest_trim()` / `fp_manifest_trim_annots()` → optional clean‑ups  
- `align_footprints()` → aligned `fp_score`/`fp_bound`/`fp_annotation` + `id_map`  
- `qn_footprints()` → peak‑wise quantile normalization  
- `save_footprints()` → write aligned/normalized per‑motif CSVs + manifest  
- `map_tf_to_footprints()` / `filter_footprints()` / `tf_corr_footprints()` / `tf_corr_footprints_filter()` → TF assignment routes

---

## Changelog
- **2025‑11‑10** — Unified loader + alignment + QN + strict RNA–ATAC correlation + GRN build into a single page. Clarified consensus ID rewriting, tie‑aware QN, and streaming route for large motif sets. Maintainer: Yaoxiang Li.
