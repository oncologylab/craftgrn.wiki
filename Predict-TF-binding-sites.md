> **Goal:** Stream footprint overviews from TOBIAS/fp-tools, standardize the manifest, align redundant peaks across samples, apply peak‑wise quantile normalization, and filter candidates using ATAC/RNA evidence. **Output:** a clean, normalized footprint manifest (scores/bound/annotation) suitable for downstream analyses.

![Footprint alignment workflow](https://github.com/oncologylab/episcope/blob/main/figures/footprint-alignment.png)

---

## Contents
- [What this step does](#what-this-step-does)
- [Supported input sources](#supported-input-sources)
- [Required on‑disk files (per motif)](#required-on-disk-files-per-motif)
- [Quick start (exact pipeline)](#quick-start-exact-pipeline)
- [Outputs](#outputs)
- [Alignment logic](#alignment-logic)
- [Quantile normalization (`qn_footprints`)](#quantile-normalization-qn_footprints)
- [Correlation‑based filtering (TF RNA vs footprint)](#correlation-based-filtering-tf-rna-vs-footprint)
- [Recommended parameters](#recommended-parameters)
- [Quality checks](#quality-checks)
- [Common issues](#common-issues)
- [API surface](#api-surface)
- [Changelog](#changelog)

---

## What this step does

1. **Stream & ingest** `_overview.txt` outputs from **TOBIAS** or pre‑summarized outputs from **fp‑tools** across **all samples** and **all motifs**, writing **per‑motif CSV triplets**:
   - `<motif>_score.csv` (numeric scores), `<motif>_bound.csv` (0/1 flags), `<motif>_annotation.csv` (fp↔ATAC mapping + motif name).  
   - Function: `load_footprints()` → **manifest** (one row per motif with paths).  
2. **(Optional) Clean up** leading underscores in motif names and fix path/name inconsistencies.  
   - Functions: `fp_manifest_trim()`, `fp_manifest_trim_annots()`.  
3. **Align motif‑redundant footprints to consensus sites** within each ATAC peak using **rounded score signatures**, **midpoint tolerance**, and **signature match fraction**.  
   - Function: `align_footprints()` → `fp_score`, `fp_bound`, `fp_annotation`, `id_map`.  
4. **Quantile‑normalize by unique `peak_ID`** and broadcast back to duplicates while preserving row order.  
   - Function: `qn_footprints()`.  
5. **Save aligned/normalized results** back to per‑motif CSVs and return a manifest for downstream use.  
   - Function: `save_footprints()`.

> Separate bias/depth correction is not performed here; we standardize via **quantile normalization** after alignment. If you already corrected footprints upstream (e.g., **fp‑tools**), this remains compatible.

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

> **Note:** `db` and thresholds can be set via `load_episcope_config()`. If not provided there, define `db <- "jaspar2024"` before running.

```r
library(episcope)
load_episcope_config("episcope_grn.yaml")

# Step 1. Predict TF binding sites ----------------------------------------

fp_manifest <- load_footprints(
  root_dir   = "/data/homes/cy232/cutntag/humanPDAC/Nutrients_basal/TOBIAS_merged_peaks",
  db_name    = "JASPAR2024",
  out_dir    = "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024",
  n_workers  = 20,
  # n_samples  = 2,
  verbose    = TRUE
)

readr::write_csv(fp_manifest, "/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024_manifest.csv")
fp_manifest <- readr::read_csv("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024_manifest.csv")

# (Optional) normalize motif names & annotation CSVs
fp_manifest <- fp_manifest_trim(fp_manifest)  # renames files on disk by default
# Overwrite every annotation CSV referenced by the manifest:
summary_tbl <- fp_manifest_trim_annots(fp_manifest, n_workers = 18, verbose = TRUE)

# Inspect what changed:
dplyr::count(summary_tbl, status)
sum(summary_tbl$n_fixed, na.rm = TRUE)

options(future.globals.maxSize = 32 * 1024^3)

# Align peaks based on score-signature similarity within a midpoint tolerance
fp_aligned <- align_footprints(
  fp_manifest,
  mid_slop        = 10L, # midpoint tolerance (bp)
  round_digits    = 1L,  # round scores before comparing vectors
  score_match_pct = 0.8  # fraction of samples that must match (<=1, >=0)
)

length(unique(fp_aligned$id_map$peak_ID))
length(unique(fp_aligned$id_map$fp_peak_bak))
readr::write_csv(fp_aligned$fp_bound,      paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_bounds_", db, ".csv"))
readr::write_csv(fp_aligned$fp_score,      paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_scores_", db, ".csv"))
readr::write_csv(fp_aligned$fp_annotation, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_annotation_", db, ".csv"))

# Peak-wise quantile normalization (unique peak_IDs) and save
fp_aligned_normalized <- fp_aligned
fp_aligned_normalized$fp_score <- qn_footprints(fp_aligned_normalized$fp_score, id_col = "peak_ID")
readr::write_csv(fp_aligned_normalized$fp_score, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_scores_qn_", db, ".csv"))

fp_aligned_normalized_manifest <- save_footprints(
  fp_aligned_normalized,
  out_dir  = paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_", db)
)
readr::write_csv(fp_aligned_normalized_manifest, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_manifest_", db, ".csv"))

# --- Load sample metadata, RNA, and ATAC tables and enforce strict matching ---
sample_metadata  <- readxl::read_excel("/data/homes/yl814/episcope_test/nutrient_stress/sample_metadata.xlsx", na = "NA")
strict_metadata  <- sample_metadata |> dplyr::filter(!is.na(strict_match_rna))

if (db == "jaspar2024") {
  motif_db <- readr::read_tsv("inst/extdata/genome/JASPAR2024.txt")
} else if (db == "hocomocov13") {
  motif_db <- readr::read_tsv("inst/extdata/genome/HOCOMOCOv13.txt")
}
tf_list <- motif_db |>
  tidyr::separate_rows(HGNC, sep = "::") |>
  dplyr::filter(!is.na(HGNC), HGNC != "") |>
  dplyr::distinct(HGNC) |>
  dplyr::pull(HGNC)

# ATAC: master table (10M RP normalized)
atac_data    <- readr::read_tsv("/data/homes/yl814/episcope_test/nutrient_stress/All_ATAC.master_table.narrowpeaks.10mil.txt")
atac_out     <- load_atac(atac_data, sort_peaks = TRUE)
atac_score   <- atac_out$score
atac_overlap <- atac_out$overlap

# RNA: DESeq2 size-factor normalized
rna <- readr::read_csv("/data/homes/yl814/episcope_test/nutrient_stress/HPAFII_AsPC1_Panc1_combined_smallestGroupSize_3_reads_5_filtered_DESeq2_median_of_ratios_normalized.csv")
rna <- clean_hgnc(rna) # clean 'HGNC' column

# Filter RNAs and TFs to expression thresholds in at least 1 sample
rna <- filter_rna_expr(
  rna, tf_list, hgnc_col = "HGNC",
  gene_min = threshold_gene_expr, tf_min = threshold_tf_expr,
  min_samples = 1L
)

# Make strict RNA table with columns already named by ATAC ids
smap <- dplyr::transmute(strict_metadata, old = strict_match_rna, new = id)
strict_rna <- rna |> dplyr::select(c("ensembl_gene_id", "HGNC", smap$old))
nm <- names(strict_rna); nm[match(smap$old, nm)] <- smap$new
strict_rna <- strict_rna |> `names<-`(nm) |> dplyr::as_tibble()

# Build matched data list (used by filtering/correlation utilities)
strict_build_args <- list(
  atac_score    = atac_score,
  atac_overlap  = atac_overlap,
  rna           = strict_rna,
  metadata      = strict_metadata,
  tf_list       = tf_list,
  motif_db      = motif_db,
  label_col     = "strict_match_rna",
  expected_n    = 23
)

# RNA/ATAC-informed footprint filtering (no GRN construction here)
fp_aligned_normalized_manifest <- save_footprints(
  fp_aligned_normalized,
  out_dir  = paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_", db)
)
readr::write_csv(fp_aligned_normalized_manifest, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_manifest_", db, ".csv"))

fp_aligned_normalized_filtered_manifest <- filter_footprints(
  fp_manifest       = fp_aligned_normalized_manifest,
  out_dir           = paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_", db),
  build_args        = strict_build_args,
  n_workers         = 20,
  skip_existing     = FALSE,
  threshold_tf_expr = threshold_tf_expr,
  verbose           = TRUE
)
readr::write_csv(fp_aligned_normalized_filtered_manifest, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_manifest_", db, ".csv"))

# Correlate footprints vs TF RNA across matched samples, then filter by p and r
fp_corr_manifest <- tf_corr_footprints(
  fp_manifest = fp_aligned_normalized_filtered_manifest,
  out_dir     = paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_corr_", db),
  build_args  = strict_build_args,
  n_workers   = 15,
  cor_method  = "pearson",
  min_non_na  = 5L
)
readr::write_csv(fp_corr_manifest, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_aligned_normalized_filtered_corr_manifest_", db, ".csv"))

combined <- tf_corr_footprints_filter(
  fp_corr_manifest,
  p_thr   = threshold_fp_tf_corr_p,
  r_thr   = threshold_fp_tf_corr_r,
  output_bed = "/data/homes/yl814/episcope_test/nutrient_stress"
)

fp_score      <- combined$fp_score
fp_bound      <- combined$fp_bound
fp_annotation <- combined$fp_annotation

readr::write_csv(fp_score,      paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_score_strict_tf_filtered_corr_", db, ".csv"))
readr::write_csv(fp_bound,      paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_bound_strict_tf_filtered_corr_", db, ".csv"))
readr::write_csv(fp_annotation, paste0("/data/homes/yl814/episcope_test/nutrient_stress/fp_jaspar2024/fp_annotation_strict_tf_filtered_corr_", db, ".csv"))

unique(fp_annotation$fp_peak)  # final consensus IDs in the filtered manifest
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

### From `save_footprints()` / filtering
- Per‑motif CSV triplets for aligned and QN‑normalized scores/bound/annotation.  
- Filtered/retained footprints after ATAC/RNA‑informed selection and TF–RNA correlation thresholds.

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

## Correlation‑based filtering (TF RNA vs footprint)

![TF assignment by footprint–TF correlation](https://github.com/oncologylab/episcope/raw/main/figures/map_tf_to_footprints.png)

- Use strictly **matched** RNA/ATAC sample IDs (renamed as needed via metadata).  
- Correlate each footprint’s score across samples against RNA of candidate TFs from its motif cluster.  
- Retain TF–footprint pairs passing thresholds (e.g., *p* ≤ 0.05 and *r* ≥ 0.30 for activators; or abs(*r*) ≥ 0.30 if allowing repressors).  
- The retained set defines the **filtered footprint manifest**; network construction is **out of scope** for this page.

---

## Recommended parameters

| Parameter | Default | Notes |
|---|---:|---|
| `mid_slop` | `10L` | 5–20 bp typical merging tolerance. |
| `round_digits` | `1L` | 0–2 common; higher = fewer merges. |
| `score_match_pct` | `0.80` | 0.9–1.0 stricter; 0.6–0.7 looser. |
| TF–RNA corr *p* | ≤ 0.05 | Benjamini–Hochberg FDR correction recommended. |
| TF–RNA corr \|r\| | ≥ 0.30 | Use *r* ≥ 0.30 for activators; abs(*r*) ≥ 0.30 if allowing repressors. |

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
- `filter_footprints()` / `tf_corr_footprints()` / `tf_corr_footprints_filter()` → correlation‑based filtering

---

## Changelog
- **2025‑11‑10** — Re‑scoped page to footprint prediction/normalization/filtering only (no GRN). Fixed parameter table rendering and clarified strict RNA–ATAC matching. Maintainer: Yaoxiang Li.
