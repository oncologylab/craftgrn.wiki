This page is a **ready-to-run, fully-documented pipeline** that goes from TOBIAS footprint overviews to **TF–expression correlation**, filtering, and **GRN construction** for PDAC nutrient stress data. It includes **complete code** for:
- Loading & trimming footprint manifests
- Peak alignment across samples
- Quantile-normalizing footprint scores
- Loading **ATAC** and **RNA-seq** matrices
- **Strict sample matching** (RNA ↔ ATAC) before correlation (required)
- Efficient, transparent **per-TF correlation** (vectorized) with p-values
- Filtering & export (CSV + optional BED)
- Building the **GRN** object for downstream analyses

> Assumes you have working functions from your `episcope` package (e.g., `load_footprints()`, `align_footprints()`, `qn_footprints()`, `load_atac()`, `clean_hgnc()`, `filter_rna_expr()`, `filter_footprints()`, `tf_corr_footprints()`, `tf_corr_footprints_filter()`, `build_grn_set()`, etc.). For transparency, we also include a **manual correlation implementation** so you can validate or use it without helpers if needed.

---

## 0) Prereqs

```r
# Core (adjust to your environment)
# install.packages(c("readr","readxl","dplyr","tidyr","purrr","stringr","data.table","tibble","glue"))
# Bioc / custom: episcope (your package providing the helpers below)

library(readr)
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(tibble)
library(data.table)
library(glue)

# Your package
# library(episcope)
```

**Paths (edit to your system):**
```r
# ---- I/O roots ----
fp_root      <- "/data/homes/cy232/cutntag/humanPDAC/Nutrients_basal/TOBIAS_merged_peaks"
out_root     <- "/data/homes/yl814/episcope_test/nutrient_stress"
db           <- "jaspar2024"  # "jaspar2024" or "hocomocov13"

# Inputs
sample_metadata_xlsx <- file.path(out_root, "sample_metadata.xlsx")
atac_master_tsv      <- file.path(out_root, "All_ATAC.master_table.narrowpeaks.10mil.txt")
rna_norm_csv         <- file.path(out_root, "HPAFII_AsPC1_Panc1_combined_smallestGroupSize_3_reads_5_filtered_DESeq2_median_of_ratios_normalized.csv")

# Motif DB sheets shipped with episcope (adjust if installed elsewhere)
motif_db_jaspar      <- "inst/extdata/genome/JASPAR2024.txt"
motif_db_hocomoco    <- "inst/extdata/genome/HOCOMOCOv13.txt"

# Output subdirs
fp_outdir            <- file.path(out_root, "fp_jaspar2024")
dir.create(fp_outdir, showWarnings = FALSE, recursive = TRUE)
```

**Thresholds / knobs (tune as needed):**
```r
threshold_tf_expr              <- 10
threshold_gene_expr            <- 4

threshold_fp_tf_corr_p         <- 0.05
threshold_fp_tf_corr_r         <- 0.30  # positive only
threshold_fp_gene_corr_p       <- 0.05
threshold_fp_gene_corr_abs_r   <- 0.30  # both directions

threshold_atac_gene_corr_p     <- 0.05
threshold_atac_gene_corr_abs_r <- 0.30  # both directions

min_non_na_corr                <- 5L     # minimum paired samples for a correlation

# Expected strict-matched sample count (metadata-driven)
expected_strict_n              <- 23L
```

**Parallel / memory:**
```r
options(future.globals.maxSize = 32 * 1024^3)  # 32 GB if using future-based internals
```

---

## 1) Predict & Align TFBS (TOBIAS overviews) → Manifest

```r
# Stream and index all *_overview.txt files
fp_manifest <- load_footprints(
  root_dir   = fp_root,
  db_name    = toupper(db),  # "JASPAR2024" or "HOCOMOCOv13"
  out_dir    = fp_outdir,
  n_workers  = 20,
  verbose    = TRUE
)

# Save/restore manifest to avoid re-scanning
manifest_csv <- file.path(fp_outdir, "fp_manifest.csv")
readr::write_csv(fp_manifest, manifest_csv)
fp_manifest  <- readr::read_csv(manifest_csv, show_col_types = FALSE)

# (Optional) Normalize motif names & trim annotations (also fixes filenames)
fp_manifest <- fp_manifest_trim(fp_manifest)  # may rename files on disk
summary_tbl <- fp_manifest_trim_annots(fp_manifest, n_workers = 18, verbose = TRUE)

# QC: what changed?
dplyr::count(summary_tbl, status)
sum(summary_tbl$n_fixed, na.rm = TRUE)
```

**Align peaks across samples** (ensures we’re comparing the same interval across all samples for each motif):
```r
fp_aligned <- align_footprints(
  fp_manifest,
  mid_slop        = 10L,  # midpoint tolerance (bp)
  round_digits    = 1L,   # round scores before vector compare
  score_match_pct = 0.8   # fraction of samples that must match [0..1]
)

length(unique(fp_aligned$id_map$peak_ID))      # aligned peak IDs
length(unique(fp_aligned$id_map$fp_peak_bak))  # original per-sample IDs
```

**Persist raw aligned tables (optional):**
```r
readr::write_csv(fp_aligned$fp_bound,      file.path(fp_outdir, glue("fp_bounds_{db}.csv")))
readr::write_csv(fp_aligned$fp_score,      file.path(fp_outdir, glue("fp_scores_{db}.csv")))
readr::write_csv(fp_aligned$fp_annotation, file.path(fp_outdir, glue("fp_annotation_{db}.csv")))
```

---

## 2) Normalize Footprint Scores (Quantile Normalization)

Quantile normalize per-motif **footprint scores** (columns = samples). This reduces per-sample distributional artifacts and makes scores more comparable across conditions.

```r
fp_aligned_normalized <- fp_aligned
fp_aligned_normalized$fp_score <- qn_footprints(
  fp_aligned_normalized$fp_score,
  id_col = "peak_ID"
)

readr::write_csv(fp_aligned_normalized$fp_score, file.path(fp_outdir, glue("fp_scores_qn_{db}.csv")))

# Save footprint tables in a new normalized manifest pointing to re-written overviews
fp_aligned_normalized_manifest <- save_footprints(
  fp_aligned_normalized,
  out_dir = file.path(fp_outdir, glue("fp_aligned_normalized_{db}"))
)
readr::write_csv(
  fp_aligned_normalized_manifest,
  file.path(fp_outdir, glue("fp_aligned_normalized_manifest_{db}.csv"))
)
```

---

## 3) Load Motif DB and Define TF Universe

```r
if (tolower(db) == "jaspar2024") {
  motif_db <- readr::read_tsv(motif_db_jaspar, show_col_types = FALSE)
} else if (tolower(db) == "hocomocov13") {
  motif_db <- readr::read_tsv(motif_db_hocomoco, show_col_types = FALSE)
} else {
  stop("Unsupported db: ", db)
}

tf_list <- motif_db |>
  tidyr::separate_rows(HGNC, sep = "::") |>
  dplyr::filter(!is.na(HGNC), HGNC != "") |>
  dplyr::distinct(HGNC) |>
  dplyr::pull(HGNC)
```

---

## 4) Load **ATAC** & **RNA** and Strict-Match Samples (Required for Correlation)

> Correlations are computed **across matched samples** only. We enforce RNA ↔ ATAC matching via `sample_metadata.xlsx`.

```r
# Load ATAC (master table with one row per peak and columns per sample; already library-normalized e.g., rp10m)
atac_data    <- readr::read_tsv(atac_master_tsv, show_col_types = FALSE)
atac_out     <- load_atac(atac_data, sort_peaks = TRUE)
atac_score   <- atac_out$score   # numeric matrix-like (rows=peaks, cols=ATAC sample ids)
atac_overlap <- atac_out$overlap # overlap metadata (peak annotations)

# Load sample metadata
sample_metadata <- readxl::read_excel(sample_metadata_xlsx, na = "NA")
strict_metadata <- sample_metadata |> dplyr::filter(!is.na(strict_match_rna))

# Load RNA (DESeq2-normalized counts table, HGNC + sample columns)
rna <- readr::read_csv(rna_norm_csv, show_col_types = FALSE) |>
  clean_hgnc()  # ensure valid 'HGNC' column

# Filter RNA to retain genes/TFs that meet expression thresholds in at least 1 sample
rna <- filter_rna_expr(
  rna,
  tf_list,
  hgnc_col   = "HGNC",
  gene_min   = threshold_gene_expr,
  tf_min     = threshold_tf_expr,
  min_samples = 1L
)

# Build a "strict" RNA matrix whose columns are renamed to match ATAC sample IDs via metadata
# strict_metadata must have: columns 'id' (ATAC/RNA id used across matrices) and 'strict_match_rna' (original RNA columns)
smap <- dplyr::transmute(strict_metadata, old = strict_match_rna, new = id)

strict_rna <- rna |>
  dplyr::select(c("ensembl_gene_id", "HGNC", smap$old))

# rename RNA columns to 'id' to match ATAC
nm <- names(strict_rna)
nm[match(smap$old, nm)] <- smap$new
strict_rna <- strict_rna |> `names<-`(nm) |> dplyr::as_tibble()

# ---- Enforce identical sample sets & order across modalities ----
common_ids <- intersect(colnames(atac_score), setdiff(colnames(strict_rna), c("ensembl_gene_id","HGNC")))
stopifnot(length(common_ids) >= 3)  # correlation needs >=3

# Reorder both to the same sample order
atac_score_m <- as.matrix(atac_score[, common_ids, drop = FALSE])
rna_mat      <- as.matrix(strict_rna[, common_ids, drop = FALSE])

# Basic sanity checks
message("Matched samples (n=", length(common_ids), "): ", paste(common_ids, collapse = ", "))
if (!is.null(expected_strict_n)) {
  if (length(common_ids) != expected_strict_n) {
    warning("Strict matched sample count (", length(common_ids), ") != expected (", expected_strict_n, "). Proceeding anyway.")
  }
}
```

**Note on normalization:**  
- **ATAC** columns in `atac_score` should already be library-size normalized (e.g., reads-per-10M).  
- **RNA** is already normalized by DESeq2 median-of-ratios.  
- Correlation is scale-invariant; the **critical part is column matching** and consistent sample order.

---

## 5) Filter Footprints by TF Expression / ATAC presence

We now ensure footprint rows correspond to TFs expressed in **at least one** sample and peaks that exist in `atac_score`.

```r
fp_aligned_normalized_filtered_manifest <- filter_footprints(
  fp_manifest       = fp_aligned_normalized_manifest,
  out_dir           = file.path(fp_outdir, glue("fp_aligned_normalized_filtered_{db}")),
  build_args        = list(
    atac_score    = atac_score,
    atac_overlap  = atac_overlap,
    rna           = strict_rna,
    metadata      = strict_metadata,
    tf_list       = tf_list,
    motif_db      = motif_db,
    label_col     = "strict_match_rna",
    expected_n    = expected_strict_n
  ),
  n_workers         = 20,
  skip_existing     = FALSE,
  threshold_tf_expr = threshold_tf_expr,
  verbose           = TRUE
)

readr::write_csv(
  fp_aligned_normalized_filtered_manifest,
  file.path(fp_outdir, glue("fp_aligned_normalized_filtered_manifest_{db}.csv"))
)
```

---

## 6) **TF–Footprint Score Correlation** (Primary Analysis)

You can use the packaged helper *or* the **manual implementation** provided here for transparency/speed.

### 6A) Using helper (if available)
```r
fp_corr_manifest <- tf_corr_footprints(
  fp_manifest = fp_aligned_normalized_filtered_manifest,
  out_dir     = file.path(fp_outdir, glue("fp_aligned_normalized_filtered_corr_{db}")),
  build_args  = list(
    atac_score    = atac_score,
    atac_overlap  = atac_overlap,
    rna           = strict_rna,
    metadata      = strict_metadata,
    tf_list       = tf_list,
    motif_db      = motif_db,
    label_col     = "strict_match_rna",
    expected_n    = expected_strict_n
  ),
  n_workers   = 15,
  cor_method  = "pearson",
  min_non_na  = min_non_na_corr
)

readr::write_csv(
  fp_corr_manifest,
  file.path(fp_outdir, glue("fp_aligned_normalized_filtered_corr_manifest_{db}.csv"))
)
```

### 6B) Manual, vectorized implementation (transparent)

This function computes **row-wise correlation** of footprint scores vs **TF expression** for the corresponding TF across matched samples. It returns `r`, `p`, and `n` per candidate TFBS row.

```r
# Helper: fast row-wise Pearson/Spearman with per-row non-NA counts & p-values
rowwise_cor <- function(X, y, method = c("pearson","spearman"), min_non_na = 5L) {
  method <- match.arg(method)
  stopifnot(is.matrix(X), is.numeric(y), length(y) == ncol(X))
  # mask of non-NA pairs per row
  mask <- !is.na(X) & !is.na(matrix(y, nrow = 1, ncol = length(y), byrow = TRUE))
  nvec <- rowSums(mask)
  rvec <- rep(NA_real_, nrow(X))

  # compute per-row cor
  for (i in seq_len(nrow(X))) {
    if (nvec[i] >= min_non_na) {
      rvec[i] <- suppressWarnings(stats::cor(X[i, mask[i,]], y[mask[i,]], method = method))
    }
  }

  # p-values (two-sided) via t = r * sqrt((n-2)/(1-r^2))
  pvec <- rep(NA_real_, length(rvec))
  valid <- which(!is.na(rvec) & nvec >= 3)
  if (length(valid) > 0) {
    r_ok <- rvec[valid]
    n_ok <- nvec[valid]
    tval <- r_ok * sqrt((n_ok - 2) / pmax(1e-12, 1 - r_ok^2))
    pvec[valid] <- 2 * stats::pt(-abs(tval), df = n_ok - 2)
  }

  tibble::tibble(r = rvec, p = pvec, n = nvec)
}
```

**Run manual correlation for all motifs:**

We iterate over per-motif overview tables from `fp_aligned_normalized_filtered_manifest`, load their **quantile-normalized footprint score** matrices, extract the **TF expression vector** from `strict_rna` (renamed to sample `id`), align columns, and compute correlations.

```r
# Utility: extract TF expression vector for a given HGNC across matched samples
get_tf_expr <- function(tf_name, strict_rna, sample_ids) {
  tf_row <- strict_rna[strict_rna$HGNC == tf_name, , drop = FALSE]
  if (nrow(tf_row) == 0) return(NULL)
  as.numeric(tf_row[ , sample_ids, drop = TRUE])
}

# Iterate per motif
corr_results <- list()

for (k in seq_len(nrow(fp_aligned_normalized_filtered_manifest))) {
  ofile <- fp_aligned_normalized_filtered_manifest$overview_file[k]
  tf    <- fp_aligned_normalized_filtered_manifest$tf[k]  # assuming manifest has TF column
  if (is.na(ofile) || !file.exists(ofile)) next

  ov <- readr::read_tsv(ofile, show_col_types = FALSE)

  # Expect footprint score columns = sample ids; keep only matched 'common_ids'
  sample_cols <- intersect(common_ids, colnames(ov))
  if (length(sample_cols) < 3) next

  # Extract TF expression vector for this TF
  tf_expr <- get_tf_expr(tf, strict_rna, sample_cols)
  if (is.null(tf_expr)) next

  # Build matrix of footprint scores (rows = TFBS rows)
  X <- as.matrix(ov[, sample_cols, drop = FALSE])

  # Correlate per-row
  cw <- rowwise_cor(X, tf_expr, method = "pearson", min_non_na = min_non_na_corr)

  # Bind identifiers + optional annotations
  out <- dplyr::bind_cols(
    ov |> dplyr::select(dplyr::any_of(c(
      "TFBS_chr","TFBS_start","TFBS_end","TFBS_strand",
      "peak_ID","motif","HGNC"
    ))),
    cw
  )

  # Keep only those with sufficient n
  out <- out |> dplyr::filter(!is.na(r), n >= min_non_na_corr)

  # Save per-motif (optional)
  out_file <- file.path(fp_outdir, "manual_corr", paste0(tf, ".corr.tsv"))
  dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
  readr::write_tsv(out, out_file)

  corr_results[[tf]] <- out
}

# Combine all motifs into one table
corr_tbl <- dplyr::bind_rows(corr_results, .id = "TF")
readr::write_csv(corr_tbl, file.path(fp_outdir, glue("fp_corr_all_manual_{db}.csv")))
```

---

## 7) Filter Correlated TFBS + Export (CSV / BED)

Combine (from helper) or use the `corr_tbl` to filter on `p` and `r` thresholds, and write outputs—including an optional BED for IGV.

### 7A) Using helper outputs
```r
combined <- tf_corr_footprints_filter(
  fp_corr_manifest,
  p_thr  = threshold_fp_tf_corr_p,
  r_thr  = threshold_fp_tf_corr_r,
  output_bed = out_root  # will write per-TF BEDs; adjust as needed
)

fp_score      <- combined$fp_score
fp_bound      <- combined$fp_bound
fp_annotation <- combined$fp_annotation

readr::write_csv(fp_score,      file.path(fp_outdir, glue("fp_score_strict_tf_filtered_corr_{db}.csv")))
readr::write_csv(fp_bound,      file.path(fp_outdir, glue("fp_bound_strict_tf_filtered_corr_{db}.csv")))
readr::write_csv(fp_annotation, file.path(fp_outdir, glue("fp_annotation_strict_tf_filtered_corr_{db}.csv")))
```

### 7B) Manual: filter and write BED

```r
corr_sig <- corr_tbl |>
  dplyr::filter(!is.na(p), p <= threshold_fp_tf_corr_p, r >= threshold_fp_tf_corr_r)

readr::write_csv(corr_sig, file.path(fp_outdir, glue("fp_corr_sig_manual_{db}.csv")))

# Optional: BED (chr, start, end, name, score, strand)
bed <- corr_sig |>
  dplyr::transmute(
    chrom  = TFBS_chr,
    start  = TFBS_start,
    end    = TFBS_end,
    name   = paste0(TF, ":", HGNC, ":", peak_ID),
    score  = pmin(1000, round(1000 * r)), # scaled r to [0..1000]
    strand = if ("TFBS_strand" %in% names(corr_sig)) TFBS_strand else "."
  )

bed_file <- file.path(fp_outdir, glue("fp_corr_sig_manual_{db}.bed"))
readr::write_tsv(bed, bed_file, col_names = FALSE)
```

---

## 8) Per‑TF All‑TFBS Predictions (optional)

If you want every TFBS row scored against **one TF’s** expression (e.g., HNF4A), use:

```r
tf_vec <- strict_rna |>
  dplyr::filter(HGNC == "HNF4A") |>
  dplyr::select(-ensembl_gene_id, -HGNC) |>
  simplify2array()

res <- tf_corr_footprints_all_tfbs(
  fp_manifest = fp_aligned_normalized_filtered_manifest,
  tf_name     = "HNF4A",
  tf_expr     = tf_vec,
  out_dir     = file.path(out_root, "benchmark_tf_binding_sites_prediction/predicted_all_tfbs")
)
res$files
```

---

## 9) Build GRN set (strict)

Use the filtered footprint matrices with **ATAC** and **RNA** to build the strict GRN object.

```r
# If you used the helper in 7A:
#   fp_score, fp_bound, fp_annotation are already filtered
# If you used manual path (7B), construct equivalents before building.

strict_set <- build_grn_set(
  fp_score      = fp_score,
  fp_bound      = fp_bound,
  fp_annotation = fp_annotation,
  atac_score    = atac_score,
  atac_overlap  = atac_overlap,
  rna           = strict_rna,          # strict matched RNA subset
  metadata      = strict_metadata,     # strict sample table
  tf_list       = tf_list,
  motif_db      = motif_db,
  label_col     = "strict_match_rna",
  expected_n    = expected_strict_n
)

strict_set <- filter_by_min_bound(strict_set, min_bound = 1L)
```

---

## 10) Reproducibility / Sanity Checks

- `length(intersect(colnames(atac_score), colnames(rna_mat)))` must equal number of matched samples.  
- Always **print and inspect the matched sample IDs** used for correlation. Misaligned columns cause silent errors.  
- Check the distribution of per-row `n` in `rowwise_cor` outputs to ensure adequate paired counts.  
- Consider `spearman` if you expect monotonic but non-linear relationships.

---

## 11) Outputs Summary

- `fp_manifest.csv` – raw manifest of overview files  
- `fp_scores_qn_{db}.csv` – quantile-normalized footprint scores  
- `fp_aligned_normalized_filtered_manifest_{db}.csv` – post-filter manifest  
- `fp_aligned_normalized_filtered_corr_manifest_{db}.csv` – helper correlation outputs  
- `fp_corr_all_manual_{db}.csv` – manual correlation table (all motifs)  
- `fp_corr_sig_manual_{db}.bed` – BED of significant TFBS after manual filtering  
- `*strict_tf_filtered_corr_{db}.csv` – helper-filtered footprint score/bound/annotation tables  
- GRN object (`strict_set`) – for network construction / visualization downstream

---

### Notes

- If any helper is unavailable, rely on the **manual correlation** section; it is model-free, transparent, and fast enough for thousands of TFBS rows.  
- For extremely large matrices, consider chunking by motif or using `data.table::fread/fwrite` for speed.  
- For TF→gene edges downstream, integrate ATAC→gene link evidence (co-accessibility, enhancer–gene links, promoter overlap) and gene expression changes.
