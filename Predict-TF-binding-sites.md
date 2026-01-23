# Predict TF binding sites

This page documents Step 0 and Step 1 of the current pipeline: loading and
aligning footprints, building the strict GRN working set, and predicting TF
binding sites using FP-TF correlations.

---

## What this step does

**Step 0**
1. Load footprints and (optionally) trim HOCOMOCO manifests.
2. Align footprints using `output_mode = "distinct"`.
3. Load sample metadata, ATAC, and RNA tables.
4. Filter RNA by expression thresholds and build strict/lenient RNA matrices.
5. Build a strict `grn_set` and add expression, bound, and QN slots.
6. Write Step 0 outputs to `predict_tf_binding_sites/`.

**Step 1**
1. Add RNA conditions and assign TFs to footprints.
2. Compute FP-TF correlations (Pearson).
3. Filter significant TFBS and write global and per-condition BEDs.

---

## Inputs
- Footprint files from TOBIAS or fp-tools.
- ATAC master table and RNA matrix.
- `sample_metadata.xlsx` with strict and lenient matching columns.
- Config thresholds from `load_episcope_config()`.

---

## Quick start
```r
# Step 0: footprints + GRN set
fp_cache_dir <- file.path(base_dir, "cache")
fp_manifest <- load_footprints(
  root_dir = fp_root_dir,
  db_name = db,
  out_dir = file.path(fp_cache_dir, paste0("fp_", db))
)

if (db == "HOCOMOCOv13" && !isTRUE(attr(fp_manifest, "from_cache"))) {
  fp_manifest <- fp_manifest_trim(fp_manifest)
  fp_manifest_trim_annots(fp_manifest, n_workers = 18, verbose = TRUE)
}

fp_aligned <- align_footprints(
  fp_manifest,
  mid_slop = 10L,
  round_digits = 1L,
  score_match_pct = 0.8,
  cache_dir = fp_cache_dir,
  cache_tag = db,
  output_mode = "distinct"
)

sample_metadata <- readxl::read_excel(file.path(base_dir, "sample_metadata.xlsx"), na = "NA")
strict_metadata <- sample_metadata |> dplyr::filter(!is.na(strict_match_rna))
lenient_metadata <- sample_metadata |> dplyr::filter(run_grn)

atac_out <- load_atac(readr::read_tsv(file.path(base_dir, "All_ATAC.master_table.narrowpeaks.10mil.txt")))
rna <- readr::read_csv(file.path(base_dir, "HPAFII_AsPC1_Panc1_combined_smallestGroupSize_3_reads_5_filtered_DESeq2_median_of_ratios_normalized.csv"))
rna <- clean_hgnc(rna)
rna <- filter_rna_expr(rna, tf_list, hgnc_col = "HGNC",
  gene_min = threshold_gene_expr, tf_min = threshold_tf_expr, min_samples = 1L)

smap <- dplyr::transmute(strict_metadata, old = strict_match_rna, new = id)
strict_rna <- rna |> dplyr::select(c("ensembl_gene_id", "HGNC", smap$old))
nm <- names(strict_rna); nm[match(smap$old, nm)] <- smap$new
strict_rna <- strict_rna |> `names<-`(nm) |> dplyr::as_tibble()

grn_set <- build_grn_set(
  fp_score = fp_aligned$fp_score,
  fp_bound = fp_aligned$fp_bound,
  fp_annotation = fp_aligned$fp_annotation,
  atac_score = atac_out$score,
  atac_overlap = atac_out$overlap,
  rna = strict_rna,
  metadata = strict_metadata,
  tf_list = tf_list,
  motif_db = motif_db,
  label_col = "strict_match_rna",
  expected_n = 23
)

grn_set <- grn_add_rna_expressed(grn_set, label_col = "strict_match_rna",
  threshold_gene_expr = threshold_gene_expr)
grn_set <- grn_add_fp_score_condition(grn_set, label_col = "strict_match_rna")
grn_set <- grn_add_fp_bound_condition(grn_set, label_col = "strict_match_rna",
  threshold_fp_score = threshold_fp_score)
grn_set <- grn_filter_fp_bound_condition(grn_set, min_bound = 1L, use_parallel = TRUE)
grn_set <- grn_add_fp_score_qn(grn_set, id_col = "peak_ID")

step1_out_dir <- file.path(base_dir, "predict_tf_binding_sites")
write_grn_outputs(grn_set, out_dir = step1_out_dir, db = db, qn_base_dir = base_dir)

# Step 1: TF binding sites
grn_set <- grn_add_rna_condition(grn_set, label_col = "strict_match_rna")
grn_set <- grn_add_fp_tfs(grn_set)
grn_set <- grn_add_fp_score_qn(grn_set, id_col = "peak_ID")
grn_set <- grn_add_fp_tf_corr(grn_set, method = "pearson",
  cores = 20L, chunk_size = 5000L, min_non_na = 5L)

grn_set <- grn_filter_fp_tf_corr(
  grn_set,
  method = "pearson",
  r_thr = threshold_fp_tf_corr_r,
  p_thr = threshold_fp_tf_corr_p,
  set_active = TRUE,
  output_bed = file.path(step1_out_dir, sprintf("fp_predicted_tfbs_%s", db)),
  output_bed_condition = file.path(step1_out_dir, sprintf("fp_predicted_tfbs_%s_by_condition", db)),
  label_col = "strict_match_rna",
  verbose = FALSE
)
write_grn_tf_corr_outputs(grn_set, out_dir = step1_out_dir, db = db)
```

---

## Outputs
- `predict_tf_binding_sites/`:
  - aligned and QN footprint tables
  - TF-FP correlation tables
  - global and per-condition TFBS BEDs

---

## Key parameters
- `threshold_fp_tf_corr_r`, `threshold_fp_tf_corr_p`
- `threshold_gene_expr`, `threshold_tf_expr`, `threshold_fp_score`
- `mid_slop`, `round_digits`, `score_match_pct`
