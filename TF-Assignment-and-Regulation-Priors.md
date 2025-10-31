> Map transcription factors (TFs) to **their** footprints and expand them into **TF→enhancer→gene** priors using GeneHancer, TSS proximity, or Hi‑C contacts. This page documents two tightly linked modules:
>
> 1) `map_tf_to_footprints()` — assign regulators by correlating **footprint scores** with **TF RNA** across matched samples.  

![TF assignment by footprint–TF correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_atac_to_gene.png)

> 2) `build_regulation_priors()` — generate TF→gene candidate edges from **GeneHancer**, **TSS ±window**, or **Hi‑C** (optionally snapped to ATAC peaks and gated by TF footprints).


![TF assignment by footprint–TF correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_fp_to_gene.png)

This schematic shows how motif‑family footprints are correlated with TF mRNA across individuals; strong, significant correlations (R≫0; FDR<0.05) identify the **active regulator** for each footprint, which is then projected to target genes through regulation priors.


## Pre‑requisites and compatibility

- **Footprint inputs** must be produced by mainstream tools: [`fptools`](https://github.com/oncologylab/fptools) (recommended) or **TOBIAS**.  
  Use [`load_footprints`](../load_footprints) to:
  - align motif‑redundant footprints to consensus **`peak_ID`**,
  - **quantile‑normalize** scores **by unique `peak_ID`**, and
  - produce aligned `fp_score`, `fp_bound`, and `fp_annotation` tables.  
- **Motif databases:** JASPAR2024 or HOCOMOCOv13 (episcope expects de‑duplicated **motif clusters → TF gene symbols**).  
- **Matched RNA:** use a normalized gene expression matrix (e.g., DESeq2 normalized counts, TPM).

---

## 1) `map_tf_to_footprints()` — assign regulators by correlation

### Purpose
Resolve motif redundancy and assign **the most likely TF** to each footprint **using data evidence**, not motif names alone.

### Inputs
- `fp_score` — footprint score matrix (rows = `peak_ID`, cols = samples) aligned & normalized.  
- `rna_table` — gene expression matrix (rows = genes, cols = samples) for the **same** samples.  
- `motif_db` — motif cluster definition with mappings to TF symbols.  
- `tf_list` — TF symbols to consider (usually derived from `motif_db`).  
- `metadata` — sample table that maps ATAC to RNA sample IDs (when names differ).

### Core method
For each footprint (row):
1. Identify candidate TFs from its **motif cluster**.  
2. Correlate the footprint score across samples with each candidate TF’s RNA across the **matched** set.  
3. Keep pairs passing significance thresholds; assign the **best TF** by the highest |r| (default uses **positive r**).  
4. Adjust p‑values across all tested footprint–TF pairs (Benjamini–Hochberg).

### Recommended parameters
| Argument | Default | Notes |
|---|---:|---|
| `method` | `"pearson"` | `"spearman"` available for robustness |
| `r_threshold` | `0.3` | require positive correlation ≥ 0.3 |
| `fdr_threshold` | `0.05` | BH‑adjusted p‑value cutoff |
| `min_samples` | `5` | min non‑NA points for correlation |
| `keep_sign` | `"positive"` | `"any"` to allow negative r (rare) |
| `split_dimers` | `TRUE` | split comma‑separated TFs per footprint row |

### Output
A list of aligned tibbles:
- `assignments` — one row per footprint with the selected TF (columns: `peak_ID`, `tf`, `r`, `p`, `fdr`, `assigned = TRUE/FALSE`).  
- `fp_tf_corr` — long table of **all** tested footprint–TF pairs (r, p, FDR).  
- `fp_score`, `fp_bound`, `fp_annotation` — subset aligned to **kept** footprints, preserving input row order.

### Quick start
```r
tf_map <- map_tf_to_footprints(
  fp_score      = fp_data$fp_score,
  rna_table     = rna$expr,
  motif_db      = motif_cluster_def,
  tf_list       = motif_cluster_def$hgnc,  # unique TF symbols
  method        = "pearson",
  r_threshold   = 0.30,
  fdr_threshold = 0.05,
  min_samples   = 5,
  split_dimers  = TRUE,
  keep_sign     = "positive"
)

# Keep aligned tables for downstream priors & correlation
fp_score_kept      <- tf_map$fp_score
fp_bound_kept      <- tf_map$fp_bound
fp_annotation_kept <- tf_map$fp_annotation
```

### Practical advice
- Correlation is more stable for TFs with **variable** RNA across samples; filtering low‑variance TFs helps.  
- For AP‑1‑like families, keep motif clusters broad but **require** TF–footprint correlation to avoid mis‑assignment.  
- Inspect the distribution of r/FDR per TF to choose thresholds appropriate for your cohort size.

---

## 2) `build_regulation_priors()` — TF→gene candidates from GH / TSS / Hi‑C

### Purpose
Expand TF assignments into **TF→enhancer→gene** candidates using one or more sources of regulatory **potential**:

- **`"genehancer"`** — elite GeneHancer elements linked to genes.  
- **`"tss_window"`** — peaks within TSS ± *W* bp of expressed genes.  
- **`"hic"`** — convert loop anchors to candidate enhancer regions paired to promoter‑overlapping genes.

You can **union** or **intersect** sources, optionally **snap** anchors to ATAC peaks, and **gate** by presence of TF footprints.

### Common inputs
- `fp_annotation` — footprint annotation table (must include `fp_peak` ↔ `atac_peak`).  
- `atac_score`/`atac_overlap` — ATAC peak tables from `load_footprints`.  
- `rna_table` — gene expression for filtering expressed genes (optional).

### Method‑specific notes

#### A) GeneHancer
```r
priors_gh <- build_regulation_priors(
  source    = "genehancer",
  genehancer_tbl = gh_elite_tbl,      # preloaded GH vX.Y
  min_gene_expr  = 1,                 # optional filter
  tf_assignments = tf_map$assignments # to attach TFs onto footprints in GH loci
)
```

#### B) TSS ±window
```r
priors_tss <- build_regulation_priors(
  source      = "tss_window",
  genome      = "hg38",
  window_bp   = 30000L,         # ±30 kb
  expressed_genes = rna$genes,  # optional: restrict to expressed genes
  attach_peaks    = TRUE        # map footprints/ATAC to TSS windows
)
```

#### C) Hi‑C loops → GH‑like rows
```r
priors_hic <- build_regulation_priors(
  source         = "hic",
  loops_df       = hic_loops,           # columns Lchr/Lstart/Lend/Rchr/Rstart/Rend
  gene_annot     = gene_annot_hg38,     # has TSS and HGNC
  prom_up_bp     = 5000L,
  prom_down_bp   = 5000L,
  use_peaks      = TRUE,                # snap anchors to overlapping ATAC peaks
  require_footprint = FALSE,            # TRUE to keep only footprinted peaks
  nearest_gene_max_bp = 10000L,         # rescue when no promoter overlap
  dense          = TRUE,                # emit all peak↔gene combos per eligible loop
  add_rank_cols  = TRUE                 # adds distance/ABC‑like helpers
)
```

> **Under the hood:** episcope converts loop anchors to GH‑like rows (`chrom`,`start`,`end`,`connected_gene`, `gh_id`,`confidence`,`source`) using **strand‑aware promoter windows**, optional **peak snapping**, optional **footprint gating**, and optional **nearest‑gene rescue**. See also `hic_to_reg_links()` in the API for a lower‑level converter.

### Merging multiple sources
```r
priors <- dplyr::bind_rows(
  dplyr::mutate(priors_gh,  source = "GeneHancer"),
  dplyr::mutate(priors_hic, source = "HiC")
) |>
  dplyr::distinct(chrom, start, end, connected_gene, .keep_all = TRUE)
```

### Output schema (common)
- `chrom, start, end` — candidate enhancer/anchor region (possibly snapped to ATAC peak).  
- `connected_gene` — target gene symbol/ID.  
- `gh_id` — synthetic or original element ID.  
- `confidence` — source‑specific score (numeric).  
- `source, feature_name, is_elite_elem` — provenance fields.  
- Optional ranking columns: `distance_to_tss`, `activity_contact`, etc.

---

## Putting it together

After TF assignment and priors construction, refine to **data‑supported** edges:
```r
# ATAC ↔ gene correlation (enhancer→gene gate)
atac_gene <- correlate_atac_to_genes(
  grn_set   = list(fp_score = fp_score_kept,
                   fp_bound = fp_bound_kept,
                   fp_annotation = fp_annotation_kept,
                   atac_score = atac_score,
                   atac_overlap = atac_overlap,
                   rna = rna$expr),
  gh_tbl    = priors,
  gh_cols   = list(chrom="chrom", start="start", end="end",
                   gene="connected_gene", id="gh_id", conf="confidence"),
  gene_mode = "both",
  fdr       = 0.05,
  r_abs_min = 0.30
)

# Footprint ↔ gene correlation (TF activity gate)
fp_gene <- correlate_fp_to_gene(
  fp_score   = fp_score_kept,
  rna_table  = rna$expr,
  assignments= tf_map$assignments,
  fdr        = 0.05,
  r_abs_min  = 0.30
)

# Basal GRN (dataset‑specific)
grn_basal <- build_basal_grn(priors, atac_gene, fp_gene)
```

---

## Tips & QC

- **Benjamini–Hochberg once** across the combined footprint–TF table to control FDR coherently.  
- Enforce `p_adj ≥ p` after adjustment (floating point safety).  
- Keep `peak_ID` ordering stable from alignment → assignment → priors → correlation.  
- For Hi‑C, consider limiting to **intra‑chromosomal** loops and add **distance/ranking** helpers for prioritization.  
- Store per‑module manifests (`*_manifest.csv`) for reproducibility.

---

## See also

- [`load_footprints`](../load_footprints) — alignment & quantile normalization for footprint matrices  
- [`correlate_atac_to_gene`](../correlate_fp_to_gene) — downstream refinement gates  
- [`build_basal_grn`](../build_basal_grn) — assemble condition‑specific GRNs

---

**Last updated:** 2025‑10‑30 · Maintainer: Yaoxiang Li
