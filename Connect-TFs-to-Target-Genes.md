**Input:** A normalized RNAseq count table; a meta table; *optional* binding probability overviews for all expressed TFs from previous step, ATAC or ChIPseq or CUT&Tag or CUT&Run peak table (single or combined); *optional* a loop file from a 3D chromatin-interaction assay.

**Process:** Link predicted or user-provied TFBS to candidate target genes using GeneHancer database or user-defined genomic distance or user-provided 3D loop file, compute regulatory probabilities of TF-gene pairs.

**Output:** A folder containing a full regulatory probability table for each expressed TF.

---

## Contents
- [What this step does](#what-this-step-does)
- [Prerequisites](#prerequisites)
- [Concept](#concept)
- [Quick start](#quick-start-exact-pipeline)
- [Construct regulatory priors](#construct-regulatory-priors)
- [ATAC–RNA correlation (enhancer→gene gate)](#atacrna-correlation-enhancergene-gate)
- [Footprint–RNA correlation (tf→gene activity)](#footprintrna-correlation-tfgene-activity)
- [Outputs](#outputs)
- [Recommended parameters](#recommended-parameters)
- [Quality checks](#quality-checks)
- [Common issues](#common-issues)
- [API surface](#api-surface)
- [Changelog](#changelog)

---

## What this step does

**Goal.** Take footprint‑assigned ATAC peaks and connect them to **target genes** using prior knowledge and across‑sample correlations.

1) Build **regulatory priors** (GeneHancer ELITE or windowed TSS).  
2) Refine **peak→gene** pairs by **ATAC–RNA** correlation with FDR control.  
3) Quantify **TF→gene** activity by **footprint–RNA** correlation within those peak→gene pairs.  
4) Emit **TF–peak–gene** triplets with correlation statistics for downstream modules.

---

## Prerequisites

- Completed footprint **alignment + quantile normalization** and **TF assignment** (previous page).  
- Matched **ATAC** and **RNA** sample IDs (strict mapping used here).  
- Thresholds loaded from your YAML config via `load_episcope_config()` (see variable names below).

```r
library(episcope)
load_episcope_config("episcope_grn.yaml")
```

---

## Concept

### 1) ATAC ↔ RNA (enhancer→gene refinement)

![ATAC to gene correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_atac_to_gene.png)

Given candidate enhancer→gene pairs (from GeneHancer / TSS windows), test **across samples** if accessibility of each **ATAC peak** correlates with its **connected gene** expression. Significant pairs (BH‑FDR) are **supported enhancer→gene links**.

### 2) Footprint ↔ RNA (TF→gene activity)

![Footprint to gene correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_fp_to_gene.png)

For supported enhancer→gene pairs, correlate **footprint scores** for TFs in that enhancer’s peak against **target gene** expression across samples. Significant pairs (BH‑FDR) are **putative TF→gene regulations** conditioned on the enhancer.

---

## Quick start

> This chunk starts from the aligned/normalized footprints and builds the working set, priors, and correlations to produce TF–peak–gene triplets. It assumes thresholds come from the loaded config:
> `threshold_atac_gene_corr_p`, `threshold_atac_gene_corr_abs_r`, `threshold_fp_gene_corr_p`, `threshold_fp_gene_corr_abs_r`.

```r
# Build the working set (strict sample matching)
strict_set <- build_grn_set(
  fp_score      = fp_score,
  fp_bound      = fp_bound,
  fp_annotation = fp_annotation,
  atac_score    = atac_score,
  atac_overlap  = atac_overlap,
  rna           = strict_rna,          # strict matched RNA subset
  metadata      = stric_metadata,      # strict metadata table (must contain 'id')
  tf_list       = tf_list,
  motif_db      = motif_db,
  label_col     = "strict_match_rna",
  expected_n    = 23
)
strict_set <- filter_by_min_bound(strict_set, min_bound = 1L)

# ---- Priors ----
# Option A: GeneHancer ELITE (pancreas subset provided in inst/extdata)
gh_std <- load_genehancer_panc(file.path("inst","extdata","GeneHancer_v5.24_elite_panc.csv"))

# Option B: windowed TSS priors (example: ±30kb), requires a gene annotation (see next section)
# gene_annot_ref_hg38 <- episcope_build_gene_annot("hg38")
# gh_std <- episcope_make_windowed_gh(
#   peaks      = strict_set$atac_score,          # accepts 'atac_peak' or 'peak_ID'
#   genes      = unique(c(strict_set$rna$HGNC, strict_set$rna$ensembl_gene_id)),
#   flank_bp   = 30000,
#   mode       = "TSS",
#   gene_annot = gene_annot_ref_hg38,
#   id_col     = "HGNC"                           # or "ensembl_gene_id"
# )

options(future.globals.maxSize = 64 * 1024^3)

# 1) ATAC↔RNA correlations on priors (gate peak→gene)
atac_res <- correlate_atac_to_genes(
  grn_set   = strict_set,
  gh_tbl    = gh_std,
  gene_mode = "both",
  fdr       = threshold_atac_gene_corr_p,
  r_abs_min = threshold_atac_gene_corr_abs_r
)

# Reduce the working set to peaks supported by ATAC→gene correlations
strict_set_filtered <- filter_grn_by_corr(strict_set, atac_res$atac_gene_corr_kept)

# 2) Footprint↔RNA correlations (gate TF→gene within supported peaks)
fp_res <- correlate_fp_to_genes(
  grn_set             = strict_set_filtered,
  atac_gene_corr_kept = atac_res$atac_gene_corr_kept,
  fdr       = threshold_fp_gene_corr_p,
  r_abs_min = threshold_fp_gene_corr_abs_r,
  workers   = 15
)

# (Optional) Export TF–peak–gene triplets
readr::write_csv(fp_res$fp_gene_corr_kept,
  "/data/homes/yl814/episcope_test/nutrient_stress/tf_peak_gene_triplets_kept.csv")
readr::write_csv(atac_res$atac_gene_corr_kept,
  "/data/homes/yl814/episcope_test/nutrient_stress/atac_gene_pairs_kept.csv")
```

---

## Construct regulatory priors

Two interchangeable options:

### GeneHancer ELITE
`load_genehancer_panc()` normalizes GH columns to a standard schema: `chrom,start,end,connected_gene,gh_id,confidence`. Use when GH ELITE is preferred or required for comparability.

```r
gh_std <- load_genehancer_panc(file.path("inst","extdata","GeneHancer_v5.24_elite_panc.csv"))
```

### Windowed TSS priors
Use `episcope_make_windowed_gh()` to create GH‑like rows by linking peaks to nearby genes.

```r
gene_annot_ref_hg38 <- episcope_build_gene_annot("hg38")  # ensembl-based
gh_std <- episcope_make_windowed_gh(
  peaks      = strict_set$atac_score,  # 'atac_peak' or 'peak_ID'
  genes      = unique(c(strict_set$rna$HGNC, strict_set$rna$ensembl_gene_id)),
  flank_bp   = 30000,
  mode       = "TSS",
  gene_annot = gene_annot_ref_hg38,
  id_col     = "HGNC"
)
```

Both paths yield a table consumable by `correlate_atac_to_genes()`.

---

## ATAC–RNA correlation (enhancer→gene gate)

Refine priors to **data‑supported** enhancer→gene links by correlating ATAC accessibility with RNA for the connected gene across samples.

```r
atac_res <- correlate_atac_to_genes(
  grn_set   = strict_set,
  gh_tbl    = gh_std,
  gene_mode = "both",                      # accept HGNC and Ensembl
  fdr       = threshold_atac_gene_corr_p,  # e.g., 0.05
  r_abs_min = threshold_atac_gene_corr_abs_r   # e.g., 0.30
)
strict_set_filtered <- filter_grn_by_corr(strict_set, atac_res$atac_gene_corr_kept)
```

**Returns**
- `atac_gene_corr_kept` — (`atac_peak`, `gene_key`, `r_atac`, `p_adj_atac`, optional `gh_id`, `gh_conf`).  
- `atac_gene_corr_full` — all tested pairs with raw statistics.

---

## Footprint–RNA correlation (TF→gene activity)

Within the filtered set of enhancer→gene pairs, correlate TF **footprint scores** with **target gene** expression to quantify putative regulation.

```r
fp_res <- correlate_fp_to_genes(
  grn_set             = strict_set_filtered,
  atac_gene_corr_kept = atac_res$atac_gene_corr_kept,
  fdr       = threshold_fp_gene_corr_p,       # e.g., 0.05
  r_abs_min = threshold_fp_gene_corr_abs_r,   # e.g., 0.30
  method    = "pearson",
  workers   = 15
)
tf_peak_gene <- fp_res$fp_gene_corr_kept
```

**Returns**
- `fp_gene_corr_kept` — (`fp_peak`, `atac_peak`, `gene_key`, `tfs`, `motifs`, `r_fp`, `p_adj_fp`).  
- `fp_gene_corr_full` — full statistics before filtering.

---

## Outputs

1) **Enhanced priors (kept):**
   - `atac_res$atac_gene_corr_kept` — supported **peak→gene** pairs with correlation statistics.
2) **TF–peak–gene triplets (kept):**
   - `fp_res$fp_gene_corr_kept` — **TF→(peak)→gene** with footprint correlation statistics.
3) (Optional) CSV exports for reproducibility.

---

## Recommended parameters

| Parameter | Default | Notes |
|---|---:|---|
| gene_mode | both | Prefer HGNC when both present; can force hgnc/ensembl. |
| ATAC–RNA FDR | <= 0.05 | Benjamini–Hochberg across all tested peak→gene pairs. |
| ATAC–RNA \|r\| | >= 0.30 | Absolute correlation cutoff; set higher for stricter links. |
| FP–RNA FDR | <= 0.05 | Benjamini–Hochberg across all tested TF–gene pairs. |
| FP–RNA \|r\| | >= 0.30 | Absolute correlation cutoff for TF activity. |
| keep_positive_only | FALSE | Set TRUE to restrict to activating links (r > 0). |
| workers | auto | Increase conservatively; correlations are compute‑bound. |

> Thresholds can be externalized to a YAML config and read by your `episcope_config.R` loader.

---

## Quality checks

- **Sample ID alignment** — Confirm `strict_set$sample_metadata_used$id` matches column names in both ATAC and RNA (and FP for step 2).  
- **Prior coverage** — Inspect how many GH/TSS windows overlap your ATAC peaks.  
- **Correlation support** — Summary of kept vs tested counts; distribution of `r` and `p_adj`.  
- **Sign direction** — If using both signs, consider annotating “activator” (r > 0) vs “repressor” (r < 0).  
- **Reproducibility** — Save `*_kept.csv` and configuration values alongside results.

---

## Common issues

- **No overlapping samples** — Fix sample name mapping earlier; correlation requires shared IDs.  
- **All p‑values NA** — Too few shared samples (n < 3) or constant vectors; check normalization upstream.  
- **Very sparse priors** — Consider switching to windowed TSS or broadening `flank_bp`.  
- **Too many negatives** — Use `keep_positive_only = TRUE` if your biology expects activation‑dominant links.

---

## API surface

- `build_grn_set()` / `filter_by_min_bound()` — assemble the working container.  
- `load_genehancer_panc()` — normalized GH ELITE loader.  
- `episcope_build_gene_annot()` / `episcope_make_windowed_gh()` — windowed TSS priors.  
- `correlate_atac_to_genes()` / `filter_grn_by_corr()` — enhance priors with ATAC–RNA.  
- `correlate_fp_to_genes()` — quantify TF→gene activity within supported pairs.

---

## Changelog
- 2025‑11‑10 — First version of the enhancer→gene + TF activity correlation page unified to the current workflow; exports TF–peak–gene triplets; figures linked to repo. Maintainer: Yaoxiang Li.
