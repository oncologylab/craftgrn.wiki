This page documents **correlation‑based refinement** in `episcope`, which turns
candidate enhancer→gene and TF→gene associations into **data‑supported regulatory
edges** using across‑sample correlations.

> Modules covered:  
> • **`atac_gene_correlation()`** (alias: `correlate_atac_to_gene()`) — refines enhancer→gene links by correlating **ATAC accessibility** with **RNA expression**.  
> • **`fp_gene_correlation()`** (alias: `correlate_fp_to_gene()`) — quantifies TF→gene regulatory activity by correlating **footprint scores** with **RNA expression**.


- asdfasdfasdfasdfadsfasd
- asdfasdfasdfasdfadsfasd

1. 1231212
2. asdfasd

asdfasd*fasd*fasdfadsfasd


for example I am calling a function `functionA` to do peak calling

```
library(ggplot2)

```

# h1
## h2
### h3

adsfalsfjkasdljfads

---

---



---

## Concept

### 1) ATAC to RNA (enhancer→gene refinement)

![ATAC to gene correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_atac_to_gene.png)

Given a set of candidate enhancer→gene pairs (from GeneHancer / promoter windows / Hi‑C),
we test, **across matched samples**, whether accessibility of each **ATAC peak** is
correlated with **expression of its connected gene**. Significant correlations (after
BH‑FDR) constitute **supported enhancer→gene links**.

### 2) Footprint ↔ RNA (TF→gene activity)

![Footprint to gene correlation](https://github.com/oncologylab/episcope/raw/main/figures/correlate_fp_to_gene.png)

For enhancer→gene pairs that survive step 1, we map **TF footprints** within the
enhancer’s ATAC peak to the target gene and test whether **footprint activity** correlates
with **gene expression** across samples. Significant correlations (BH‑FDR) are
interpreted as **putative TF→gene regulation** conditioned on the enhancer context.

---

## When to use these modules

- You have matched cohorts (≥3 samples) with **ATAC** and **RNA‑seq** (plus
  **footprint scores** from [fptools](https://github.com/oncologylab/fptools) or
  [TOBIAS](https://github.com/loosolab/TOBIAS)).
- You’ve already produced candidate priors (GeneHancer / TSS windows / Hi‑C) and
  completed footprint **alignment, normalization, and TF assignment**.
- You want **data‑driven pruning** of priors and **quantitative TF activity** to genes.

---

## Inputs & assumptions

- `grn_set`: the working container produced by earlier `episcope` steps, with:
  - `atac_score` (matrix‑like tibble: `atac_peak` + sample columns)
  - `fp_score`   (matrix‑like tibble: `peak_ID` + sample columns; aligned to `fp_annotation`)
  - `fp_annotation` (maps `fp_peak` ⇄ `atac_peak`, includes `tfs`, `motifs`)
  - `rna` (gene expression table; accepts **HGNC** and/or **ENSEMBL** IDs)
  - `sample_metadata_used` with `id` matching column names of both ATAC and RNA
- `priors`: enhancer→gene pairs from GeneHancer / TSS‑window / Hi‑C (already formatted
  or passed with a column map).

**Correlation is computed across samples**; more samples generally increase power.
By default we use **Pearson**; **Spearman** is available for robustness.

---

## API

We expose concise snake‑case names and keep legacy aliases for compatibility.

### `atac_gene_correlation()`  _(alias: `correlate_atac_to_gene()`)_

Refine enhancer→gene edges via ATAC–RNA correlation and FDR control.

**Signature (conceptual)**

```r
atac_gene_correlation(
  grn_set,
  priors,                                  # GH/TSS/Hi-C table
  priors_cols = list(chrom="chrom", start="start", end="end",
                     gene="connected_gene", id=NULL, conf=NULL),
  gene_id_mode = c("both","ensembl","hgnc"),
  fdr = 0.05,
  r_abs_min = 0.30,                         # |r| threshold
  keep_positive_only = FALSE,               # if TRUE, keep r > 0 only
  workers = max(1L, parallel::detectCores() - 1L)
)
```

**Returns**

- `atac_gene_corr_kept` — filtered table with (`atac_peak`, `gene_key`, `r_atac`,
  `p_adj_atac`, optional prior `id/conf`), suitable for downstream filtering of
  `grn_set`.
- `atac_gene_corr_full` — full correlation results before filtering.

### `fp_gene_correlation()`  _(alias: `correlate_fp_to_gene()`)_

Quantify TF→gene activity by correlating **footprint scores** in each enhancer’s
footprint(s) to the **target gene** expression, restricted to ATAC→gene pairs kept
by the previous step.

**Signature (conceptual)**

```r
fp_gene_correlation(
  grn_set,
  atac_gene_corr_kept,                      # output from atac_gene_correlation()
  fdr = 0.05,
  r_abs_min = 0.30,                         # |r| threshold
  keep_positive_only = FALSE,               # if TRUE, keep r > 0
  method = c("pearson","spearman"),
  workers = max(1L, round(parallel::detectCores(logical = TRUE)/2))
)
```

**Returns**

- `fp_gene_corr_kept` — TF→gene edges with (`fp_peak`, `atac_peak`, `gene_key`,
  `tfs`, `motifs`, `r_fp`, `p_adj_fp`).
- `fp_gene_corr_full` — full correlation results before filtering.

---

## Typical workflow

```r
# 1) ATAC↔RNA correlation on your priors (GH/TSS/Hi-C)
atk <- atac_gene_correlation(
  grn_set     = strict_set,
  priors      = gh_union,                                # GH alone or GH∪HiC
  priors_cols = list(chrom="chrom", start="start", end="end",
                     gene="connected_gene", id="gh_id", conf="confidence"),
  gene_id_mode   = "both",
  fdr            = 0.05,
  r_abs_min      = 0.30,
  keep_positive_only = FALSE,
  workers        = 12
)

# 2) Shrink the working set to correlated ATAC peaks
strict_set2 <- filter_grn_by_corr(strict_set, atk$atac_gene_corr_kept)

# 3) Footprint↔RNA correlation to estimate TF→gene activity
fp <- fp_gene_correlation(
  grn_set             = strict_set2,
  atac_gene_corr_kept = atk$atac_gene_corr_kept,
  fdr            = 0.05,
  r_abs_min      = 0.30,
  keep_positive_only = False,
  method         = "pearson",
  workers        = 16
)
```

The resulting `atk$atac_gene_corr_kept` and `fp$fp_gene_corr_kept` feed directly into
basal GRN construction, condition lighting, differential GRN, and visualization.

---

## Details & choices

### Identifier handling

- `gene_id_mode = "both"` accepts **HGNC** and **ENSEMBL**; HGNC is preferred when
  both are present. You can force `"ensembl"` or `"hgnc"` for strict matching.
- Peaks are expected as `"chr:start-end"` strings; the module parses and intersects
  them with prior regions (via `valr::bed_intersect` in the reference implementation).

### Statistics

- **Per pair** Pearson (default) or Spearman correlation across samples.
- Exact `p` computed analytically for Pearson; BH FDR applied **across all tested
  pairs in the step**.
- Filters: `p_adj < fdr` and `|r| ≥ r_abs_min`; optionally `r > 0` if
  `keep_positive_only = TRUE`.

### Parallel performance

- Both functions chunk the pairs and use `future.apply`/`furrr` workers.
- Correlation is compute‑bound; increase `workers` conservatively based on cores
  and memory.

---

## Outputs (schema)

**ATAC result (`atac_gene_corr_kept`)**

| column        | type     | description                                   |
|---------------|----------|-----------------------------------------------|
| `atac_peak`   | chr      | peak ID (`chr:start-end`)                     |
| `gene_key`    | chr      | HGNC or ENSEMBL                               |
| `r_atac`      | dbl      | correlation coefficient                       |
| `p_adj_atac`  | dbl      | BH‑adjusted p‑value                           |
| `gh_id`       | chr?     | prior edge id (if provided)                   |
| `gh_conf`     | dbl?     | prior confidence (if provided)                |

**FP result (`fp_gene_corr_kept`)**

| column        | type | description                                               |
|---------------|------|-----------------------------------------------------------|
| `fp_peak`     | chr  | footprint peak ID (`chr:start-end`)                       |
| `atac_peak`   | chr  | parent ATAC peak                                          |
| `gene_key`    | chr  | target gene                                               |
| `tfs`         | chr  | assigned TF symbol(s)                                     |
| `motifs`      | chr  | contributing motif(s)                                     |
| `r_fp`        | dbl  | footprint↔RNA correlation                                 |
| `p_adj_fp`    | dbl  | BH‑adjusted p‑value                                       |

---

## QC & troubleshooting

- **No overlapping sample IDs** → ensure `sample_metadata_used$id` matches column
  names in both `atac_score` and `rna` (and `fp_score` for TF step).
- **All p‑values NA** → too few shared samples (`n < 3`) or constant vectors after
  normalization; relax filters or check quantile normalization upstream.
- **Excess negatives** → set `keep_positive_only = TRUE` if your biology expects
  primarily activating links; otherwise keep both signs for repression detection.
- **Sparse priors** → broaden priors (±TSS window; Hi‑C rescue) before correlation.

---

## Reproducibility notes

- Upstream footprint alignment and **unique‑peak‑wise quantile normalization**
  should be fixed before running correlations to avoid sample‑specific scaling
  artifacts.
- We recommend setting a fixed random seed when using parallel backends that rely
  on RNG in any downstream steps (not needed for the pure correlation here).

---

## See also

- Prior construction: **`build_regulation_priors()`**  
  <https://github.com/oncologylab/episcope/wiki/build_regulation_priors>
- TF assignment: **`map_tf_to_footprints()`**  
  <https://github.com/oncologylab/episcope/wiki/map_tf_to_footprints>
- Downstream: basal GRN, condition lighting, differential GRN, visualization.

