Episcope - Integrative ATAC-RNA Framework for Condition-Specific Gene Regulatory Networks
===========================================================================================

[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg?style=plastic)](https://github.com/oncologylab/episcope)
[![License](https://img.shields.io/badge/license-MIT-green.svg?style=plastic)](https://github.com/oncologylab/episcope/blob/main/LICENSE)
[![Bioconductor](https://img.shields.io/badge/install%20via-BiocManager-orange.svg?style=plastic)](https://bioconductor.org)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg?style=plastic)](https://github.com/oncologylab/episcope/graphs/commit-activity)
[![publication](https://img.shields.io/badge/Publication-in%20prep-blue.svg?style=plastic)]()

---

## Introduction

**Episcope** is a modular, reproducible framework for building and analyzing **condition-specific gene regulatory networks (GRNs)** from **chromatin accessibility (ATAC)** and **transcriptomic (RNA)** data with footprinting support.

It extends classical ATAC-seq footprinting to **integrative GRN modeling**, enabling users to:

- Load ATAC peak sets, **footprint scores** (from mainstream pipelines), and matched RNA-seq quantifications  
- Align motif-redundant footprints to consensus sites and **bias-correct** footprint intensity  
- Correlate TF binding evidence with TF expression to refine footprint→TF assignments  
- Build **regulatory priors** (GeneHancer, TSS ±30 kb, Hi-C enhancer-promoter)  
- Infer data-specific **TF→enhancer→gene** networks; perform condition lighting and differential GRN analysis  
- Visualize topic- and TF-centric subnetworks (pairwise or delta views)-
- *Perturbation datasets (KO/KD, drug, CRISPRi/a) can be imported and used for **validation** of inferred GRNs*

---

## Installation

Episcope is an R package available on GitHub.

```r
# Using remotes
remotes::install_github("oncologylab/episcope")

# or using pak
pak::pak("oncologylab/episcope")
```

Dependencies (Bioconductor and CRAN):
```r
install.packages(c("visNetwork", "igraph", "ggplot2", "data.table", "BiocManager"))
BiocManager::install(c("DESeq2", "GenomicRanges", "SummarizedExperiment"))
```

---

## Usage Overview

Episcope runs as a 3-step pipeline on a combined data object (`dataset`) and
keeps per-step logic behind two primary functions.

```r
library(episcope)

# Step 1: load data and correlate FP to target genes
dataset <- load_data(
  config = "episcope_grn.yaml",
  genome = "hg38",              # or "mm10"
  gene_symbol_col = "HGNC"
)
fp_links <- correlate_fp_to_target_genes(
  dataset,
  method = c("pearson", "spearman", "kendall"),
  mode = c("canonical", "all")  # default uses half cores
)

# Step 2: link TFs to targets and extract active links by condition
gh_std <- load_genehancer_panc(
  file.path("inst", "extdata", "GeneHancer_v5.24_elite_panc.csv")
)
links <- link_tf_targets(dataset, gh_std = gh_std)
active_links <- extract_active_links_by_condition(dataset, links, qc = TRUE)

# Step 3: differential GRN analysis and topic modeling
diff_links <- find_differential_links(active_links, qc = TRUE)
run_model_selection(diff_links)
run_topic_model(diff_links)
run_condition_heatmap(diff_links)
run_condition_pathway(diff_links)
run_condition_grn_plot(diff_links)
run_custom_grn_plot(diff_links)
```

---

## Modules Overview

Episcope provides 3 steps, each with two primary functions.

### [**Step 1: Predict TF binding sites**](https://github.com/oncologylab/episcope/wiki/Predict-TF-binding-sites)
Alignment uses PWM clusters, genomic location, and FP score similarity; supports
hg38 and mm10. Step 1 only exposes `load_data()` and
`correlate_fp_to_target_genes()` (no `peak_ID` specification; defaults to half
cores; no `min_non_na` parameter shown).

### [**Step 2: Connect TFs to target genes**](https://github.com/oncologylab/episcope/wiki/Connect-TFs-to-Target-Genes)
GeneHancer is the default (`load_genehancer_panc()`), with 30kb and Hi-C options
configured in YAML. Step 2 exposes `link_tf_targets()` and
`extract_active_links_by_condition()` on the combined `dataset` object.

### [**Step 3: Differential GRN analysis and topic modeling**](https://github.com/oncologylab/episcope/wiki/Perform-differential-GRN-analysis-&-identify-master-TFs)
`find_differential_links()` wraps differential link computation and bulk
filtering with automatic QC (`qc = TRUE` by default). Topic analysis uses
`run_model_selection()`, `run_topic_model()`, `run_condition_heatmap()`,
`run_condition_pathway()`, `run_condition_grn_plot()`, and
`run_custom_grn_plot()`.

---

## Pipelines

episcope supports multiple orchestrated pipelines:

- **Snakemake** - scalable, HPC-optimized  
- **Nextflow** - reproducible, cloud-ready  
- **R scripts** - local exploratory runs

👉 https://github.com/oncologylab/episcope_snakemake  
👉 https://github.com/oncologylab/episcope_nextflow

---

## Help and Documentation

- 📘 Docs https://github.com/oncologylab/episcope/wiki  
- ❓ FAQ https://github.com/oncologylab/episcope/wiki/FAQ  
- 🐛 Bug report https://github.com/oncologylab/episcope/issues

---

## How to Cite

Li, Y., Yi, C. *et al.* (in preparation).  
**Episcope:** Integrative ATAC-RNA framework for condition-specific gene regulatory network analysis.

---

## License

This project is licensed under the [GNU General Public License v3.0](https://github.com/oncologylab/episcope/blob/main/LICENSE.md).
