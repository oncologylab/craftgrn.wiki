# episcope wiki

This wiki documents the current end-to-end GRN pipeline used in episcope. The
workflow is modular and can be toggled on or off per run.

## Pipeline overview
1. **Setup**: load config, validate paths, initialize motif DB.
2. **Step 0**: load footprints and build a strict GRN working set.
3. **Step 1**: predict TF binding sites using FP-TF correlations.
4. **Step 2**: connect TF-occupied enhancers to target genes and generate
   per-condition networks.
5. **Step 3**: differential GRN analysis and topic modeling.

## Pages
- `Predict-TF-binding-sites`
- `Connect-TFs-to-Target-Genes`
- `Build-basal-GRN-&-identify-active-regulatory-edges-per-condition`
- `Perform-differential-GRN-analysis-&-identify-master-TFs`
- `Correlation‑Based-Refinement-of-Regulatory-Links`
- `Interactive-Gene-Regulatory-Network-Visualization`

## Minimal entrypoint
```r
library(episcope)
load_episcope_config("episcope_grn.yaml")
source("R/utils_connect_tf_enhancers_to_target_genes.R")
source("R/utils_config.R")
source("R/utils_load_footprints_process.R")
source("R/utils_grn_diff.R")
source("R/utils_grn_filter.R")
source("R/utils_grn_pipeline.R")
validate_config()
normalize_config_paths()
motif_init <- init_motif_db(db)
motif_db <- motif_init$motif_db
tf_list <- motif_init$tf_list
```

## Module toggles
```r
do_load_footprints_preprocess    <- TRUE
do_tf_binding_sites_prediction   <- TRUE
do_tf_to_target_genes_prediction <- TRUE
do_build_grn                     <- FALSE
do_differential_grn              <- FALSE
do_topic_benchmark               <- FALSE
do_topic_benchmark_sig           <- FALSE
do_topic_subplot_single          <- FALSE
do_topic_subplot_bulk            <- FALSE
do_tf_centric_subplot_single     <- FALSE
do_tf_centric_subplot_bulk       <- FALSE
rerun_benchmark                  <- FALSE
reuse_edge_topics                <- TRUE
topic_benchmark_tag              <- "per_link"
```
