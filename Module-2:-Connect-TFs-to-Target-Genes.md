# Module 2: Connect TFs to Target Genes

**Input:** 
- Option 1: A combined multi-omic data object containing normalized signal matrices, binary flag matrices, and annotations from Module 1
- Option 2 (if skipping Module 1): A merged TF ChIP-seq/CUT&Tag/CUT&Run peak master tables containing normalized per-condition signal and overlap matrix; a corresponding normalized RNA-seq count matrix; a metadata table mapping samples to conditions; a *.yaml file specifying file paths to input data and other configuration settings 
- *Optional: A 3D chromatin interaction loop file [(example)](link)* 

**Process:** TFBS (predicted from Step 1 or user-supplied) are linked to
candidate target genes using GeneHancer enhancer–gene mappings (default), or
user-defined genomic distance constraints, or user-supplied 3D chromatin
interaction loop file. These options are configured in YAML (e.g., 30kb window
and Hi-C modes).

Generate a TF->target gene link status matrix across all conditions: for a link
to be flagged as 1 in a given condition, both the TF and target gene must be
expressed in that condition, and the corresponding FP/peak must be bound in
that condition.

Per-condition GRN assembly: retain TF->gene links with
`link_status(condition) = 1` and construct a weighted directed GRN. The edge
`link_score` is defined as the product of the TF-specific FP/peak–to–target gene
correlation coefficient (Pearson, Spearman, or Kendall) and the corresponding
FP score. Optional TF->gene RNA correlations may be retained as auxiliary
evidence. If multiple FP/peaks support a TF->gene link, optionally collapse to
TF->gene using a defined aggregator (e.g., max absolute `link_score` or
GeneHancer-weighted sum) while preserving peak/enhancer provenance.

**Output:** (i) a TF->target gene link status matrix produced under
condition-specific TF/target expression and FP-bound gating, (ii) per-condition
TF->target gene tables containing filtered links; outputs are formatted for
direct downstream GRN assembly, differential network analysis, and
visualization. (iii) (optional) a subfolder containing pathway enrichment of
predicted targeted genes for selected TFs (enrichR) (one TF per table) (mode =
"all" or a vector of TFs).

---

## Quick start (Step 2 only)
```r
gh_std <- load_genehancer_panc(
  file.path("inst", "extdata", "GeneHancer_v5.24_elite_panc.csv")
)

# Priors mode (GeneHancer / 30kb / Hi-C) is set in YAML
links <- link_tf_targets(dataset, gh_std = gh_std)
active_links <- extract_active_links_by_condition(dataset, links, qc = TRUE)

# Outputs include link-status matrix and per-condition TF->gene tables
```

---

## Key options (YAML)
- `priors_mode`: genehancer | tss_window | hic
- `tss_window_bp`: 30000
- `hic_loop_file`: path to 3D loop file (if used)

## Outputs (summary)
- TF->target link status matrix (condition-level)
- per-condition TF->target link tables with `link_score`
- optional enrichment tables (enrichR)

## Notes
- Use `dataset` as the combined data object (no `grn_set` in user-facing docs).
- 30kb window and Hi-C options are set in YAML configuration.
- Step 2 only exposes `link_tf_targets()` and `extract_active_links_by_condition()`.
