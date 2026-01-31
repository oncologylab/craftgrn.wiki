## Overview (Module 2)

### **Input:** 
- A combined multi-omic data object containing normalized signal matrices, binary flag matrices, and annotations from Module 1
- *Optional: A 3D chromatin interaction loop file [(example)](link)* 

### **Process:** 
- TFBS (predicted from Step 1 or user-supplied) are linked to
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

### **Output:** (i) a TF->target gene link status matrix produced under
condition-specific TF/target expression and FP-bound gating, (ii) per-condition
TF->target gene tables containing filtered links; outputs are formatted for
direct downstream GRN assembly, differential network analysis, and
visualization. (iii) (optional) a subfolder containing pathway enrichment of
predicted targeted genes for selected TFs (enrichR) (one TF per table) (mode =
"all" or a vector of TFs).

---

## Quick start (Module 2)
```r

# Connect TFBS (from Module 1) to potential target genes based on regulatory priors (genehancer|tss_window|loop_file) set in .yaml file and perform correlation analyses
links <- link_tf_targets(data_object) 

# Identify per-condition active TF->TFBS->Target links
active_links <- extract_active_links_by_condition(data_object, links, qc = TRUE)

```

---

**Key options (YAML)**
- `priors_mode`: genehancer | tss_window | loop_file
- `tss_window_bp`: 30000
- `loop_file`: path to 3D loop file (if used)

