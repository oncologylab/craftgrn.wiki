## Overview (Module 3)
---

### **Input:**

- Per-condition link summary matrices from Module 2
- A metadata table specifying pairwise comparisons to be computed

### **Process:**

1. Compute differential links between specified conditions using the `find_differential_links()` function.
2. Construct regulatory “documents” and train "topic" models using the `train_topic_models()` function.
3. Extract regulatory topics and generate topic summary plots using the `extract_regulatory_topics()` function.
4. Produces interactive per-condition and per-topic differential GRN visualizations using the `build_per_condition_topic_differential_grns()` function.

### **Output:**

- A directory containing differential link tables and volcano plots summarizing changes in TF regulatory potentials for each comparison.
- A weighed `doc_term` matrix combining normalized RNA and footprint data.
- A directory containing topic model outputs and model metrics.
- A directory containing link-topic probability and assignment matrices, topic-wise TF and pathway enrichment statistics, and QC plots.
- A directory containing condition- and topic-level differential GRN visualizations.

---

## Quick start (Module 3)
```r

# Compare and extract differential TF->FP->target links
diff_links <- find_differential_links(
  config = "episcope_grn.yaml",
  compar = "episcope_comparisons.csv", 
  qc = TRUE
  )

# Train topic models & output model metrics by k values
train_topic_models(diff_links)

# Assign links to topics based on link-topic probabilities using user-selected k
extract_regulatory_topics(
  diff_links, 
  k = 10, # selected by user based on second derivatives
  qc = TRUE
  )

# Condition/Topic-level visualizations
build_per_condition_topic_differential_grns(diff_links, k = 10)

```

---
