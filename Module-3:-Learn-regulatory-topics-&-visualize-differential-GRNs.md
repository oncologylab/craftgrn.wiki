## Overview (Module 3)
---

### **Input:**

- Per-condition link summary matrices from Module 2 (TF → FP → target link tables per condition)
- A metadata table specifying pairwise comparisons to compute (e.g., stress vs control per cell line)
- (Optional) Motif/TF-cluster annotations for grouping TFs into cluster-based “documents”

### **Process:**

1. **Compute differential links** with `find_differential_links()`.
   - For each requested comparison, compute stress − control delta links.
   - Apply QC thresholds (TF/gene expression, FP score, link score) and optional sign/direction consistency.

2. **Build joint RNA+FP `doc_term.csv`** inside `train_topic_models()`.
   - Define documents (typically `comparison × TF/TF-cluster × direction`).
   - Create terms as `GENE:<symbol>` (RNA target genes) and `PEAK:<chr:start-end>` (FP peaks).
   - Compute continuous **weights** from effect sizes (RNA: target-gene change magnitude; FP: footprint change magnitude), then aggregate per document by term.
   - **Modality balancing:** rescale within each document so RNA and FP totals are on a comparable scale (joint “min-balance” behavior), preventing one modality from dominating.
   - Write `doc_term.csv` with:
     - `weight`: continuous, scaled contribution of the term in the document
     - `count`: integer-like token count for modeling (with `count_method="bin"`, each supporting edge contributes ~1 token; counts are summed per term)

3. **Train joint topic models with a Variational Autoencoder (VAE)** via `train_topic_models()`.
   - Split input vector into genes and peaks.
   - Encode genes → 128-dim and peaks → 128-dim (Linear → ReLU for each).
   - Concatenate → 256-dim and fuse with an Multilayer Perceptron (MLP) (256 → 128 → 128).
   - Output μ and logσ² for **K topics**; decode with a learned topic–term matrix **β (K × V)** to reconstruct the joint feature vector.
   - Save (per K): `theta_K*.csv` (document × topic), `phi_K*.csv` (topic × terms), and `model_metrics.csv`.

4. **Extract topics and QC plots** with `extract_regulatory_topics()`.
   - Select K using model selection metrics (e.g., perplexity / derivative knee).
   - Define topic marker terms (NormTop + binarization) and generate topic summary/QC plots.
   - Compute link→topic probabilities and topic assignments (optionally with hard gating requiring “in-topic” terms).

5. **Build topic-stratified differential GRN visualizations** with `build_per_condition_topic_differential_grns()`.
   - Export condition/topic-level subnetworks (interactive HTML when enabled).
   - Optionally add pathway overlays and per-topic enrichment summaries (if configured).

### **Output:**

- Differential link tables and volcano/QC plots per comparison
- A weighted `doc_term.csv` combining **normalized and modality-balanced** RNA (`GENE:*`) and FP (`PEAK:*`) terms
- VAE topic model outputs across K: `theta_K*.csv`, `phi_K*.csv`, `model_metrics.csv`
- Link-topic probability/assignment matrices, topic-wise TF/pathway summaries (if enabled), and QC plots
- Condition- and topic-level differential GRN visualizations (interactive exports when enabled)

---

## Quick start (Module 3)
```r

# Compare and extract differential TF->FP->target links
diff_links <- find_differential_links(
  config = "episcope_grn.yaml",
  compar = "episcope_comparisons.csv", 
  qc = TRUE
)

# Train VAE topic models (multivi_encoder) & output model metrics across K
train_topic_models(diff_links)

# Assign links to topics based on link-topic probabilities using user-selected K
extract_regulatory_topics(
  diff_links, 
  k = 10, # selected by user based on model selection metrics (e.g., perplexity / derivative knee)
  qc = TRUE
)

# Condition/Topic-level visualizations
build_per_condition_topic_differential_grns(diff_links, k = 10)


```

---
