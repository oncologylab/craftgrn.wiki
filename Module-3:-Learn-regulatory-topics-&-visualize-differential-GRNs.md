## Overview (Module 3)
---

### **Input:**

- Per-condition link summary matrices from Module 2 (TF → FP → target link tables per condition, with RNA/FP/link metrics)
- A metadata table specifying pairwise comparisons to be computed (e.g., stress vs control per cell line)
- (Optional but recommended) Motif/TF-cluster annotations for grouping TFs into cluster-based “documents”

### **Process:**

1. **Compute differential links (Module 2 → Module 3 entrypoint)** using `find_differential_links()`.
   - For each specified pairwise comparison, compute *delta links* (stress − control) and retain links passing QC thresholds (e.g., TF/gene expression minima, FP minima, link-score minima).
   - Optionally enforce direction/sign consistency (e.g., TF and target gene changes aligned) depending on the configured rules.

2. **Build joint, normalized RNA+FP `doc_term` representation** inside `train_topic_models()`.
   - Construct regulatory “documents” (typically per *comparison × TF/TF-cluster × direction*), then represent each document as a sparse bag of:
     - `GENE:<symbol>` terms (RNA side; target genes)
     - `PEAK:<chr:start-end>` terms (FP side; footprint peaks)
   - **RNA and FP normalization / scaling (joint doc-term):**
     - **RNA term weight** is a monotone function of RNA effect size for the link (typically magnitude of target-gene change; e.g., `|log2FC_gene_expr|` after any DE gating).
     - **FP term weight** is a monotone function of FP change for the link (typically `delta_fp`-based magnitude; exact column depends on option).
     - We aggregate per document by term (summing contributions across links that produce the same `term_id`).
     - In the **joint** setting, we apply **per-document modality balancing** so RNA and FP contribute on a comparable scale (i.e., rescale the larger modality so total RNA weight and total FP weight are matched under a “min-balance” strategy).  
       *Note:* This is **not** CLR/ILR; CLR/ILR are compositional transforms for topic proportions (Θ) used in downstream embeddings/visualization, not for constructing `doc_term`.
   - **Conversion to `count`:**
     - `count` is an integer-like token count used for modeling. With `count_method = "bin"`, each supporting edge increments a term’s count by 1 within a document; `weight` retains the continuous contribution after scaling.

3. **Train topic models using a deep VAE with modality-split encoder (“multivi_encoder”)** via `train_topic_models()`.
   - The VAE encoder **separately encodes** RNA-gene counts and FP-peak counts, then **fuses** modalities with an MLP to learn **shared latent topics** capturing joint transcriptional + regulatory programs.
   - **Architecture (conceptual):**
     - **Gene branch:** Linear → ReLU to 128-dim
     - **Peak branch:** Linear → ReLU to 128-dim
     - Concatenate (256-dim) → **fusion MLP** (256 → 128 → 128)
     - Output **μ** and **logσ²** for **K topics**
   - **Decoder:** a learned topic–term matrix **β (K × V)** reconstructs the full joint feature vector (genes + peaks).
   - Outputs per K include:
     - **`theta_K*.csv`**: document × topic proportions (Θ)
     - **`phi_K*.csv`**: topic × term distributions (Φ over genes+peaks)
     - **`model_metrics.csv`**: likelihood/perplexity + training metadata

4. **Extract regulatory topics and generate QC/summary plots** using `extract_regulatory_topics()`.
   - Select K (e.g., by perplexity and/or derivative/knee criteria).
   - Define topic marker terms (e.g., NormTop + binarization), and generate topic QC plots (topic-by-comparison heatmaps, marker heatmaps, intertopic distance maps, optional LDAvis exports).
   - Compute link→topic probabilities/assignments (optionally with hard gating requiring “in-topic” terms).

5. **Build interactive per-condition and per-topic differential GRN visualizations** using `build_per_condition_topic_differential_grns()`.
   - Generate topic-stratified subnetworks and condition/topic-level differential GRN views.
   - Optionally export per-topic interactive network HTML and pathway overlays (if enabled in the configuration).

### **Output:**

- A directory containing differential link tables and volcano/QC plots summarizing changes in TF regulatory potentials for each comparison.
- A weighted `doc_term` matrix combining **normalized and modality-balanced** RNA (`GENE:*`) and footprint (`PEAK:*`) terms, with `weight` and modeling-ready integer-like `count`.
- A directory containing VAE topic model outputs (**Θ/Φ**) and `model_metrics.csv` across tested K values.
- A directory containing link-topic probability and assignment matrices, topic-wise TF/pathway enrichment statistics (if enabled), and QC plots (e.g., marker heatmaps, topic-by-comparison heatmaps, intertopic distance map).
- A directory containing condition- and topic-level differential GRN visualizations (including interactive exports when enabled).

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
