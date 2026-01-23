# Interactive gene regulatory network visualization

This page describes the current visualization outputs produced by the topic
analysis module and how to browse them.

---

## Inputs
- Delta link CSVs from Step 3.
- Topic model outputs under `topic_models/`.

---

## Outputs
- Doc-topic heatmaps (per cell line and K).
- Topic delta subnet plots.
- Pathway summary reports.

---

## Generate plots
```r
run_vae_doc_topic_heatmaps(topic_root)
run_vae_topic_delta_network_plots(topic_root, step2_out_dir = step2_out_dir)
run_vae_topic_delta_network_pathway(topic_root)
```
