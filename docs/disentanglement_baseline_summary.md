# Radiation vs Microgravity Disentanglement Baseline

## Major Conclusions

- `OSD-792` is the only replicated factorial identification dataset in the current workspace: 4 conditions x 3 replicates for mouse N38 cells.
- `OSD-545` does match the intended 2x2 design, but the public matrix linked by OSDR/GEO exposes only 4 arrays total, one per condition, so it is exploratory rather than a statistically reliable primary discovery set.
- In the `OSD-792` factorial OLS baseline, using `FDR < 0.1` and `|beta| >= 0.3`, the model identifies 0 radiation-specific genes, 53 microgravity-specific genes, 0 interaction genes, and 1 shared main-effect genes.
- Under this baseline, the microgravity axis is much richer than the radiation axis, while the interaction term is weak. That suggests the current N38 dataset supports a cleaner microgravity signature than a strong interaction signature.
- Projection from `OSD-792` to the real flight dataset `OSD-104` is weak overall. This is biologically plausible because the transfer crosses both tissue context (hypothalamic cells to soleus muscle) and experimental setting (ground simulation to spaceflight).
- In continuous projection against `OSD-104` flight-vs-ground log2FC, the strongest weighted signed score is for `interaction` (0.086), but all effect-level correlations are small, so the current result should be framed as weak transfer rather than strong decomposition.
- Sample-level scoring in `OSD-104` shows only a mild shift, with the largest flight-minus-ground delta appearing for the interaction-like score. This is exploratory because the corresponding interaction genes are not robustly significant in `OSD-792` itself.

## Dataset Audit

- `OSD-545 / GLDS-545`: DNA microarray, GEO `GSE136939`, 4 arrays total, no replicates.
- `OSD-792 / GLDS-688` (OSDR accession `OSD-792`): RNA-seq, 12 samples total, replicated 2x2 factorial design.
- `OSD-104 / GLDS-104`: RNA-seq, 6 ground vs 6 flight mouse soleus samples, used here only for external projection.
- The OSD-545 platform mapping yields 40946 annotated gene-level descriptive effects. No p-values or FDR values are assigned because there is one array per condition.

## OSD-545 Supportive Cross-System Comparison

- `radiation`: 11450 shared gene symbols, Pearson r = 0.012, same-direction fraction = 0.492.
- `microgravity`: 11450 shared gene symbols, Pearson r = 0.029, same-direction fraction = 0.527.
- `interaction`: 11450 shared gene symbols, Pearson r = 0.008, same-direction fraction = 0.515.
- These comparisons are descriptive only: OSD-545 has no replication and differs from OSD-792 in species, cell type, radiation source, and assay technology.

## Top Radiation-Specific Genes From OSD-792

- No genes met the formal radiation-specific threshold in a stable, specific way beyond the few listed in the exported table.

## Top Microgravity-Specific Genes From OSD-792

- `A530046M15Rik`: beta_microgravity = 1.897, FDR = 6.139e-02, gene = RIKEN cDNA A530046M15 gene
- `Ccn5`: beta_microgravity = 1.801, FDR = 3.686e-02, gene = cellular communication network factor 5
- `ENSMUSG00000082711`: beta_microgravity = 1.309, FDR = 7.267e-02, gene = nan
- `Scara5`: beta_microgravity = 0.878, FDR = 8.293e-02, gene = scavenger receptor class A, member 5
- `Postn`: beta_microgravity = 0.752, FDR = 3.998e-02, gene = periostin, osteoblast specific factor
- `Col6a2`: beta_microgravity = 0.718, FDR = 3.998e-02, gene = collagen, type VI, alpha 2
- `Dsp`: beta_microgravity = 0.602, FDR = 7.267e-02, gene = desmoplakin
- `Itgb3`: beta_microgravity = 0.589, FDR = 7.267e-02, gene = integrin beta 3

## OSD-104 Projection Summary

- `radiation`: all-gene correlation = -0.095, weighted signed projection = -0.100
- `microgravity`: all-gene correlation = -0.041, weighted signed projection = -0.043
- `interaction`: all-gene correlation = 0.075, weighted signed projection = 0.086
- Sample-level `interaction` score: ground mean = -0.046, flight mean = 0.046, delta = 0.093, Welch p = 0.079
- Sample-level `microgravity` score: ground mean = -0.026, flight mean = 0.026, delta = 0.051, Welch p = 0.424
- Sample-level `radiation` score: ground mean = 0.028, flight mean = -0.028, delta = -0.057, Welch p = 0.224

## Methods And Steps

- Downloaded `OSD-792` processed normalized counts, sample table, contrast table, and metadata directly from OSDR.
- Used `OSD-792` runsheet fields to encode a 2x2 factorial design: radiation, microgravity, and radiation x microgravity.
- Fit a gene-wise linear model on `log2(normalized_counts + 1)` with vectorized OLS and Benjamini-Hochberg FDR correction.
- Defined formal baseline signatures with `FDR < 0.10` and `|beta| >= 0.30`, plus specificity filters for the radiation-only and microgravity-only signatures.
- Loaded the existing `OSD-104` flight-vs-ground processed outputs and projected the `OSD-792` coefficients onto them in two ways: continuous differential-vector projection and sample-level signature scoring.
- Downloaded the linked GEO matrix for `OSD-545` and audited its sample structure. Because it has one array per condition, it was not used as the primary replicated discovery set in this baseline.
- Mapped OSD-545 HTA-2.0 probes with GEO platform GPL17586, computed saturated 2x2 radiation, microgravity, and interaction contrasts, aggregated probes to genes by the median, and compared directions with shared OSD-792 gene symbols. These OSD-545 effects are descriptive and have no inferential statistics.

## Output Files

- `results/disentanglement/osd792_factorial_gene_effects.csv`
- `results/disentanglement/osd792_radiation_signature_genes.csv`
- `results/disentanglement/osd792_microgravity_signature_genes.csv`
- `results/disentanglement/osd792_interaction_signature_genes.csv`
- `results/disentanglement/osd792_to_osd104_projection_summary.csv`
- `results/disentanglement/osd104_signature_scores_from_osd792.csv`
- `results/disentanglement/osd545_factorial_probe_effects.csv`
- `results/disentanglement/osd545_factorial_gene_effects.csv`
- `results/disentanglement/osd545_osd792_shared_gene_effects.csv`
- `results/disentanglement/osd545_osd792_effect_concordance.csv`
- `figures/disentanglement/osd792_signature_counts.png`
- `figures/disentanglement/osd792_radiation_vs_microgravity_scatter.png`
- `figures/disentanglement/osd104_signature_scores_from_osd792.png`

## Interpretation Boundary

- This baseline demonstrates a workable disentanglement workflow, not a definitive causal separation of real flight biology.
- The current cross-dataset transfer is limited by tissue mismatch, species mismatch for `OSD-545`, and the fact that `OSD-545` lacks replicates in the public matrix.
- The most defensible next upgrade is pathway-level comparison and ortholog-aware transfer, not stronger causal language.
