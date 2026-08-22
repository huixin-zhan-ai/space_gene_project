# Radiation vs Microgravity Disentanglement Baseline

## Major Conclusions

- `OSD-792` is the only replicated factorial identification dataset in the current workspace: 4 conditions x 3 replicates for mouse N38 cells.
- `OSD-545` does match the intended 2x2 design, but the public matrix linked by OSDR/GEO exposes only 4 arrays total, one per condition, so it is exploratory rather than a statistically reliable primary discovery set.
- In the `OSD-792` factorial OLS baseline, using `FDR < 0.1` and `|beta| >= 0.3`, the model identifies 0 radiation-specific genes, 53 microgravity-specific genes, 0 interaction genes, and 1 shared main-effect genes.
- Under this baseline, the microgravity axis is much richer than the radiation axis, while the interaction term is weak. That suggests the current N38 dataset supports a cleaner microgravity signature than a strong interaction signature.
- Projection from `OSD-792` to the real flight dataset `OSD-104` is weak overall. This is biologically plausible because the transfer crosses both tissue context (hypothalamic cells to soleus muscle) and experimental setting (ground simulation to spaceflight).
- In continuous projection against `OSD-104` flight-vs-ground log2FC, the strongest weighted signed score is for `interaction` (0.079), but all effect-level correlations are small, so the current result should be framed as weak transfer rather than strong decomposition.
- Sample-level scoring in `OSD-104` shows only a mild shift, with the largest flight-minus-ground delta appearing for the interaction-like score. This is exploratory because the corresponding interaction genes are not robustly significant in `OSD-792` itself.

## Dataset Audit

- `OSD-545 / GLDS-545`: DNA microarray, GEO `GSE136939`, 4 arrays total, no replicates.
- `OSD-792 / GLDS-688` (OSDR accession `OSD-792`): RNA-seq, 12 samples total, replicated 2x2 factorial design.
- `OSD-104 / GLDS-104`: RNA-seq, 6 ground vs 6 flight mouse soleus samples, used here only for external projection.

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

- `radiation`: all-gene correlation = -0.085, weighted signed projection = -0.088
- `microgravity`: all-gene correlation = -0.040, weighted signed projection = -0.041
- `interaction`: all-gene correlation = 0.070, weighted signed projection = 0.079
- Sample-level `interaction` score: ground mean = -0.038, flight mean = 0.038, delta = 0.075, Welch p = 0.082
- Sample-level `microgravity` score: ground mean = -0.008, flight mean = 0.008, delta = 0.015, Welch p = 0.776
- Sample-level `radiation` score: ground mean = 0.010, flight mean = -0.010, delta = -0.021, Welch p = 0.535

## Methods And Steps

- Downloaded `OSD-792` processed normalized counts, sample table, contrast table, and metadata directly from OSDR.
- Used `OSD-792` runsheet fields to encode a 2x2 factorial design: radiation, microgravity, and radiation x microgravity.
- Fit a gene-wise linear model on `log2(normalized_counts + 1)` with vectorized OLS and Benjamini-Hochberg FDR correction.
- Defined formal baseline signatures with `FDR < 0.10` and `|beta| >= 0.30`, plus specificity filters for the radiation-only and microgravity-only signatures.
- Loaded the existing `OSD-104` flight-vs-ground processed outputs and projected the `OSD-792` coefficients onto them in two ways: continuous differential-vector projection and sample-level signature scoring.
- Downloaded the linked GEO matrix for `OSD-545` and audited its sample structure. Because it has one array per condition, it was not used as the primary replicated discovery set in this baseline.

## Output Files

- `results/disentanglement/osd792_factorial_gene_effects.csv`
- `results/disentanglement/osd792_radiation_signature_genes.csv`
- `results/disentanglement/osd792_microgravity_signature_genes.csv`
- `results/disentanglement/osd792_interaction_signature_genes.csv`
- `results/disentanglement/osd792_to_osd104_projection_summary.csv`
- `results/disentanglement/osd104_signature_scores_from_osd792.csv`
- `figures/disentanglement/osd792_signature_counts.png`
- `figures/disentanglement/osd792_radiation_vs_microgravity_scatter.png`
- `figures/disentanglement/osd104_signature_scores_from_osd792.png`

## Interpretation Boundary

- This baseline demonstrates a workable disentanglement workflow, not a definitive causal separation of real flight biology.
- The current cross-dataset transfer is limited by tissue mismatch, species mismatch for `OSD-545`, and the fact that `OSD-545` lacks replicates in the public matrix.
- The most defensible next upgrade is pathway-level comparison and ortholog-aware transfer, not stronger causal language.
