# Scientific Report

## Scope

This report consolidates the completed analyses for the three project aims: disentangling radiation and simulated-microgravity responses, contextualizing real spaceflight against terrestrial perturbations, and evaluating frozen BulkFormer representations. All conclusions are transcriptomic associations; cross-study differences in species, tissue, platform, dose, and timing prevent direct causal attribution.

## Datasets

| Dataset | Role | Design |
|---|---|---|
| OSD-792 / GLDS-688 | Primary factorial identification and foundation-model training/evaluation | Mouse N38 cells; radiation × simulated microgravity; four conditions with three replicates each |
| OSD-104 / GLDS-104 | Real-spaceflight target | Mouse soleus; six flight and six ground samples |
| OSD-545 / GLDS-545 / GSE136939 | Cross-system factorial support | Human TK6 microarray; one array per condition |
| OSD-295 | Primary terrestrial unloading and aging references | Mouse soleus |
| OSD-237 | Secondary radiation reference | Mouse skin |
| GSE226074 | Secondary hypoxia reference | Mouse gastrocnemius |
| GSE198653 | Secondary oxidative-stress reference | C2C12 cells |

Source data are public and reproducibly acquired but excluded from Git because of size. See [`data/README.md`](../data/README.md) for provenance and selection details.

## Aim 1: radiation–microgravity disentanglement

### Methods

OSD-792 unnormalized RSEM counts were filtered with edgeR, TMM-normalized, and modeled with limma-voom and robust empirical-Bayes moderation using `expression ~ radiation * microgravity`. Genes were classified by their largest eligible effect at FDR <0.05 and absolute log2 fold-change ≥0.30. GO Biological Process and Reactome pathways were evaluated by preranked GSEA using frozen gene sets, 1,000 permutations, and seed 42.

OSD-104 flight effects were jointly regressed on standardized OSD-792 radiation, microgravity, and interaction vectors with inverse-variance weights. Confidence intervals used 2,000 recentered residual sign permutations; null p-values used 2,000 paired response/weight permutations. OSD-545 arrays were quantile-normalized and mapped to mouse through high-confidence one-to-one orthologs. Because OSD-545 has no within-condition replication, its results are descriptive.

### Results

- 14,724 genes passed expression filtering: 130 radiation-dominant, 202 microgravity-dominant, 3 interaction-dominant, and 14,389 non-responsive at the declared thresholds.
- OSD-104 joint coefficients were radiation −0.0668, microgravity 0.0493, and interaction 0.0237; all permutation p=0.0005. The weighted model R² was 0.0294 across 14,330 genes.
- Reactome flight correlations were strongest for microgravity (0.491), followed by interaction (0.203) and radiation (−0.352). GO correlations were 0.264, 0.138, and −0.217, respectively.
- OSD-545/OSD-792 ortholog gene-effect correlations were weak: radiation 0.002, microgravity 0.070, and interaction 0.062. This does not provide strong cross-system gene-level replication.

### Interpretation

The factorial experiment separates detectable radiation, microgravity, and interaction responses, but the three-axis model explains only a small fraction of real-flight gene-level variation. Microgravity-like biology transfers more consistently at the pathway level. `Non-responsive` means not detected at the declared thresholds, not biological absence.

## Aim 2: terrestrial contextualization

### Methods

Five metadata-validated perturbation signatures were processed with the shared edgeR/TMM/limma-voom framework. OSD-295 unloading and aging are primary same-tissue references; OSD-237 radiation, GSE226074 hypoxia, and GSE198653 oxidative stress are secondary cross-tissue or cell-model references. Signatures were compared with OSD-104 using cosine similarity, Pearson and Spearman correlation, direction agreement, weighted joint regression, and GO/Reactome GSEA. Robustness checks excluded keratin/epithelial gene sets, removed the unusual OSD-104 flight replicate, and omitted each reference in turn.

### Results

| Reference | Gene cosine with flight | Same direction |
|---|---:|---:|
| Hindlimb unloading | 0.271 | 58.7% |
| Oxidative stress | −0.084 | 44.8% |
| Hypoxia | −0.113 | 49.1% |
| Radiation | −0.175 | 53.1% |
| Aging | −0.220 | 44.1% |

- The five-reference joint model explained 21.5% of weighted flight-effect variation across 9,689 genes.
- Unloading had the largest positive standardized coefficient (0.0942); aging was negative (−0.1078). The radiation coefficient was near zero (0.0023).
- Radiation showed greater pathway-level resemblance than gene-level resemblance: Reactome NES correlation 0.352 and GO correlation 0.163.
- Removing the unusual OSD-104 flight replicate changed the radiation cosine from −0.175 to 0.061, so its gene-level direction is not robust. Unloading remained the leading positive reference in sensitivity analyses.
- Leading discovery candidates include APOL6, CAMK1G, DDIT4L, ARRDC3, PTPRT, NUAK1, TRP63, KCNN2, GPR157, and TFCP2L1. They are prioritization candidates, not validated biomarkers.
- High-priority flight pathways include Cytosolic tRNA Aminoacylation, NFE2L2 degradation, Negative Regulation of NOTCH4 Signaling, rRNA Modification, and G2/M checkpoint progression.

### Interpretation

Mechanical unloading is the clearest terrestrial analogue of flight at the gene level. Radiation and hypoxia contribute more limited pathway context, while aging and acute peroxide stress are not global substitutes for flight muscle. Most flight variation remains unexplained, supporting a multifactorial and partly flight-specific response.

## Aim 3: BulkFormer feasibility

### Methods

The official frozen `bulkformer-latest` checkpoint (`v1plus-stage1-epoch17-update126055`; source commit `3a8407a7ab6b9b6c2f11929d5d53fb561123dc79`) generated 768-dimensional zero-shot embeddings. OSD-792 and OSD-104 mouse genes were projected to strict high-confidence one-to-one human orthologs and normalized by the official `log(TPM + 1)` procedure. OSD-545 normalized microarray expression was mapped by unique human gene symbols and treated as cross-modality descriptive evidence.

Vocabulary coverage was 78.4% for OSD-792/OSD-104 and 87.8% for OSD-545, below the model authors' recommended 90%. The encoder remained frozen. Radiation and microgravity probes used L2 logistic regression, leave-one-sample-out cross-validation, fold-local scaling and gene selection, and 1,000 full label permutations. The same baseline-coded factorial model used in Aim 1 was fit independently to all 768 embedding coordinates.

### Results

| Test | Gene space | BulkFormer space |
|---|---:|---:|
| OSD-792 radiation balanced accuracy / AUROC | 1.00 / 1.00 | 1.00 / 1.00 |
| OSD-792 microgravity balanced accuracy / AUROC | 1.00 / 1.00 | 1.00 / 1.00 |
| Radiation permutation p, accuracy | 0.009 | 0.009 |
| Microgravity permutation p, accuracy | 0.005 | 0.005 |
| OSD-104 flight AUC on radiation probe | 0.028 | 0.111 |
| OSD-104 flight AUC on microgravity probe | 0.694 | 0.944 |

- The embedding factorial model identified 8 radiation and 146 microgravity coordinates at FDR <0.05, with no significant interaction coordinates.
- OSD-104 flight shifted toward the embedding microgravity direction (AUC 0.944; Mann–Whitney p=0.0087) but away from the radiation direction (AUC 0.111; p=0.026).
- Matched OSD-792/OSD-545 embedding-effect cosine similarities were weak: radiation −0.091, microgravity 0.094, and interaction 0.021. Descriptive OSD-545 probe AUCs were 0.0 and 0.5.

### Interpretation

BulkFormer compactly preserves controlled OSD-792 exposure separation and improves the microgravity-like transfer to OSD-104. It does not provide generally improved radiation or microarray transfer. The appropriate next step is a hybrid strategy: retain the interpretable gene/pathway Atlas and use foundation-model embeddings as complementary features, followed by validation or adaptation in larger matched-species, matched-tissue RNA-seq cohorts.

The PI-facing Aim 3 summary is available as [`figures/aim3/aim3_bulkformer_feasibility.pdf`](../figures/aim3/aim3_bulkformer_feasibility.pdf).

## Overall conclusion

Across the three aims, microgravity and mechanical unloading provide the most consistent cross-dataset component of real spaceflight transcription. Radiation-related effects are detectable in controlled experiments and in selected pathways but transfer poorly across tissues and studies. Real flight is not reconstructed by any single ground stressor or by the three-factor decomposition, indicating substantial combined, context-specific, and unresolved biology. Foundation-model representations are useful supporting evidence but do not replace the interpretable Atlas.

## Reproducibility and limitations

- Canonical scripts, frozen references, derived tables, figures, and environment specifications are public in this repository.
- Raw public data, virtual environments, model weights, and third-party source are excluded from Git and reconstructed with acquisition scripts.
- OSD-545 has one sample per condition and cannot support replicate-based inference.
- Cross-dataset comparisons span species, tissues, platforms, exposures, and time points.
- Aim 2 gene-bootstrap intervals measure coefficient stability, not animal- or study-level uncertainty.
- Aim 3 has only 12 primary samples, requires mouse-to-human mapping, and falls below recommended model-vocabulary coverage.
