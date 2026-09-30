# Aim 2 Spaceflight Response Contextualization Analysis

## Status

The recommended mouse skeletal-muscle-first strategy is operational with five metadata-validated perturbation signatures. OSD-295 unloading and aging are primary same-tissue references; radiation, hypoxia, and oxidative stress are explicitly secondary because their tissues or cell model differ from OSD-104 soleus.

## Validated reference signatures

- Adult hindlimb unloading: 4 unloaded versus 9 normally loaded adult mouse soleus samples.
- Aging: 9 aged versus 9 adult normally loaded mouse soleus samples.
- Both signatures were fit from NASA RSEM counts using filterByExpr, TMM normalization, limma-voom, and robust empirical-Bayes moderation.
- Radiation: OSD-237, 6 normally loaded irradiated versus 6 normally loaded non-irradiated mouse skin samples; the clean within-loading contrast avoids unloading confounding.
- Hypoxia: GSE226074, 4 hypoxic versus 4 weight-matched control mouse gastrocnemius samples.
- Oxidative stress: GSE198653, 3 hydrogen-peroxide versus 3 vehicle C2C12 samples; ginsenoside-treated arms were excluded.
- OSD-935 was excluded because its radiation, unloading, and corticosterone exposures are completely confounded. OSD-337 was excluded because it is miRNA-seq rather than gene-level mRNA RNA-seq.

## Gene-level comparison with OSD-104

- Oxidative stress (GSE198653 C2C12): cosine = -0.084, Pearson r = -0.084, Spearman r = -0.135, same direction = 44.8% across 12,847 genes.
- Hypoxia (GSE226074 muscle): cosine = -0.113, Pearson r = -0.114, Spearman r = -0.063, same direction = 49.1% across 11,464 genes.
- Radiation (OSD-237 skin): cosine = -0.175, Pearson r = -0.173, Spearman r = 0.053, same direction = 53.1% across 15,909 genes.
- Aging (OSD-295): cosine = -0.220, Pearson r = -0.219, Spearman r = -0.180, same direction = 44.1% across 15,538 genes.
- Hindlimb unloading (OSD-295): cosine = 0.271, Pearson r = 0.277, Spearman r = 0.252, same direction = 58.7% across 15,538 genes.

## Joint model

- Hindlimb unloading (OSD-295): coefficient = 0.0942 (gene-bootstrap 95% interval 0.0871 to 0.1015) per one-SD reference effect.
- Aging (OSD-295): coefficient = -0.1078 (gene-bootstrap 95% interval -0.1203 to -0.0963) per one-SD reference effect.
- Radiation (OSD-237 skin): coefficient = 0.0023 (gene-bootstrap 95% interval -0.0049 to 0.0098) per one-SD reference effect.
- Hypoxia (GSE226074 muscle): coefficient = -0.0213 (gene-bootstrap 95% interval -0.0320 to -0.0100) per one-SD reference effect.
- Oxidative stress (GSE198653 C2C12): coefficient = -0.0355 (gene-bootstrap 95% interval -0.0414 to -0.0292) per one-SD reference effect.
- Weighted R² = 0.2152 across 9,689 genes.

## Pathway-level comparison

- GO_Biological_Process_2023 / Oxidative stress (GSE198653 C2C12): NES correlation = -0.223.
- GO_Biological_Process_2023 / Hypoxia (GSE226074 muscle): NES correlation = 0.003.
- GO_Biological_Process_2023 / Radiation (OSD-237 skin): NES correlation = 0.163.
- GO_Biological_Process_2023 / Aging (OSD-295): NES correlation = -0.162.
- GO_Biological_Process_2023 / Hindlimb unloading (OSD-295): NES correlation = 0.143.
- Reactome_2022 / Oxidative stress (GSE198653 C2C12): NES correlation = -0.387.
- Reactome_2022 / Hypoxia (GSE226074 muscle): NES correlation = 0.203.
- Reactome_2022 / Radiation (OSD-237 skin): NES correlation = 0.352.
- Reactome_2022 / Aging (OSD-295): NES correlation = -0.239.
- Reactome_2022 / Hindlimb unloading (OSD-295): NES correlation = 0.183.

## Residual biology

- Hindlimb unloading (OSD-295): residual cosine = 0.214.
- Radiation (OSD-237 skin): residual cosine = -0.022.
- Oxidative stress (GSE198653 C2C12): residual cosine = -0.070.
- Hypoxia (GSE226074 muscle): residual cosine = -0.076.
- Aging (OSD-295): residual cosine = -0.184.

## Pathway shortlist

- **Flight:**
  - Ribosome Biogenesis (GO:0042254): NES -2.14, FDR 0.0131, supported in the same direction by 2 reference(s).
  - rRNA Processing (GO:0006364): NES -2.10, FDR 0.0142, supported in the same direction by 2 reference(s).
  - Cytosolic tRNA Aminoacylation R-HSA-379716: NES -2.05, FDR 0.00644, supported in the same direction by 2 reference(s).
  - GSK3B And BTRC:CUL1-mediated-degradation Of NFE2L2 R-HSA-9762114: NES -2.04, FDR 0.00749, supported in the same direction by 2 reference(s).
  - Negative Regulation Of NOTCH4 Signaling R-HSA-9604323: NES -2.03, FDR 0.0058, supported in the same direction by 2 reference(s).
  - rRNA Modification In Nucleus And Cytosol R-HSA-6790901: NES -2.00, FDR 0.00464, supported in the same direction by 2 reference(s).
  - Role Of GTSE1 In G2/M Progression After G2 Checkpoint R-HSA-8852276: NES -1.99, FDR 0.00501, supported in the same direction by 2 reference(s).
  - Vpu Mediated Degradation Of CD4 R-HSA-180534: NES -1.97, FDR 0.00596, supported in the same direction by 2 reference(s).
- **Aim 1 residual (suggestive FDR <= 0.25):**
  - Formation Of beta-catenin:TCF Transactivating Complex R-HSA-201722: NES 1.77, FDR 0.226, supported in the same direction by 2 reference(s).
  - Meiotic Recombination R-HSA-912446: NES 1.74, FDR 0.246, supported in the same direction by 2 reference(s).
  - PRC2 Methylates Histones And DNA R-HSA-212300: NES 1.75, FDR 0.247, supported in the same direction by 1 reference(s).
  - Activated PKN1 Stimulates Transcription Of Androgen Receptor Regulated KLK2 And KLK3 R-HSA-5625886: NES 1.74, FDR 0.229, supported in the same direction by 1 reference(s).
  - Plasma Lipoprotein Clearance R-HSA-8964043: NES 1.72, FDR 0.234, supported in the same direction by 1 reference(s).

## Candidate biomarker shortlist

- APOL6: flight log2FC -1.05, FDR 2.8e-66; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- CAMK1G: flight log2FC -2.33, FDR 7.07e-22; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- DDIT4L: flight log2FC 1.59, FDR 7.76e-20; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- ARRDC3: flight log2FC 1.17, FDR 5.17e-19; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- PTPRT: flight log2FC -2.09, FDR 6.59e-16; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- NUAK1: flight log2FC -0.98, FDR 4.53e-13; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- TRP63: flight log2FC 0.95, FDR 7.32e-12; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- KCNN2: flight log2FC 0.79, FDR 4.99e-11; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- GPR157: flight log2FC -0.68, FDR 5.89e-10; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- TFCP2L1: flight log2FC 1.45, FDR 1.23e-07; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- MTHFD2: flight log2FC -0.86, FDR 5.47e-07; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- PIM1: flight log2FC 0.79, FDR 9.51e-06; supported by 2 reference(s) (gse198653_oxidative;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- GM47995: flight log2FC -1.76, FDR 3.79e-05; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- SH3RF2: flight log2FC 0.60, FDR 5.18e-05; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).
- SNAI3: flight log2FC -0.57, FDR 8.99e-05; supported by 2 reference(s) (osd295_aging_control;osd295_unloading_adult); leading-edge member of 0 significant flight pathway(s).

## Complete candidate screen

- 497 reference-gene rows currently meet the provisional same-direction flight/reference criteria.
- The final shortlist collapses repeated genes, prioritizes multi-reference support, and excludes the keratin/epithelial caution set. It is a discovery shortlist, not a clinically validated biomarker panel.

## Sensitivity and stability

- exclude_keratin_epithelial_gene_sets: maximum absolute change in reference cosine similarity = 0.110; top positive reference = Hindlimb unloading (OSD-295).
- exclude_osd104_flight_rep1: maximum absolute change in reference cosine similarity = 0.236; top positive reference = Hindlimb unloading (OSD-295).
- Radiation is outlier-sensitive: its cosine changes from -0.175 canonically to 0.061 after excluding Mmus_C57-6J_SLS_FLT_Rep1_M23; therefore its gene-level direction is not robust.
- Leave-one-reference-out: omitting Hindlimb unloading (OSD-295) changed weighted R² by -0.123, the largest reduction.

## Interpretation boundary

These comparisons measure transcriptomic resemblance, not causal contribution. Cross-tissue and in-vitro signatures are secondary context, and a near-zero joint coefficient does not prove that a stressor is absent in flight.
The reported gene-bootstrap intervals are gene-resampling stability intervals. Because genes are correlated and the panel contains only one study per secondary stressor, they do not represent animal-level or study-to-study biological uncertainty and should not be read as conventional confidence intervals.
