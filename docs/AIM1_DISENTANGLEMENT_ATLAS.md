# Aim 1: Disentanglement Atlas v1

## Implementation status

Aim 1 is implemented with TMM-normalized unnormalized RSEM counts, limma-voom empirical-Bayes factorial modeling, frozen GO/Reactome resources, ortholog-aware OSD-545 support, and a joint OSD-104 decomposition with permutation inference.

## Gene-level Atlas

- Features entering limma-voom after expression filtering: 14,724.
- `radiation-dominant`: 130 genes.
- `microgravity-dominant`: 202 genes.
- `interaction-dominant`: 3 genes.
- `non-responsive`: 14,389 genes.

## OSD-104 joint decomposition

- `radiation` coefficient = -0.0668, 95% residual sign-permutation CI [-0.0817, -0.0517], null-permutation p = 0.0005.
- `microgravity` coefficient = 0.0493, 95% residual sign-permutation CI [0.0384, 0.0597], null-permutation p = 0.0005.
- `interaction` coefficient = 0.0237, 95% residual sign-permutation CI [0.0057, 0.0422], null-permutation p = 0.0005.
- Weighted model R² = 0.0294 across 14,330 genes.

## Pathway-level Atlas and flight transfer

- `GO_Biological_Process_2023` / `interaction` NES correlation with flight = 0.138.
- `GO_Biological_Process_2023` / `microgravity` NES correlation with flight = 0.264.
- `GO_Biological_Process_2023` / `radiation` NES correlation with flight = -0.217.
- `Reactome_2022` / `interaction` NES correlation with flight = 0.203.
- `Reactome_2022` / `microgravity` NES correlation with flight = 0.491.
- `Reactome_2022` / `radiation` NES correlation with flight = -0.352.

## Ortholog-aware OSD-545 support

- GEO reports that the four arrays were normalized from raw data with Affymetrix Expression Console. Their log-scale series matrix was then quantile-normalized across the four samples before calculating radiation, microgravity, and factorial interaction effects; pre/post distribution summaries are retained.
- High-confidence one-to-one human-to-mouse mapping retained 14,816 OSD-545 genes; 9,918 had an expressed OSD-792 symbol for direct comparison.
- `radiation` ortholog gene-effect correlation = 0.002; same-direction genes = 49.1%.
- `microgravity` ortholog gene-effect correlation = 0.070; same-direction genes = 53.9%.
- `interaction` ortholog gene-effect correlation = 0.062; same-direction genes = 53.4%.
- `GO_Biological_Process_2023` / `interaction` OSD-545-to-OSD-792 NES correlation = 0.054; shared FDR < 0.25 pathways = 8, including 0 with the same direction.
- `GO_Biological_Process_2023` / `microgravity` OSD-545-to-OSD-792 NES correlation = 0.004; shared FDR < 0.25 pathways = 38, including 18 with the same direction.
- `GO_Biological_Process_2023` / `radiation` OSD-545-to-OSD-792 NES correlation = -0.044; shared FDR < 0.25 pathways = 89, including 28 with the same direction.
- `Reactome_2022` / `interaction` OSD-545-to-OSD-792 NES correlation = 0.044; shared FDR < 0.25 pathways = 7, including 4 with the same direction.
- `Reactome_2022` / `microgravity` OSD-545-to-OSD-792 NES correlation = -0.191; shared FDR < 0.25 pathways = 146, including 11 with the same direction.
- `Reactome_2022` / `radiation` OSD-545-to-OSD-792 NES correlation = -0.196; shared FDR < 0.25 pathways = 201, including 80 with the same direction.

## Classification and inference rules

- A gene is assigned to the significant axis with the largest absolute limma coefficient when FDR < 0.05 and |log2FC| >= 0.30; otherwise it is labeled `non-responsive` at these thresholds. Multi-axis support is retained in a separate column.
- Pathways use the largest eligible absolute NES when FDR < 0.25 and |NES| >= 1.5.
- OSD-104 predictors are standardized OSD-792 effect vectors and fitted jointly with inverse-variance weights derived from NASA's flight contrast statistic. Weights are winsorized at the 1st and 99th percentiles.
- Confidence intervals use 2,000 weighted, recentered residual sign permutations; p-values use 2,000 paired response/precision-weight label permutations with seed 42.
- GSEA uses moderated t-statistics (OSD-792), NASA's DE statistic (OSD-104), descriptive ortholog-mapped effects (OSD-545), and 1,000 gene-set permutations with seed 42.

## Interpretation boundary

- `Non-responsive` means not detected at the declared thresholds; it is not proof of biological absence.
- OSD-545 remains descriptive because it has one array per condition. Ortholog mapping improves comparability but cannot create replication.
- The decomposition quantifies linear similarity of cross-study expression-effect vectors. Tissue, species, platform, and exposure differences prevent direct causal attribution of astronaut risk.
