# Aim 1 PI Brief

## The question

Can controlled radiation and simulated-microgravity expression patterns be separated, and how much do those patterns resemble the gene-expression response observed during real spaceflight?

## What was done

1. **Learned the three effects in OSD-792.** The balanced 2 × 2 experiment (radiation/no radiation × simulated microgravity/1G; three replicates per condition) was analyzed from unnormalized RNA-seq counts. Low-expression genes were filtered, library sizes were TMM-normalized, and limma-voom estimated radiation, microgravity, and radiation × microgravity interaction coefficients with empirical-Bayes variance moderation.
2. **Built Disentanglement Atlas v1.** Genes were classified by their largest supported axis using FDR < 0.05 and |log2 fold-change| ≥ 0.30. GO Biological Process and Reactome pathways were tested by preranked GSEA using moderated statistics, 1,000 permutations, and locally frozen gene-set files.
3. **Compared the learned effects with real flight.** OSD-104 flight-versus-ground effects were jointly regressed on all three standardized OSD-792 axes across 14,330 matched genes. The model used inverse-variance weights, 2,000 residual sign permutations for confidence intervals, and 2,000 response/weight label permutations for null tests.
4. **Used OSD-545 as supportive validation.** The GEO log-scale matrix (reported by GEO as normalized with Affymetrix Expression Console) was quantile-normalized across the four arrays. Effects were calculated as radiation = radiation − control, microgravity = microgravity − control, and interaction = combined − radiation − microgravity + control. These descriptive effects were mapped to 14,816 high-confidence one-to-one mouse orthologs and compared with OSD-792 at both gene and pathway levels. Because OSD-545 has one array per condition, it cannot provide independent inferential validation.

## Main findings

- Of 14,724 expressed OSD-792 genes, 130 were radiation-dominant, 202 microgravity-dominant, and 3 interaction-dominant. Another 18 showed support on more than one axis; their Atlas label records the strongest supported effect.
- In the joint OSD-104 model, a one-standard-deviation increase in the OSD-792 reference effect corresponded to coefficients of **−0.0668 for radiation**, **+0.0493 for microgravity**, and **+0.0237 for interaction**. Their permutation intervals excluded zero.
- The complete model explained only **2.9% of weighted OSD-104 gene-level variation**. The components are statistically detectable but account for a small fraction of flight biology.
- Pathway transfer was stronger than gene-level transfer. The clearest positive relationship was the OSD-792 microgravity axis versus OSD-104 flight in Reactome (**NES correlation 0.491**). Radiation correlations were negative (Reactome −0.352; GO BP −0.217).
- OSD-545 did not show strong directional replication. Among 9,918 genes directly comparable with expressed OSD-792 symbols, radiation correlation was 0.002 (49.1% same direction), microgravity correlation was 0.070 (53.9%), and interaction correlation was 0.062 (53.4%). Pathway correlations were also weak or negative overall. This is descriptive evidence of limited concordance, not a successful independent replication.

## Difference from the starting analysis

The exploratory starting analysis used gene-wise ordinary least squares on transformed expression and reported 53 microgravity-specific genes with no radiation or interaction genes. The completed analysis uses the proposal-specified limma framework, count-aware precision weights, empirical-Bayes moderation, explicit Atlas rules, frozen pathway resources, joint rather than separate flight decomposition, permutation uncertainty, and ortholog-aware OSD-545 comparison. The gene counts should not be interpreted as a simple replication discrepancy because both the model and decision thresholds changed.

## What it means

Aim 1 supports the existence of distinguishable radiation-, microgravity-, and interaction-associated programs in the controlled OSD-792 experiment. Microgravity shows the most convincing pathway-level transfer to real flight. However, the low decomposition R² and poor OSD-545 directional agreement show that these axes do not explain most spaceflight expression and are sensitive to tissue, species, platform, and exposure context. The defensible conclusion is **partial cross-study transfer**, not causal separation of the complete flight response.

## Files to show or share

- Overview graphic: `figures/aim1/aim1_pi_overview.png` or the presentation-ready PDF version.
- OSD-545 gene-effect comparison: `figures/aim1/osd545_osd792_gene_effect_concordance.png` or PDF.
- OSD-545 pathway-direction comparison: `figures/aim1/osd545_osd792_pathway_concordance.png` or PDF.
- Full methods and results: `docs/AIM1_DISENTANGLEMENT_ATLAS.md`.
- Traceable gene and pathway catalogs: `results/aim1/disentanglement_atlas_gene_level.csv` and `results/aim1/disentanglement_atlas_pathway_level.csv`.
