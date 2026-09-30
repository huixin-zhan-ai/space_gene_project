# Aim 2 Methods Plan: Spaceflight Response Contextualization

## Objective

Place the OSD-104 flight-versus-ground transcriptional response in the context of terrestrial perturbations, then identify pathways and candidate biomarkers that remain associated with flight after accounting for the Aim 1 radiation-, microgravity-, and interaction-like components.

## Reference-panel acceptance rules

A contrast enters the primary panel only when all of the following are documented:

1. Perturbation and matched control are unambiguous and differ on the intended factor.
2. Bulk transcriptomic data are available at gene level with at least three biological replicates per group.
3. Species, tissue/cell type, sex, age, exposure, duration, platform, genome build, and sample exclusions are recorded.
4. The effect direction is defined as perturbation minus control.
5. Counts can be modeled reproducibly, or a complete differential-expression table with effect estimates is available.
6. Mouse genes use Ensembl identifiers and symbols where possible; human studies require the frozen high-confidence one-to-one ortholog map.

Same-tissue mouse soleus references receive primary priority. Other muscle tissues and cell models are retained as secondary context rather than treated as equivalent biological replicates.

## Implemented panel

The machine-readable inventory is `config/aim2_reference_panel.csv`. OSD-295 supplies the primary replicated soleus contrasts for adult hindlimb unloading and aging. The secondary panel contains OSD-237 radiation in mouse skin, GSE226074 hypoxia in mouse gastrocnemius, and GSE198653 oxidative stress in C2C12 myotubes. OSD-935 was excluded because its only treated group combines unloading, X-ray exposure, and corticosterone. OSD-337 was rejected for this analysis because it profiles miRNAs rather than the mRNA gene space used in Aim 1.

## Implemented analysis

1. Generate one harmonized perturbation-minus-control signature per validated contrast using limma-voom for counts or the closest documented equivalent.
2. Restrict each pairwise comparison to shared genes and report coverage.
3. Compare OSD-104 flight with every reference using cosine similarity, Pearson correlation, Spearman correlation, and sign concordance.
4. Evaluate sensitivity to the keratin/epithelial caution gene sets and the unusual OSD-104 flight replicate, while keeping tissue/platform strata explicit rather than treating studies as interchangeable replicates.
5. Fit a weighted joint regression of OSD-104 effects on standardized terrestrial signatures and assess coefficient stability with 1,000 gene-level bootstrap resamples.
6. Repeat contextualization for the Aim 1 OSD-104 residual vector (`results/aim1/osd104_decomposition_gene_components.csv`).
7. Run GO Biological Process and Reactome preranked GSEA using the frozen Aim 1 resources.
8. Nominate biomarkers only when direction is consistent across flight and relevant terrestrial references, flight FDR is supported, the gene contributes to at least one significant flight pathway, and the result is outside the epithelial/keratin caution set.

## Interpretation boundary

Similarity is descriptive and does not estimate the fraction of flight biology caused by a terrestrial stressor. Tissue, exposure, platform, and species differences remain explicit covariates and sensitivity strata.
