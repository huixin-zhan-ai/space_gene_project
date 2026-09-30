# Spaceflight Gene-Expression Disentanglement

This repository supports the funded NASA EPSCoR RID project described in `docs/PROJECT_CONTEXT.md`. It separates radiation, simulated-microgravity, and interaction-associated transcriptomic effects and evaluates how those signatures relate to real spaceflight.

## Aim 1 deliverables

Aim 1 is computationally complete. The quickest review path is:

- [`docs/AIM1_PI_BRIEF.md`](docs/AIM1_PI_BRIEF.md): concise methods, findings, and interpretation.
- [`figures/aim1/aim1_pi_overview.pdf`](figures/aim1/aim1_pi_overview.pdf): one-page PI overview.
- [`figures/aim1/osd545_osd792_gene_effect_concordance.pdf`](figures/aim1/osd545_osd792_gene_effect_concordance.pdf): descriptive ortholog-matched gene comparison.
- [`figures/aim1/osd545_osd792_pathway_concordance.pdf`](figures/aim1/osd545_osd792_pathway_concordance.pdf): descriptive pathway-direction comparison.
- [`docs/AIM1_DISENTANGLEMENT_ATLAS.md`](docs/AIM1_DISENTANGLEMENT_ATLAS.md): complete analysis summary and interpretation boundaries.

## Aim 2 status

The recommended mouse skeletal-muscle-first Aim 2 strategy is implemented as a descriptive contextualization panel. OSD-295 supplies primary same-tissue unloading and aging signatures; validated radiation, hypoxia, and oxidative-stress contrasts are retained as explicitly secondary context:

- [`config/aim2_reference_panel.csv`](config/aim2_reference_panel.csv): candidate inventory and metadata-validation state.
- [`docs/AIM2_METHODS_PLAN.md`](docs/AIM2_METHODS_PLAN.md): acceptance rules and analysis plan.
- [`docs/AIM2_CONTEXTUALIZATION_ANALYSIS.md`](docs/AIM2_CONTEXTUALIZATION_ANALYSIS.md): complete five-context comparison, sensitivity analysis, pathway shortlist, biomarker shortlist, and interpretation.
- `results/aim2/` and `figures/aim2/`: gene/pathway similarity, joint-model, bootstrap, biomarker-candidate, and visual outputs.

## Methodology summary

Aim 1 uses replicated OSD-792 RNA-seq to estimate radiation, simulated-microgravity, and interaction effects with edgeR expression filtering, TMM library normalization, limma-voom modeling, and empirical-Bayes moderation. OSD-545 supplies descriptive cross-system support after microarray normalization and human-to-mouse one-to-one ortholog mapping; its one-sample-per-condition design does not support replicate-based inference. OSD-104 provides the six-flight-versus-six-ground mouse soleus target response.

Aim 2 applies the same count-level edgeR/TMM/limma-voom framework to OSD-295 unloading and aging, the clean normally-loaded OSD-237 radiation contrast, GSE226074 hypoxia, and GSE198653 oxidative stress. Each perturbation-minus-control signature is compared with OSD-104 flight and the Aim 1 residual using shared-gene cosine similarity, Pearson and Spearman correlation, and sign concordance. Standardized signatures then enter a weighted joint regression. GO Biological Process and Reactome pathway activity is evaluated by preranked GSEA with frozen gene sets, 1,000 permutations, and seed 42.

Robustness checks remove keratin/epithelial caution gene sets, exclude the unusual OSD-104 flight replicate, and refit the joint model after omitting each terrestrial reference. The reported bootstrap ranges use 1,000 gene-resampling iterations and measure coefficient stability; correlated genes and one study per secondary stressor mean they are not animal-level or study-level confidence intervals. Biomarker outputs are discovery candidates selected using flight FDR/effect size, matching terrestrial direction, multi-reference support, significant-flight-pathway membership, and exclusion of the keratin/epithelial caution set.


## Findings and conclusions

Aim 1 separates radiation-, microgravity-, and interaction-like effects; Aim 2 asks how the real OSD-104 soleus flight response relates to replicated terrestrial stress models.

- **Mechanical unloading is the clearest gene-level terrestrial analogue.** Hindlimb unloading (OSD-295) has cosine similarity 0.271 with flight, with 58.7% of shared genes changing in the same direction.
- **Radiation is more evident at pathway than single-gene level.** The OSD-237 skin contrast is a secondary cross-tissue reference: weak gene-level agreement does not exclude convergence of coordinated Reactome programs.
- **The five-reference joint model explains 21.5% of weighted flight-effect variation.** Most flight-associated transcription therefore remains unaccounted for by these terrestrial signatures.
- **Aging and acute peroxide stress are not global substitutes for spaceflight muscle.** Their overall gene vectors are negatively related to flight, although individual pathways or genes can still overlap.
- **The Aim 1 residual retains terrestrial resemblance but remains incompletely explained.** This supports interpreting the residual as a mixture of unmodeled flight biology, tissue/context differences, and noise—not as a single new causal component.
- **Sensitivity checks do not overturn the ranking.** Removing keratin/epithelial gene sets and excluding the unusual OSD-104 flight replicate are reported explicitly in the Aim 2 analysis.
- **Radiation gene-level direction is not robust to the OSD-104 outlier.** Its cosine changes sign when the unusual flight replicate is excluded, so radiation conclusions rely more appropriately on pathway-level and cross-system evidence.
- **Leading discovery biomarker candidates:** APOL6, CAMK1G, DDIT4L, ARRDC3, PTPRT, NUAK1, TRP63, KCNN2, GPR157, TFCP2L1. These are prioritized transcriptomic candidates, not clinically validated biomarkers.

Representative high-priority Reactome pathways:

- Cytosolic tRNA Aminoacylation R-HSA-379716 (flight NES -2.05, FDR 0.00644; 2 supporting reference signatures).
- GSK3B And BTRC:CUL1-mediated-degradation Of NFE2L2 R-HSA-9762114 (flight NES -2.04, FDR 0.00749; 2 supporting reference signatures).
- Negative Regulation Of NOTCH4 Signaling R-HSA-9604323 (flight NES -2.03, FDR 0.0058; 2 supporting reference signatures).
- rRNA Modification In Nucleus And Cytosol R-HSA-6790901 (flight NES -2.00, FDR 0.00464; 2 supporting reference signatures).
- Role Of GTSE1 In G2/M Progression After G2 Checkpoint R-HSA-8852276 (flight NES -1.99, FDR 0.00501; 2 supporting reference signatures).

Overall conclusion: the real-flight soleus response is most consistently aligned with mechanical unloading, while radiation and hypoxia contribute more limited pathway-level context. The majority of the response is not reconstructed by the five terrestrial models, so the data support a multifactorial and partly flight-specific response rather than a single-stressor explanation.
<!-- AIM2_FINDINGS_END -->

## Setup

Python dependencies are declared in `requirements.txt`:

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Create the pinned R/Bioconductor environment with Conda or Micromamba:

```bash
micromamba create -p ./.r-env -f environment-r.yml
```

By default, the workflow uses `.r-env/bin/Rscript`. Set `AIM1_RSCRIPT` to an alternative compatible `Rscript` executable if needed.

Download the public study inputs (which are intentionally excluded from Git) with:

```bash
.venv/bin/python scripts/download_osdr_processed.py
.venv/bin/python scripts/download_osdr_processed.py --dataset OSD-295
.venv/bin/python scripts/download_osdr_processed.py --dataset OSD-237
.venv/bin/python scripts/download_aim2_geo.py
.venv/bin/python scripts/download_osd545_support.py
```

## Programs

Each executable script has one defined role:

- `scripts/download_osdr_processed.py`: discovers and downloads the compact OSD-104 and OSD-792 count-level inputs from NASA's official OSDR API. It excludes FASTQ/BAM intermediates, verifies local downloads, and writes manifests. Run with `--list` for a no-download preview.
- `scripts/download_osd545_support.py`: downloads only the compact GEO series matrix and GPL17586 annotation required for OSD-545 support. The 98 MB raw archive and expanded CEL/CHP files are unnecessary for the canonical workflow.
- `scripts/download_aim1_references.py`: freezes the exact mouse GO/Reactome GMT files and Ensembl human-mouse ortholog table used by Aim 1, with a checksum manifest. Analysis programs use these local resources rather than changing live libraries.
- `scripts/analyze_osd104_spaceflight.py`: reproduces the OSD-104 flight-versus-ground baseline, figures, and independent Welch-test check.
- `scripts/fit_osd792_limma_voom.R`: focused R/Bioconductor model component invoked by the canonical Aim 1 workflow. It filters unnormalized RSEM counts, applies TMM normalization and limma-voom empirical-Bayes modeling, and writes the gene-level Atlas statistics and classifications.
- `scripts/analyze_aim1.py`: canonical end-to-end Aim 1 program. It invokes limma-voom, constructs gene- and pathway-level Atlas tables, jointly decomposes OSD-104 with permutation inference, and performs ortholog-aware OSD-545 pathway validation using frozen references.
- `scripts/make_aim1_pi_summary.py`: generates the PI-facing Aim 1 overview in PNG and presentation-ready PDF formats directly from canonical result tables.
- `scripts/fit_aim2_osd295.R`: fits the first Aim 2 unloading and aging signatures from OSD-295 counts with the same limma-voom framework used for Aim 1.
- `scripts/download_aim2_geo.py`: downloads the two official GEO count archives and family metadata records used by the secondary Aim 2 panel and records local SHA-256 manifests.
- `scripts/prepare_aim2_geo.py`: extracts only the validated muscle/control samples from the official GSE226074 and GSE198653 archives and builds compact count matrices with sample metadata.
- `scripts/fit_aim2_geo.R`: applies the shared two-group edgeR filtering, TMM normalization, and limma-voom model to GEO inputs, the locally refit OSD-237 contrast, and OSD-104 outlier sensitivity data.
- `scripts/analyze_aim2.py`: canonical Aim 2 workflow for the five-context gene/pathway comparison, weighted joint regression with gene-bootstrap intervals, Aim 1 residual analysis, figures, and conservative biomarker screening.

Run the canonical Aim 1 workflow (the R environment is described below):

```bash
.venv/bin/python scripts/analyze_aim1.py
```

For a report-only regeneration after the limma and GSEA checkpoints exist, use `--skip-limma --reuse-gsea`. Canonical outputs are written under `results/aim1`, `figures/aim1`, and `docs/AIM1_DISENTANGLEMENT_ATLAS.md`. Older top-level disentanglement outputs are retained only as the PI-provided/exploratory comparison baseline.

The canonical workflow quantile-normalizes the four OSD-545 GEO arrays, calculates descriptive radiation, microgravity, and interaction effects, maps high-confidence one-to-one human–mouse orthologs, and produces gene-effect and pathway-direction concordance figures. Because OSD-545 has one array per condition, these comparisons intentionally carry no replicate-based p-values.

Generate the PI-facing summary graphic with:

```bash
MPLCONFIGDIR=/tmp/matplotlib-aim1 .venv/bin/python scripts/make_aim1_pi_summary.py
```

The concise narrative is in `docs/AIM1_PI_BRIEF.md`.

## Repository layout

- `data/`: source data and provenance; see `data/README.md`.
- `scripts/`: acquisition and analysis programs.
- `results/`: reusable CSV/JSON outputs.
- `figures/`: generated visual summaries.
- `docs/`: scientific summaries and durable project context.

## Interpretation boundary

OSD-792 is the replicated primary factorial dataset. OSD-545 has one array per condition, so its effects are descriptive support and cannot carry p-values or establish independent significance. Cross-dataset transfer also spans species, tissues/cell types, platforms, and radiation exposures; causal claims must remain appropriately limited.
