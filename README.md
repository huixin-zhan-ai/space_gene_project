# Spaceflight Gene-Expression Disentanglement

This repository supports the funded NASA EPSCoR RID project described in `docs/PROJECT_CONTEXT.md`. It separates radiation, simulated-microgravity, and interaction-associated transcriptomic effects and evaluates how those signatures relate to real spaceflight.

## Aim 1 deliverables

Aim 1 is computationally complete. The quickest review path is:

- [`docs/AIM1_PI_BRIEF.md`](docs/AIM1_PI_BRIEF.md): concise methods, findings, and interpretation.
- [`figures/aim1/aim1_pi_overview.pdf`](figures/aim1/aim1_pi_overview.pdf): one-page PI overview.
- [`figures/aim1/osd545_osd792_gene_effect_concordance.pdf`](figures/aim1/osd545_osd792_gene_effect_concordance.pdf): descriptive ortholog-matched gene comparison.
- [`figures/aim1/osd545_osd792_pathway_concordance.pdf`](figures/aim1/osd545_osd792_pathway_concordance.pdf): descriptive pathway-direction comparison.
- [`docs/AIM1_DISENTANGLEMENT_ATLAS.md`](docs/AIM1_DISENTANGLEMENT_ATLAS.md): complete analysis summary and interpretation boundaries.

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
