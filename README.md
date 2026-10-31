# Spaceflight Gene-Expression Disentanglement

Reproducible analysis of radiation, simulated microgravity, and real-spaceflight transcriptomic responses across public NASA OSDR and GEO datasets.

## Project status

All three computational aims are complete:

1. **Disentanglement Atlas:** factorial radiation, microgravity, and interaction effects from OSD-792, with OSD-104 projection and descriptive OSD-545 support.
2. **Terrestrial contextualization:** comparison of OSD-104 flight with unloading, aging, radiation, hypoxia, and oxidative-stress references.
3. **Foundation-model feasibility:** frozen BulkFormer embeddings, matched gene/embedding probes, factorial decomposition, and cross-dataset transfer evaluation.

The consolidated methods, findings, limitations, and scientific conclusions are in [`docs/SCIENTIFIC_REPORT.md`](docs/SCIENTIFIC_REPORT.md). The clearest presentation figures are:

- [`figures/aim1/aim1_pi_overview.pdf`](figures/aim1/aim1_pi_overview.pdf)
- [`figures/aim1/osd545_osd792_gene_effect_concordance.pdf`](figures/aim1/osd545_osd792_gene_effect_concordance.pdf)
- [`figures/aim1/osd545_osd792_pathway_concordance.pdf`](figures/aim1/osd545_osd792_pathway_concordance.pdf)
- [`figures/aim3/aim3_bulkformer_feasibility.pdf`](figures/aim3/aim3_bulkformer_feasibility.pdf)

## Main conclusion

Microgravity and mechanical unloading provide the most consistent cross-dataset component of real-spaceflight transcription. Radiation effects are detectable in controlled experiments and selected pathways but transfer poorly across tissues and studies. Most flight variation remains unexplained by the tested ground stressors, supporting a multifactorial and partly flight-specific response. BulkFormer preserves controlled exposure separation and strengthens the microgravity-like flight signal, but its mixed external transfer supports using foundation-model features alongside—not instead of—the interpretable gene/pathway Atlas.

## Repository structure

```text
config/       Validated analysis configuration
data/         Local public inputs and frozen references (large inputs are ignored)
docs/         Consolidated scientific report
figures/      Publication- and presentation-ready visual outputs
results/      Derived CSV/JSON result tables
scripts/      Data acquisition and canonical analysis programs
```

The data inventory and acquisition notes are in [`data/README.md`](data/README.md).

## Environment setup

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
micromamba create -p ./.r-env -f environment-r.yml
```

Aim 3 additionally requires the CPU BulkFormer dependencies and pinned official source:

```bash
.venv/bin/pip install -r requirements-aim3.txt
git clone https://github.com/KangBoming/bulkformer-latest.git tools/bulkformer-latest
git -C tools/bulkformer-latest checkout 3a8407a7ab6b9b6c2f11929d5d53fb561123dc79
.venv/bin/python scripts/download_bulkformer_latest.py
```

## Data acquisition

Public source data are intentionally excluded from Git and reconstructed with the acquisition programs:

```bash
.venv/bin/python scripts/download_osdr_processed.py
.venv/bin/python scripts/download_osdr_processed.py --dataset OSD-295
.venv/bin/python scripts/download_osdr_processed.py --dataset OSD-237
.venv/bin/python scripts/download_aim2_geo.py
.venv/bin/python scripts/download_osd545_support.py
.venv/bin/python scripts/download_aim1_references.py
```

## Canonical workflows

Aim 1:

```bash
.venv/bin/python scripts/analyze_aim1.py
MPLCONFIGDIR=/tmp/matplotlib-aim1 .venv/bin/python scripts/make_aim1_pi_summary.py
```

Aim 2:

```bash
.r-env/bin/Rscript scripts/fit_aim2_osd295.R
.venv/bin/python scripts/prepare_aim2_geo.py
.r-env/bin/Rscript scripts/fit_aim2_geo.R
.venv/bin/python scripts/analyze_aim2.py
```

Aim 3:

```bash
.venv/bin/python scripts/prepare_aim3_inputs.py
.venv/bin/python scripts/extract_aim3_bulkformer.py
.venv/bin/python scripts/evaluate_aim3_probes.py --space gene --permutations 1000
.venv/bin/python scripts/evaluate_aim3_probes.py --space embedding --embedding-file results/aim3/osd792_bulkformer_embeddings.csv --permutations 1000
MPLCONFIGDIR=/tmp/matplotlib-aim3 .venv/bin/python scripts/analyze_aim3.py
```

## Program map

| Stage | Programs |
|---|---|
| Public-data acquisition | `download_osdr_processed.py`, `download_osd545_support.py`, `download_aim2_geo.py`, `download_aim1_references.py` |
| Aim 1 | `fit_osd792_limma_voom.R`, `analyze_aim1.py`, `make_aim1_pi_summary.py` |
| Aim 2 | `fit_aim2_osd295.R`, `prepare_aim2_geo.py`, `fit_aim2_geo.R`, `analyze_aim2.py` |
| Aim 3 | `download_bulkformer_latest.py`, `prepare_aim3_inputs.py`, `extract_aim3_bulkformer.py`, `evaluate_aim3_probes.py`, `analyze_aim3.py` |

## Interpretation boundary

OSD-792 is the replicated primary factorial dataset. OSD-545 has one array per condition and is descriptive only. Cross-dataset comparisons span species, tissues, platforms, and exposures; the reported decompositions quantify transcriptomic resemblance rather than causal contributions to astronaut health.
