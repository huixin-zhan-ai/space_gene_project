# Project Context and Repository Baseline

Last reviewed: 2026-08-27

This document is the durable orientation note for work in this repository. It summarizes the funded proposal and records the repository state at the time of review. Update it when the project scope, data inventory, methods, or deliverable status changes.

## Governance and source of truth

- The user is the day-to-day project lead and reports to the PI.
- The funded project is already active. Treat the proposal schedule as an active project schedule; the exact executed-award start date is not separately documented in the materials currently available.
- The repository contents other than the currently empty `data/` directory and the proposal PDF were supplied by the PI. The user added `data/` and the PDF to keep the project materials together.
- The PI-provided analyses are the accepted starting point for completing the remainder of the project, while their exploratory limitations should still be preserved in scientific reporting.
- Everything currently available about project scope, milestones, and expectations is contained in the proposal; do not assume undocumented requirements.
- Primary scope source: `2026-353 Zhan proposal, NASA RID, Submission (5).pdf` (15 pages).
- Proposal PI: Dr. Huixin Zhan, New Mexico Institute of Mining and Technology, Computer Science and Engineering.
- Proposal Co-PI: Dr. Ramyaa.
- Award: New Mexico NASA EPSCoR Research Infrastructure Development (RID), $25,000 requested with $25,000 cost share.
- Desired period of performance: 2026-08-17 through 2027-08-16 (12 months).

## Project in one paragraph

The project aims to separate transcriptomic responses to ionizing radiation, simulated microgravity, and their interaction using controlled public NASA OSDR studies, then determine how those learned components explain real spaceflight responses. It also places real flight against terrestrial stress signatures and tests whether a pretrained bulk-transcriptome foundation model captures space-biology-relevant structure. The scientific purpose is better attribution of crew-health-related molecular changes and more rigorous validation of ground analogs; the infrastructure purpose is an open, reusable analysis pipeline and empirical evaluation standard for future space-biology foundation models.

## Proposal aims and committed outputs

### Aim 1: Radiation/microgravity disentanglement

Use a factorial model on OSD-792 as the primary replicated identification dataset, with OSD-545 as supportive cross-system validation. Estimate gene-level radiation, microgravity, and interaction effects; run preranked GSEA using GO Biological Process and Reactome; and decompose the OSD-104 spaceflight response into radiation-like, microgravity-like, and residual components.

Committed output: **Disentanglement Atlas v1**, a public gene- and pathway-level catalog that classifies entries as radiation-dominant, microgravity-dominant, interaction-dominant, or non-responsive. It should include effect sizes, FDR-adjusted significance, and OSD-104 decomposition coefficients with permutation-based confidence intervals.

### Aim 2: Terrestrial contextualization

Build a metadata-validated panel of uniformly processed perturbation-vs-control signatures, primarily from OSDR single-factor ground studies and supplemented by ARCHS4 RNA-seq. Target perturbations include irradiation, hindlimb unloading, hypoxia, aging, and oxidative stress. Compare OSD-104 with the panel using cosine similarity and joint regression, then analyze biological signal remaining after the Aim 1 decomposition.

Committed output: **Spaceflight Response Contextualization Analysis**, including a ranked comparison of flight with terrestrial references and a shortlist of pathways and candidate biomarkers consistently associated with spaceflight stressors. Dissemination is planned through ASGSR.

### Aim 3: Foundation-model feasibility pilot (exploratory)

Obtain zero-shot BulkFormer embeddings for OSD-792, OSD-545, and OSD-104; repeat the factorial decomposition in embedding space; and use a linear probe with leave-one-out cross-validation to compare radiation/microgravity separability and cross-dataset transfer against the gene-space baseline. A positive or negative result is considered informative for deciding between pretraining, adaptation, or a hybrid approach in later work.

Committed output: **Foundation-Model Feasibility Report**, with baseline performance and recommendations for a future space-biology-specific foundation model, plus an ASGSR abstract.

### Integration and program-level outputs

- Reproducible, openly released analysis pipeline.
- Conference paper and ASGSR presentation/abstract.
- bioRxiv preprint.
- Preliminary-data section for a follow-on NASA ROSES proposal.
- Final report to NM NASA EPSCoR.
- Training of one graduate student in computational genomics and NASA-aligned space biology.

## Data plan from the proposal

| Dataset/resource | Role | Important design detail |
|---|---|---|
| OSD-792 (also referenced in existing files by legacy study ID GLDS-688) | Primary Aim 1 factorial identification dataset; also Aim 3 | Mouse hypothalamic N38 cells, proton irradiation x simulated microgravity, 4 conditions x 3 replicates (12 samples) |
| OSD-545 / GLDS-545 / GEO GSE136939 | Supportive Aim 1 cross-system validation; also Aim 3 | Human TK6 lymphoblastoid microarray; existing audit finds only 4 public arrays, one per condition, so inferential power is very limited |
| OSD-104 / GLDS-104 | Real-flight target for Aims 1 and 2; also Aim 3 | Mouse soleus RNA-seq from RR-5, 6 ground and 6 flight samples |
| OSDR single-factor ground studies | Main Aim 2 reference panel | Irradiation-only and unloading/microgravity-analog studies |
| ARCHS4 curated public RNA-seq | Supplemental Aim 2 reference panel | Hypoxia, aging, oxidative stress, and other relevant terrestrial perturbations after metadata validation |
| BulkFormer | Aim 3 pretrained model | Zero-shot bulk-transcriptome embeddings; not a model-training commitment in this phase |

The current data inventory is tracked in `data/README.md`. OSD-104 and OSD-792 have the compact NASA processed RNA-seq inputs, ISA metadata, QC metrics, and provenance files needed for count-level analysis. GSE136939 has raw CEL/CHP files, the normalized series matrix, sample metadata, and GPL17586 annotation.

- `data/osd104/processed/`
- `data/osd792/processed/`
- `data/osd545/GSE136939_series_matrix.txt.gz`
- `data/osd545/GPL17586_family.soft.gz`

## Proposed schedule

| Months | Proposal work |
|---|---|
| M1-M2 | Assemble OSD-792, OSD-545, OSD-104, and terrestrial references; set up environment; onboard student |
| M2-M5 | Fit Aim 1 factorial models, run GSEA, project/decompose OSD-104, draft Atlas v1 |
| M5-M8 | Build Aim 2 reference signatures, run cosine similarity and joint regression, identify biomarkers, draft contextualization analysis |
| M6-M10 | Run BulkFormer embeddings and LOO-CV probes; compare embedding and gene spaces; write feasibility report |
| M10-M12 | Integrate results, release pipeline, prepare bioRxiv preprint and follow-on proposal material, and complete final reporting |

## Repository inventory at review

### `scripts/`

- `analyze_osd104_spaceflight.py`: optional OSD-104 flight-vs-ground baseline and QC comparison.
- `fit_osd792_limma_voom.R`: the replicated OSD-792 factorial model using edgeR filtering/TMM and limma-voom empirical Bayes.
- `analyze_aim1.py`: the canonical end-to-end Aim 1 workflow, including Atlas construction, OSD-104 joint decomposition, GSEA, and ortholog-aware OSD-545 support.
- `download_osdr_processed.py` and `download_aim1_references.py`: reproducible acquisition with local manifests/checksums.

Superseded exploratory analysis programs were removed after their outputs were retained as the historical PI-provided/starting comparison. Python dependencies are declared in `requirements.txt`; the pinned R package versions are recorded in `results/aim1/limma_voom_session_info.txt`.

### `docs/`

- `OSD-104_spaceflight_summary.md`: baseline OSD-104 differential-expression results and cautions.
- `disentanglement_baseline_summary.md`: gene-level OSD-792 factorial baseline, OSD-545 audit, and cross-dataset projection.
- `pathway_disentanglement_summary.md`: GSEA/pathway-level transfer results and interpretation boundaries.

### `results/` and `figures/`

The repository contains derived CSV/JSON results and PNG figures for the three existing analysis stages. These outputs are committed even though the data needed to regenerate them are absent.

## Existing scientific baseline (not yet the completed proposal deliverables)

### OSD-104 baseline

- 21,778 genes tested; 4,931 are significant at DESeq2 FDR < 0.05.
- With FDR < 0.05 and absolute log2 fold-change >= 1, 442 genes are up and 292 are down in flight.
- PCA strongly separates ground and flight on PC1 (19.7% of variance), though one flight sample has unusual PC3 magnitude.
- An independent Welch-test check finds 3,367 FDR-significant genes, with 3,269 overlapping DESeq2 and effect-size correlation of 0.841.
- Strong flight-up results contain many keratin/epithelial markers. Existing documentation correctly treats this as a biological/QC caution rather than automatically interpreting it as muscle adaptation.

### Gene-level disentanglement baseline

- With the exploratory thresholds FDR < 0.10 and absolute coefficient >= 0.30, OSD-792 yielded 53 microgravity-specific genes, no radiation-specific genes, no interaction-specific genes, and one shared-main-effect gene.
- OSD-792-to-OSD-104 gene-level transfer is weak: reported correlations are -0.085 for radiation, -0.040 for microgravity, and 0.070 for interaction.
- OSD-545 has the intended 2x2 conditions but only one publicly exposed array per condition, so it cannot provide reliable replicated inference.
- OSD-545 is now processed descriptively at the probe and gene levels. It yields 40,946 annotated genes and 11,450 symbols shared with OSD-792; effect correlations are near zero (radiation 0.012, microgravity 0.029, interaction 0.008), providing no strong gene-level cross-system support.

### Pathway-level baseline

- Existing GSEA covers GO Biological Process 2023 and Reactome 2022.
- The current pathway-level agreement between OSD-104 and the OSD-792 microgravity axis in Reactome is 0.233, better than its gene-level correlation but still modest.
- No pathways are jointly significant at FDR < 0.25 between OSD-104 flight and any OSD-792 effect in the reported comparisons.
- The main interpretation supported so far is a partially transferable microgravity-like pathway axis, not a validated causal decomposition of flight biology.

## Gap analysis: repository versus funded scope (updated 2026-09-30)

| Requirement | Current evidence | Status at review |
|---|---|---|
| OSD-104 flight baseline | Scripts, results, figures, summary | Baseline present |
| OSD-792 factorial gene effects | TMM/limma-voom program, model tables, QC, session record | Aim 1 complete |
| GO/Reactome preranked GSEA | Frozen GMT inputs and 1,000-permutation outputs | Aim 1 complete |
| OSD-545 supportive validation | Probe/gene effects, one-to-one ortholog mapping, pathway consensus | Complete at the descriptive level permitted by the unreplicated design |
| Atlas classifications with effect sizes/FDR | `results/aim1/disentanglement_atlas_*` | Aim 1 complete |
| OSD-104 decomposition coefficients | Weighted joint model with 2,000-permutation intervals and null tests | Aim 1 complete |
| Terrestrial perturbation panel | Five validated signatures spanning unloading, aging, radiation, hypoxia, and oxidative stress | Aim 2 panel complete; secondary cross-tissue/cell references remain explicitly qualified |
| Cosine-similarity ranking | Full five-reference gene and GO/Reactome comparisons with coverage and direction metrics | Aim 2 complete |
| Joint regression and residual biology | Weighted flight/residual models, 1,000 gene-resampling stability iterations, and leave-one-reference-out checks | Aim 2 complete at descriptive level |
| Pathway and biomarker shortlists | Ranked pathway table plus 30-gene discovery shortlist with multi-reference, pathway, and keratin/epithelial filters | Aim 2 complete; experimental validation remains future work |
| BulkFormer embeddings | No implementation/output found | Not started |
| LOO-CV linear probe and gene-space comparison | No implementation/output found | Not started |
| Reproducible fresh-clone setup | Python requirements, pinned Conda/Micromamba R recipe, acquisition programs/manifests, frozen references, R session record | Implemented for Aims 1 and 2 |
| Public release/preprint/conference/final report | No corresponding artifacts found | Future deliverables |

## Scientific and implementation guardrails

- Treat the present analyses as exploratory baselines, not proof that real flight has been causally separated into radiation and microgravity.
- Cross-study comparisons span major context differences, especially N38 hypothalamic cells versus soleus muscle, and in OSD-545 also species/technology differences. Pathway- and ortholog-aware consensus is more defensible than direct single-gene transfer.
- Do not overstate OSD-545 because its public matrix has no within-condition replication.
- Preserve the completed epithelial/keratin and OSD-104 outlier sensitivity results when revising the biomarker shortlist.
- Distinguish OSDR accession names from legacy GLDS identifiers in filenames and documentation to prevent dataset mix-ups.
- Preserve provenance for every downloaded input and record metadata-selection/exclusion rules for the Aim 2 reference panel.
- Aim 1 and Aim 2 replicated count contrasts use edgeR filtering, TMM normalization, and limma-voom; OSD-545 remains a separately labeled descriptive microarray analysis because it lacks replication.
- Confidence intervals, permutation strategy, cross-validation splits, preprocessing choices, and leakage controls must be specified before final evaluation claims.

## Immediate decisions/questions to resolve

1. Record the official award start date if it becomes available; until then, use the proposal schedule as the only documented schedule and assume work is underway.
2. Establish a documented data-acquisition and storage policy for inputs downloaded from OSDR and GEO.
3. Revisit a container only if the eventual public release must support platforms not covered by the pinned Conda/Micromamba R environment; Aim 1 reconstruction is otherwise documented.
