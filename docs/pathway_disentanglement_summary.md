# Pathway-Level Disentanglement Upgrade

## Major Conclusions

- Pathway-level analysis is now implemented and runnable on top of the existing disentanglement baseline.
- This upgrade is more stable than the gene-level transfer because it compares ranked pathway programs rather than noisy single genes.
- The strongest pathway-level agreement with real flight appears for `microgravity` in `Reactome_2022`, with NES correlation `0.224`.
- In practice, the best transfer is `microgravity -> OSD-104 flight` on `Reactome_2022` (correlation `0.224`), which is noticeably stronger than the earlier gene-level microgravity correlation (`-0.040`).
- Even after moving to pathways, overlap between statistically significant pathways in `OSD-792` and `OSD-104` remains limited. That means pathway-level disentanglement is more interpretable and more reviewer-friendly, but the current biological transfer is still partial rather than strong.
- `OSD-104` flight remains dominated by epithelial/keratinization-type programs, while `OSD-792` microgravity is dominated more by translation and extracellular/morphogenesis programs. This mismatch likely reflects tissue/context differences as much as true space biology.

## Quantitative Summary

- `GO_Biological_Process_2023` / `interaction`: NES correlation with flight = 0.095, shared FDR < 0.25 pathways = 0
- `GO_Biological_Process_2023` / `microgravity`: NES correlation with flight = 0.076, shared FDR < 0.25 pathways = 0
- `GO_Biological_Process_2023` / `radiation`: NES correlation with flight = -0.137, shared FDR < 0.25 pathways = 0
- `Reactome_2022` / `microgravity`: NES correlation with flight = 0.224, shared FDR < 0.25 pathways = 0
- `Reactome_2022` / `interaction`: NES correlation with flight = -0.004, shared FDR < 0.25 pathways = 0
- `Reactome_2022` / `radiation`: NES correlation with flight = -0.109, shared FDR < 0.25 pathways = 0

## Top Reactome Pathways In OSD-792 Microgravity

- `Peptide Chain Elongation R-HSA-156902`: NES = -2.054, FDR = 0.000e+00
- `Eukaryotic Translation Termination R-HSA-72764`: NES = -2.032, FDR = 1.163e-03
- `Eukaryotic Translation Elongation R-HSA-156842`: NES = -2.038, FDR = 1.744e-03
- `GTP Hydrolysis And Joining Of 60S Ribosomal Subunit R-HSA-72706`: NES = -1.952, FDR = 2.990e-03
- `Cap-dependent Translation Initiation R-HSA-72737`: NES = -1.967, FDR = 3.489e-03
- `Formation Of A Pool Of Free 40S Subunits R-HSA-72689`: NES = -1.954, FDR = 3.489e-03
- `Nonsense Mediated Decay (NMD) Independent Of Exon Junction Complex (EJC) R-HSA-975956`: NES = -1.939, FDR = 3.489e-03
- `L13a-mediated Translational Silencing Of Ceruloplasmin Expression R-HSA-156827`: NES = -1.941, FDR = 3.925e-03

## Top GO Biological Process Pathways In OSD-792 Microgravity

- `Cytoplasmic Translation (GO:0002181)`: NES = -1.967, FDR = 4.823e-02
- `Lymphocyte Chemotaxis (GO:0048247)`: NES = 1.958, FDR = 1.209e-01
- `Central Nervous System Neuron Differentiation (GO:0021953)`: NES = 1.904, FDR = 1.447e-01
- `Positive Regulation Of Osteoblast Differentiation (GO:0045669)`: NES = 1.875, FDR = 1.641e-01
- `Regulation Of Osteoblast Differentiation (GO:0045667)`: NES = 1.862, FDR = 1.652e-01
- `Regulation Of MAP Kinase Activity (GO:0043405)`: NES = 1.853, FDR = 1.667e-01
- `Positive Regulation Of Morphogenesis Of An Epithelium (GO:1905332)`: NES = 1.806, FDR = 3.088e-01
- `Integrin-Mediated Signaling Pathway (GO:0007229)`: NES = 1.765, FDR = 4.427e-01

## Top Reactome Pathways In OSD-104 Flight

- `Keratinization R-HSA-6805567`: NES = 2.487, FDR = 0.000e+00
- `Formation Of Cornified Envelope R-HSA-6809371`: NES = 1.908, FDR = 2.170e-02
- `Aspirin ADME R-HSA-9749641`: NES = 1.918, FDR = 2.190e-02
- `Plasma Lipoprotein Remodeling R-HSA-8963899`: NES = 1.924, FDR = 2.698e-02
- `GRB2:SOS Provides Linkage To MAPK Signaling For Integrins R-HSA-354194`: NES = 1.823, FDR = 6.608e-02
- `Plasma Lipoprotein Assembly R-HSA-8963898`: NES = 1.828, FDR = 7.226e-02
- `Sulfur Amino Acid Metabolism R-HSA-1614635`: NES = 1.765, FDR = 9.173e-02
- `p130Cas Linkage To MAPK Signaling For Integrins R-HSA-372708`: NES = 1.770, FDR = 9.462e-02

## Why This Upgrade Is Better

- Pathways aggregate weak but coordinated gene shifts, so the signal is less noisy than single-gene overlap.
- Cross-dataset comparison is more defensible at the pathway/program level than at the individual-gene level, especially across different tissues and perturbation systems.
- This framing is easier to explain to reviewers: the main question becomes whether radiation-like or microgravity-like biological programs transfer, not whether the exact same genes recur.

## Methods And Steps

- Loaded the existing factorial coefficient table from `OSD-792` and the processed flight-vs-ground differential expression table from `OSD-104`.
- Built four preranked gene lists: `radiation`, `microgravity`, `interaction`, and `flight`.
- Ran preranked GSEA with `gseapy` on two public pathway libraries: `GO_Biological_Process_2023` and `Reactome_2022`.
- Compared the resulting pathway NES values across datasets to measure whether each disentangled axis resembles the real flight response at the pathway level.
- Exported all GSEA tables, NES comparison tables, and summary figures.

## Output Files

- `docs/pathway_disentanglement_summary.md`
- `results/pathway_disentanglement/pathway_projection_summary.csv`
- `results/pathway_disentanglement/go_biological_process_2023_flight_vs_factorial_nes_comparison.csv`
- `results/pathway_disentanglement/reactome_2022_flight_vs_factorial_nes_comparison.csv`
- `figures/pathway_disentanglement/pathway_nes_correlations.png`
- `figures/pathway_disentanglement/top_reactome_pathways_microgravity_vs_flight.png`

## Interpretation Boundary

- This is a real improvement over the gene-level baseline, but it still does not justify claiming full causal separation of flight into radiation and microgravity components.
- The strongest evidence now supports a pathway-level, partially transferable microgravity-like axis, not a complete two-factor decomposition of `OSD-104`.
- The next high-value step is ortholog-aware and pathway-level consensus across `OSD-545` and `OSD-792`, rather than staying at single genes.
