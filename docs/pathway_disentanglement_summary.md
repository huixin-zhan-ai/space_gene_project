# Pathway-Level Disentanglement Upgrade

## Major Conclusions

- This upgrade moves disentanglement from gene-level effects to preranked GSEA using `Reactome_2022` and `GO_Biological_Process_2023`.
- In Reactome, the `OSD-792 microgravity` to `OSD-104 flight` pathway correlation is `0.233`, compared with the gene-level value of `-0.041`.
- Coordinated pathway trends can be more stable and interpretable than direct single-gene overlap.
- The radiation axis does not show strong pathway-level transfer; the interaction axis is also weaker than the microgravity axis.
- OSD-104 flight is dominated by keratinization and epithelial-like programs, whereas OSD-792 microgravity emphasizes translation and ribosome suppression, indicating substantial tissue-specific signal.
- The supported conclusion is partial pathway-level transfer, especially for microgravity-like programs, rather than complete causal separation of radiation and microgravity.

## Gene-Level vs Pathway-Level

- `radiation`: gene-level correlation = -0.095, pathway-level Reactome correlation = -0.112, weighted signed projection = -0.061
- `microgravity`: gene-level correlation = -0.041, pathway-level Reactome correlation = 0.233, weighted signed projection = 0.224
- `interaction`: gene-level correlation = 0.075, pathway-level Reactome correlation = -0.006, weighted signed projection = -0.022

## Top OSD-792 Microgravity Pathways

- `Eukaryotic Translation Termination R-HSA-72764`: NES = -2.027, FDR = 0.000e+00
- `Peptide Chain Elongation R-HSA-156902`: NES = -2.048, FDR = 0.000e+00
- `Eukaryotic Translation Elongation R-HSA-156842`: NES = -2.057, FDR = 0.000e+00
- `GTP Hydrolysis And Joining Of 60S Ribosomal Subunit R-HSA-72706`: NES = -1.937, FDR = 1.749e-03
- `L13a-mediated Translational Silencing Of Ceruloplasmin Expression R-HSA-156827`: NES = -1.937, FDR = 1.968e-03
- `Formation Of A Pool Of Free 40S Subunits R-HSA-72689`: NES = -1.948, FDR = 2.249e-03
- `Nonsense Mediated Decay (NMD) Independent Of Exon Junction Complex (EJC) R-HSA-975956`: NES = -1.949, FDR = 2.624e-03
- `Response Of EIF2AK4 (GCN2) To Amino Acid Deficiency R-HSA-9633012`: NES = -1.924, FDR = 2.624e-03

## Top OSD-104 Flight Pathways

- `Keratinization R-HSA-6805567`: NES = 2.520, FDR = 0.000e+00
- `Formation Of Cornified Envelope R-HSA-6809371`: NES = 1.957, FDR = 7.054e-03
- `Plasma Lipoprotein Remodeling R-HSA-8963899`: NES = 1.923, FDR = 1.176e-02
- `Plasma Lipoprotein Assembly R-HSA-8963898`: NES = 1.904, FDR = 1.587e-02
- `Aspirin ADME R-HSA-9749641`: NES = 1.846, FDR = 3.598e-02
- `p130Cas Linkage To MAPK Signaling For Integrins R-HSA-372708`: NES = 1.804, FDR = 5.895e-02
- `GRB2:SOS Provides Linkage To MAPK Signaling For Integrins R-HSA-354194`: NES = 1.807, FDR = 6.466e-02
- `Bile Acid And Bile Salt Metabolism R-HSA-194068`: NES = 1.775, FDR = 7.211e-02

## Sample-Level Pathway Scores In OSD-104

- `interaction` Reactome score: ground mean = -0.090, flight mean = 0.090, delta = 0.180, Welch p = 0.254
- `microgravity` Reactome score: ground mean = -0.166, flight mean = 0.166, delta = 0.332, Welch p = 0.681
- `radiation` Reactome score: ground mean = 0.299, flight mean = -0.299, delta = -0.597, Welch p = 0.254

## Methods And Steps

- Read the existing `OSD-792` factorial gene-effect table and the `OSD-104` flight-vs-ground differential expression table.
- Collapsed duplicate gene symbols by keeping the strongest absolute effect per symbol and converted symbols to uppercase to match Enrichr mouse pathway libraries.
- Ran preranked GSEA for `radiation`, `microgravity`, `interaction`, and `flight` rankings with `Reactome_2022` and `GO_Biological_Process_2023`.
- Compared pathway NES vectors between each `OSD-792` effect and the `OSD-104` flight axis.
- Built sample-level `OSD-104` Reactome signature scores from the top `OSD-792` pathways, using signed pathway activity averaged across member genes in z-scored expression space.

## Output Files

- `docs/pathway_disentanglement_summary.md`
- `results/pathway_disentanglement/all_gsea_results.csv`
- `results/pathway_disentanglement/pathway_projection_summary.csv`
- `results/pathway_disentanglement/osd104_selected_reactome_pathways.csv`
- `results/pathway_disentanglement/osd104_reactome_effect_scores.csv`
- `figures/pathway_disentanglement/pathway_projection_correlations.png`
- `figures/pathway_disentanglement/reactome_flight_vs_osd792_effects.png`
- `figures/pathway_disentanglement/osd104_reactome_effect_scores.png`

## Interpretation Boundary

- Pathway-level analysis improves interpretability and cross-dataset stability, but it does not eliminate the underlying tissue mismatch.
- `OSD-545` remains suitable for exploratory pathway analysis now that the GEO probe annotation is available, but its lack of replication limits inference.
- The next high-value upgrade is ortholog-aware pathway consensus and GSEA leading-edge overlap rather than returning to single-gene thresholding.
