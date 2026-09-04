# OSD-104 Spaceflight Gene Expression Summary

## Major Conclusions

- The processed OSD-104 mouse soleus RNA-seq dataset contains 6 ground control and 6 spaceflight samples.
- Spaceflight is associated with broad transcriptomic change: 5002 of 22438 genes are significant at DESeq2 FDR < 0.05.
- Using a stronger effect-size filter, 458 genes are up in spaceflight and 311 genes are down in spaceflight with |log2FC| >= 1.
- PCA separates ground and spaceflight samples strongly along PC1, which explains 19.6% of the variance. The mean PC1 score is -37.84 for ground controls versus 37.84 for spaceflight samples.
- A simple independent Welch t-test on log2 normalized counts identifies 3398 genes at FDR < 0.05 and overlaps with DESeq2 on 3294 genes. The two effect-size estimates are correlated (r = 0.834).
- One spaceflight sample (`Mmus_C57-6J_SLS_FLT_Rep1_M23`) shows unusually large PC3 magnitude (86.66), so spaceflight effects are clear but not perfectly homogeneous across all replicates.
- The strongest spaceflight-up genes in this processed table are dominated by keratin and epithelial-like markers. That pattern could reflect true biology, tissue handling effects, or low-level contamination, so it should be interpreted cautiously rather than treated as muscle-specific adaptation by default.

## Top Genes Up In Spaceflight

- `Krt17`: log2FC = 21.866, FDR = 1.414e-11, gene = keratin 17
- `Krt25`: log2FC = 8.350, FDR = 2.514e-02, gene = keratin 25
- `Krt14`: log2FC = 8.297, FDR = 2.622e-02, gene = keratin 14
- `Krt71`: log2FC = 7.872, FDR = 3.890e-03, gene = keratin 71
- `Krt35`: log2FC = 7.645, FDR = 4.394e-02, gene = keratin 35
- `Krt5`: log2FC = 7.450, FDR = 1.099e-02, gene = keratin 5
- `Dsc3`: log2FC = 6.189, FDR = 4.148e-02, gene = desmocollin 3
- `Pkp1`: log2FC = 6.012, FDR = 1.178e-02, gene = plakophilin 1
- `Spink1`: log2FC = 5.651, FDR = 3.179e-04, gene = serine peptidase inhibitor, Kazal type 1
- `Krt75`: log2FC = 5.076, FDR = 8.502e-03, gene = keratin 75

## Top Genes Down In Spaceflight

- `ENSMUSG00000083365`: log2FC = -22.316, FDR = 4.766e-12, gene = nan
- `Gcat`: log2FC = -6.450, FDR = 4.149e-06, gene = glycine C-acetyltransferase (2-amino-3-ketobutyrate-coenzyme A ligase)
- `ENSMUSG00000089739`: log2FC = -5.720, FDR = 5.931e-04, gene = nan
- `Gm23925`: log2FC = -5.527, FDR = 2.082e-04, gene = predicted gene, 23925
- `Ppp1r1c`: log2FC = -3.888, FDR = 3.309e-08, gene = protein phosphatase 1, regulatory inhibitor subunit 1C
- `ENSMUSG00000109341`: log2FC = -3.845, FDR = 8.804e-04, gene = nan
- `Dhrs9`: log2FC = -3.740, FDR = 1.851e-15, gene = dehydrogenase/reductase 9
- `Mgat5b`: log2FC = -3.728, FDR = 6.480e-12, gene = mannoside acetylglucosaminyltransferase 5, isoenzyme B
- `Unc13d`: log2FC = -3.724, FDR = 9.668e-41, gene = unc-13 homolog D
- `ENSMUSG00000120145`: log2FC = -3.485, FDR = 5.320e-03, gene = nan

## Methods And Steps

- Downloaded the processed OSD-104 RNA-seq files from the public OSDR study endpoint: sample table, normalized counts, and differential expression results.
- Used the `Space Flight vs Ground Control` contrast from the provided DESeq2 output table.
- Computed PCA directly from `log2(normalized_counts + 1)` using singular value decomposition.
- Generated a volcano plot from the provided DESeq2 log2 fold-changes and adjusted p-values.
- Built a heatmap of the top 30 DESeq2 genes after row-wise z-scoring.
- Ran a secondary per-gene Welch t-test on `log2(normalized_counts + 1)` as a lightweight sanity check, then corrected p-values with Benjamini-Hochberg FDR.
- Saved reusable output tables in `results/` and figures in `figures/`.

## Output Files

- `figures/osd104_pca_spaceflight_vs_ground.png`
- `figures/osd104_volcano_spaceflight_vs_ground.png`
- `figures/osd104_top_genes_heatmap.png`
- `results/osd104_deseq2_summary_selected_columns.csv`
- `results/osd104_log2_normalized_welch_ttest.csv`
- `results/osd104_top_up_in_spaceflight.csv`
- `results/osd104_top_down_in_spaceflight.csv`
- `results/osd104_summary_metrics.json`

Concordance note: 1.000 of genes that are significant in both DESeq2 and the independent Welch t-test change in the same direction.
