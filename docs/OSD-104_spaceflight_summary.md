# OSD-104 Spaceflight Gene Expression Summary

## Major Conclusions

- The processed OSD-104 mouse soleus RNA-seq dataset contains 6 ground control and 6 spaceflight samples.
- Spaceflight is associated with broad transcriptomic change: 4931 of 21778 genes are significant at DESeq2 FDR < 0.05.
- Using a stronger effect-size filter, 442 genes are up in spaceflight and 292 genes are down in spaceflight with |log2FC| >= 1.
- PCA separates ground and spaceflight samples strongly along PC1, which explains 19.7% of the variance. The mean PC1 score is -36.93 for ground controls versus 36.93 for spaceflight samples.
- A simple independent Welch t-test on log2 normalized counts identifies 3367 genes at FDR < 0.05 and overlaps with DESeq2 on 3269 genes. The two effect-size estimates are correlated (r = 0.841).
- One spaceflight sample (`Mmus_C57-6J_SLS_FLT_Rep1_M23`) shows unusually large PC3 magnitude (-83.88), so spaceflight effects are clear but not perfectly homogeneous across all replicates.
- The strongest spaceflight-up genes in this processed table are dominated by keratin and epithelial-like markers. That pattern could reflect true biology, tissue handling effects, or low-level contamination, so it should be interpreted cautiously rather than treated as muscle-specific adaptation by default.

## Top Genes Up In Spaceflight

- `Krt17`: log2FC = 21.867, FDR = 1.412e-11, gene = keratin 17
- `Krt25`: log2FC = 8.351, FDR = 2.521e-02, gene = keratin 25
- `Krt14`: log2FC = 8.298, FDR = 2.630e-02, gene = keratin 14
- `Krt71`: log2FC = 7.873, FDR = 3.935e-03, gene = keratin 71
- `Krt35`: log2FC = 7.646, FDR = 4.418e-02, gene = keratin 35
- `Krt5`: log2FC = 7.452, FDR = 1.106e-02, gene = keratin 5
- `Dsc3`: log2FC = 6.194, FDR = 4.163e-02, gene = desmocollin 3
- `Pkp1`: log2FC = 6.013, FDR = 1.184e-02, gene = plakophilin 1
- `Spink1`: log2FC = 5.653, FDR = 3.240e-04, gene = serine peptidase inhibitor, Kazal type 1
- `ENSMUSG00000100807`: log2FC = 5.387, FDR = 2.065e-04, gene = nan

## Top Genes Down In Spaceflight

- `Gcat`: log2FC = -6.460, FDR = 4.185e-06, gene = glycine C-acetyltransferase (2-amino-3-ketobutyrate-coenzyme A ligase)
- `ENSMUSG00000089739`: log2FC = -5.843, FDR = 1.885e-02, gene = nan
- `Gm23925`: log2FC = -5.097, FDR = 1.753e-04, gene = predicted gene, 23925
- `Ppp1r1c`: log2FC = -3.885, FDR = 3.539e-08, gene = protein phosphatase 1, regulatory inhibitor subunit 1C
- `ENSMUSG00000109341`: log2FC = -3.844, FDR = 9.132e-04, gene = nan
- `Opn4`: log2FC = -3.767, FDR = 1.450e-02, gene = opsin 4 (melanopsin)
- `Dhrs9`: log2FC = -3.739, FDR = 2.056e-15, gene = dehydrogenase/reductase (SDR family) member 9
- `Mgat5b`: log2FC = -3.730, FDR = 6.699e-12, gene = mannoside acetylglucosaminyltransferase 5, isoenzyme B
- `Unc13d`: log2FC = -3.720, FDR = 1.303e-40, gene = unc-13 homolog D
- `ENSMUSG00000112071`: log2FC = -3.634, FDR = 1.046e-31, gene = nan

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
