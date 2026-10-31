# Data Inventory

Last inventoried: 2026-10-30

Data files are organized by study. Original downloaded archives are retained under each study's `source_archive/` directory; extracted files are kept separately so provenance is not lost.

The compact NASA processed-data set can be discovered and downloaded automatically with:

```bash
python scripts/download_osdr_processed.py
```

Use `--list` to preview the exact selection. The downloader writes files under each study's `processed/` directory and records URLs, sizes, and SHA-256 hashes in `download_manifest.json`.

## OSD-104 / GLDS-104

Present:

- `source_archive/OSD-104_metadata_OSD-104-ISA.zip`: original NASA OSDR ISA metadata archive.
- `metadata/`: extracted investigation, study, RNA-seq assay, and DNA-methylation assay metadata. The RNA-seq assay table contains 12 sample rows.
- `processed/`: all 11 compact files selected by `download_osdr_processed.py`, including RSEM unnormalized counts, normalized/VST counts, sample table, contrasts, differential-expression results, runsheet, QC metrics, processing information, software versions, NASA's processed MD5 list, and the local download manifest.
- The tables are readable and consistently describe 12 samples: 6 ground controls and 6 spaceflight samples.

No additional OSD-104 files are required for count-level analysis. FASTQ/BAM and expanded MultiQC bundles remain intentionally omitted.

## OSD-792 / GLDS-688

Present:

- `source_archive/OSD-792_metadata_OSD-792-ISA.zip`: original NASA OSDR ISA metadata archive.
- `metadata/`: extracted investigation, study, and RNA-seq assay metadata. The assay table contains 12 sample rows.
- `processed/`: all 11 compact files selected by `download_osdr_processed.py`, with the same categories listed for OSD-104.
- The tables are readable and consistently describe a balanced 2x2 design: proton irradiation versus non-irradiated and simulated microgravity versus 1G, with 3 replicates in each of the 4 conditions.

No additional OSD-792 files are required for count-level analysis. FASTQ/BAM and expanded MultiQC bundles remain intentionally omitted.

## OSD-545 / GLDS-545 / GEO GSE136939

Present:

- `source_archive/GSE136939_RAW.tar`: original GEO raw-data archive.
- `raw/`: four CEL and four CHP files, retained both in their downloaded `.gz` form and decompressed form.
- Conditions encoded in filenames: control (`TK-C`), irradiation (`TK-IR`), simulated microgravity (`TK-MG`), and combined exposure (`TK-MGIR`). There is one array per condition and therefore no within-condition replication.

Additional GEO support files now present:

- `GSE136939_series_matrix.txt.gz`: public normalized four-array matrix and sample metadata.
- `GPL17586_family.soft.gz`: compressed GPL17586 annotation table obtained from GEO's accession-text endpoint. This compact 15 MB file replaces the unavailable standard annotation file and avoids the unrelated 7.6 GB complete platform-family archive.

## Storage note

The extracted data directory currently contains both compressed and decompressed GEO files so the original downloads remain verifiable. Raw sequencing FASTQs, trimmed reads, and BAM alignments for OSD-104 and OSD-792 are not currently present and are not required to continue the count-level analyses.

## Integrity and readiness notes

- All 22 NASA files match their downloader manifests by size and SHA-256, and both processing-info ZIP files pass archive integrity testing.
- NASA's downloaded processed-MD5 tables disagree with three files currently served by NASA: the OSD-104 RSEM unnormalized-count table and processing-info ZIP, and the OSD-792 QC-metrics CSV. All three current downloads are structurally readable (and the ZIP passes integrity testing), so this appears consistent with stale repository checksum metadata or unreflected file revisions rather than a truncated download. Preserve both the NASA checksum files and local manifests, and resolve/document this discrepancy before final release.
- Analysis scripts now use the organized `data/osd104/processed/` and `data/osd792/processed/` paths.
- GSE136939 has its raw CEL/CHP files, normalized series matrix, sample metadata, and GPL17586 annotation. It is locally complete for descriptive supportive analysis, subject to its one-array-per-condition limitation.
- GEO records that the series matrix was normalized from raw data with Affymetrix Expression Console. The canonical Aim 1 workflow additionally applies between-array quantile normalization and records the pre/post distribution statistics in `results/aim1/osd545_normalization_summary.csv`.
- Aim 2 inputs live under ignored `data/aim2/`. OSD-295 and OSD-237 are reproducibly acquired with `scripts/download_osdr_processed.py --dataset ACCESSION`. Official GEO raw-count archives and family SOFT records for GSE226074 and GSE198653 are prepared by `scripts/prepare_aim2_geo.py`; their validated contrasts contain 4+4 gastrocnemius and 3+3 C2C12 samples, respectively. OSD-935 was audited and excluded because unloading, X-ray exposure, and corticosterone are completely confounded; OSD-337 was excluded because it profiles miRNAs rather than mRNA genes.
- Aim 3 model assets are reproducibly assembled under ignored `data/aim3/` by `scripts/download_bulkformer_latest.py`, which verifies the official six-file release against published SHA-256 hashes. `scripts/prepare_aim3_inputs.py` rebuilds the ignored model-aligned matrices. The pinned upstream inference source is cloned under ignored `tools/bulkformer-latest/`; derived embeddings, audits, metrics, and figures remain public outputs under `results/aim3/` and `figures/aim3/`.
