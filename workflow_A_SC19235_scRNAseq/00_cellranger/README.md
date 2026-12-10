# 00_cellranger — raw data processing as run

| item | value |
|---|---|
| software | 10x Genomics CellRanger **3.0.2** (martian 3.0.2-v3.2.0) |
| reference | `mm10-3.0.0_GFP-tdT`: the 10x `refdata-cellranger-mm10-3.0.0` reference with two extra features, `eGFP` and `tdtomato` (31,055 features in `features.tsv.gz`) |
| command | `cellranger count --id=<limsID> --transcriptome=<REFERENCE_DIR>/mm10-3.0.0_GFP-tdT --fastqs=<FASTQ_DIR>/191206_K00102_0432_AHFVHKBBXY/fastq/SC19235,<FASTQ_DIR>/191217_K00102_0438_BHFVGMBBXY/fastq/SC19235 --sample=<limsID>` (32 cores, 7 GB/core) |
| run date | 2020-01-02/03 |
| outputs used | `<CELLRANGER_DIR>/<limsID>/outs/filtered_feature_bc_matrix` (GEO GSE313647) |

| limsID | sample | estimated cells (CellRanger) |
|---|---|---|
| FRO575A1 | PD7 | 9,013 |
| FRO575A2 | PD4 | 7,587 |
| FRO575A3 | E185 (E18.5) | 8,210 |

These are the 24,810 cells (8,210 / 7,587 / 9,013) quoted in the Results. The analysed object has 19,717 cells after the QC filters in step 01.

Files:
- `cellranger_commands_as_run.sh`: verbatim copy of the commands file in the project, with site paths replaced by `<REFERENCE_DIR>` / `<FASTQ_DIR>`.
- `cellranger_samplesheet_as_run.csv`: sample, limsID, flowcells and the main metrics from each `outs/metrics_summary.csv`.

As run: the reference `mm10-3.0.0_GFP-tdT` is the 10x mm10-3.0.0 reference extended with eGFP and tdTomato.
