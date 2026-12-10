# 00_cellranger (as run, documentation only)

The cESFW workflow starts from the filtered CellRanger matrices of the three SC19235 libraries
(GEO GSE313647). They were produced once, in January 2020, and are not re-run here. Workflow A
(`../../workflow_A_SC19235_scRNAseq/00_cellranger/`) documents the same run.

| library | sample | timepoint | barcode suffix used here |
|---|---|---|---|
| FRO575A1 | PD7 | postnatal day 7 | `-1` |
| FRO575A2 | PD4 | postnatal day 4 | `-2` |
| FRO575A3 | E185 | embryonic day 18.5 | `-3` |

As run: the timepoints come from the original cell metadata (timepoint per barcode suffix): FRO575A1 = PD7 and
FRO575A3 = E18.5.

Software: CellRanger 3.0.2 (martian 3.0.2-v3.2.0), reference `mm10-3.0.0_GFP-tdT` (10x mm10 3.0.0 plus GFP and tdTomato).

Command as run (site prefixes replaced by placeholders):

```
<CELLRANGER_3.0.2>/bin/count --id=FRO575A1 --transcriptome=<REFERENCE_DIR>/10x_transcriptomes/mm10-3.0.0_GFP-tdT --fastqs=<FASTQ_DIR>/191206_K00102_0432_AHFVHKBBXY/fastq/SC19235,<FASTQ_DIR>/191217_K00102_0438_BHFVGMBBXY/fastq/SC19235 --sample=FRO575A1
```
(the same for FRO575A2 and FRO575A3)

Metrics (`outs/metrics_summary.csv`):

| library | estimated cells | mean reads/cell | median genes/cell | median UMI/cell | reads mapped confidently to transcriptome |
|---|---|---|---|---|---|
| FRO575A1 | 9,013 | 48,266 | 2,982 | 9,850 | 64.1 % |
| FRO575A2 | 7,587 | 61,812 | 3,413 | 10,267 | 57.4 % |
| FRO575A3 | 8,210 | 62,851 | 3,698 | 12,011 | 54.0 % |

Input used by step 01: `<CELLRANGER_DIR>/<library>/outs/filtered_feature_bc_matrix/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}`
(24,810 cells in total; 19,717 of them passed the QC of the conventional workflow and were analysed).
