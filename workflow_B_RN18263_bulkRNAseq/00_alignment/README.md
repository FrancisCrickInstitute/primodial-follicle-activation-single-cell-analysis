# 00_alignment — trimming, alignment and quantification as run (not re-run)

Run 2020-10-06 in the alignment project folder `<RSEM_PROJECT_DIR>` (internal project 352A) (22 libraries; 8 E18.5 libraries used in the paper).

| item | value (as run) |
|---|---|
| reads | Illumina, single-end (Trim Galore "single-end" mode; mean length after trimming ~73 nt) |
| trimming | Trim Galore **0.4.2** (cutadapt 1.9.1): `trim_galore -q 20 --length 25` (adapter auto-detected: Illumina `AGATCGGAAGAGC`) |
| read QC | FastQC **0.11.5** |
| alignment + quantification | RSEM **1.3.0** with STAR **2.5.2a**: `rsem-calculate-expression --star --calc-ci --estimate-rspd --seed 1 --forward-prob 0.0` (reverse-stranded library) |
| reference | Ensembl **GRCm38 release-89**, RSEM/STAR index `<REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome` |
| alignment QC | Picard 2.1.1, RSeQC 2.6.4, RNA-SeQC **1.1.8**, MultiQC report `<RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/multiqc_report.html` |
| count matrix | `rsem-generate-data-matrix` (module RSEM/1.2.31) → `rll352A.count.data.txt` (expected counts, 51,912 genes) |
| outputs used here | `<RSEM_DIR>/<sample>.genes.results` (columns `expected_count`, `TPM`); raw data and processed counts: GEO GSE246098 |

Files:
- `alignment_commands_as_run.sh`: verbatim excerpt of `<RSEM_PROJECT_DIR>/workdir/rll352A.documentationShell.script.sh` (site prefixes replaced by placeholders) (module loads, FASTQ symlinks, Trim Galore, FastQC, RSEM-STAR commands for the 8 E18.5 samples, and the count-matrix command). Documentation only.
- `alignment_metrics_as_run.tsv`: per-sample metrics copied from `multiqc_data/multiqc_general_stats.txt` (all 22 libraries; FastQC columns are from the trimmed reads).

E18.5 libraries (paper, n = 4 per group): WT_E185OC_1–4 = FRO238A17–20; p27NULL_E185OC_1–4 = FRO238A21–24.
They have 22.1–28.1 M trimmed reads, 87.9–91.0 % alignable by RSEM, and 20,486–21,960 genes detected (RNA-SeQC).
The Picard `PCT_MRNA_BASES` column is ≤ 0.0002 for all libraries in the MultiQC table (the Picard RnaSeqMetrics values are not meaningful here); it is not used.
