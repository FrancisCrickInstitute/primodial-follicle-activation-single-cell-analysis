#!/usr/bin/env bash
# Verbatim copy of the CellRanger commands as run (2020-01-02), site prefixes replaced by placeholders.
# Not re-run for this supplement. Note: the slurm wrapper (sbatch) was site-specific; the cellranger call is what matters.

ml CellRanger/3.0.2-bcl2fastq-2.20.0
sbatch --time=16:00:00 --wrap "cellranger count --id=FRO575A1 --transcriptome=<REFERENCE_DIR>/mm10-3.0.0_GFP-tdT --fastqs=<FASTQ_DIR>/191206_K00102_0432_AHFVHKBBXY/fastq/SC19235,<FASTQ_DIR>/191217_K00102_0438_BHFVGMBBXY/fastq/SC19235 --sample=FRO575A1" --job-name="p358_1" -c 32 --mem-per-cpu=7000 -o cellranger.FRO575A1.slurm >> commands.txt
sbatch --time=16:00:00 --wrap "cellranger count --id=FRO575A2 --transcriptome=<REFERENCE_DIR>/mm10-3.0.0_GFP-tdT --fastqs=<FASTQ_DIR>/191206_K00102_0432_AHFVHKBBXY/fastq/SC19235,<FASTQ_DIR>/191217_K00102_0438_BHFVGMBBXY/fastq/SC19235 --sample=FRO575A2" --job-name="p358_2" -c 32 --mem-per-cpu=7000 -o cellranger.FRO575A1.slurm >> commands.txt
sbatch --time=16:00:00 --wrap "cellranger count --id=FRO575A3 --transcriptome=<REFERENCE_DIR>/mm10-3.0.0_GFP-tdT --fastqs=<FASTQ_DIR>/191206_K00102_0432_AHFVHKBBXY/fastq/SC19235,<FASTQ_DIR>/191217_K00102_0438_BHFVGMBBXY/fastq/SC19235 --sample=FRO575A3" --job-name="p358_3" -c 32 --mem-per-cpu=7000 -o cellranger.FRO575A1.slurm >> commands.txt
