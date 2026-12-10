#!/usr/bin/env bash
# VERBATIM excerpt (documentation only, do not run) of
#   <RSEM_PROJECT_DIR>/workdir/rll352A.documentationShell.script.sh (2020-10-06)
# restricted to the 8 E18.5 samples used in the paper. Site-specific path prefixes are replaced by
# <RSEM_PROJECT_DIR> (the alignment project folder) and <REFERENCE_DIR> (the genome/index store).
# Line numbers of the original file are given in the comments. Nothing below was re-run for this repository.

## ---- modules loaded (unique, in order of first use) ----
module load Trim_Galore/0.4.2-foss-2016b
module load FastQC/0.11.5-Java-1.8.0_92
module load Perl/5.24.0-foss-2016b
module load RSEM/1.3.0-foss-2016b
module load STAR/2.5.2a-foss-2016b
module load RSEM/1.2.31-foss-2016b
module load R/3.3.1-foss-2016b-bioc-3.3-libX11-1.6.3
module load picard/2.1.1-Java-1.8.0_112
module load SAMtools/1.3.1-foss-2016b
module load RSeQC/2.6.4-foss-2016b-Python-2.7.12-R-3.3.1;
module load RNA-SeQC/1.1.8-Java-1.7.0_80

## ---- FASTQ symlinks (LIMS id -> sample id) ----
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A21_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A22_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A23_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A24_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A17_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A18_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A19_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_R1.fastq.gz
ln -s <RSEM_PROJECT_DIR>/FASTQ_files/FRO238A20_R1.fastq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_R1.fastq.gz

## ---- per-sample commands ----
# L85
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/p27NULL_E185OC_1.cutadapt.slurm >> commands.txt
# L86
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_R1.fastq.gz' >> commands.txt
# L91
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/p27NULL_E185OC_2.cutadapt.slurm >> commands.txt
# L92
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_R1.fastq.gz' >> commands.txt
# L97
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/p27NULL_E185OC_3.cutadapt.slurm >> commands.txt
# L98
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_R1.fastq.gz' >> commands.txt
# L103
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/p27NULL_E185OC_4.cutadapt.slurm >> commands.txt
# L104
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_R1.fastq.gz' >> commands.txt
# L151
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/WT_E185OC_1.cutadapt.slurm >> commands.txt
# L152
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_R1.fastq.gz' >> commands.txt
# L157
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/WT_E185OC_2.cutadapt.slurm >> commands.txt
# L158
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_R1.fastq.gz' >> commands.txt
# L163
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/WT_E185OC_3.cutadapt.slurm >> commands.txt
# L164
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_R1.fastq.gz' >> commands.txt
# L169
sbatch --time=12:00:00 --wrap 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_R1.fastq.gz' --job-name=rll352A -c 1 --mem-per-cpu=7000 -o <RSEM_PROJECT_DIR>/logs/WT_E185OC_4.cutadapt.slurm >> commands.txt
# L170
echo 'trim_galore -q 20 --length 25 -o <RSEM_PROJECT_DIR>/FASTQ_files/ <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_R1.fastq.gz' >> commands.txt
# L209
mv <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_trimgalore_R1.fastq.gz
# L212
mv <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_trimgalore_R1.fastq.gz
# L215
mv <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_trimgalore_R1.fastq.gz
# L218
mv <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_trimgalore_R1.fastq.gz
# L242
mv <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_trimgalore_R1.fastq.gz
# L245
mv <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_trimgalore_R1.fastq.gz
# L248
mv <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_trimgalore_R1.fastq.gz
# L251
mv <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_R1_trimmed.fq.gz <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_trimgalore_R1.fastq.gz
# L367
# Startp27NULL_E185OC_1-submission                                                  #
# L370
if [ ! -d RSEM/Ensembl/p27NULL_E185OC_1 ]; then
# L371
    mkdir -p RSEM/Ensembl/p27NULL_E185OC_1
# L378
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_1.fastqc.slurm >> commands.txt
# L385
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_1/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_1_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/p27NULL_E185OC_1 > logs/p27NULL_E185OC_1.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_1.RSEM.slurm >> commands.txt
# L388
# Startp27NULL_E185OC_2-submission                                                  #
# L391
if [ ! -d RSEM/Ensembl/p27NULL_E185OC_2 ]; then
# L392
    mkdir -p RSEM/Ensembl/p27NULL_E185OC_2
# L399
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_2.fastqc.slurm >> commands.txt
# L406
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_2/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_2_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/p27NULL_E185OC_2 > logs/p27NULL_E185OC_2.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_2.RSEM.slurm >> commands.txt
# L409
# Startp27NULL_E185OC_3-submission                                                  #
# L412
if [ ! -d RSEM/Ensembl/p27NULL_E185OC_3 ]; then
# L413
    mkdir -p RSEM/Ensembl/p27NULL_E185OC_3
# L420
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_3.fastqc.slurm >> commands.txt
# L427
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_3/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_3_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/p27NULL_E185OC_3 > logs/p27NULL_E185OC_3.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_3.RSEM.slurm >> commands.txt
# L430
# Startp27NULL_E185OC_4-submission                                                  #
# L433
if [ ! -d RSEM/Ensembl/p27NULL_E185OC_4 ]; then
# L434
    mkdir -p RSEM/Ensembl/p27NULL_E185OC_4
# L441
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_4.fastqc.slurm >> commands.txt
# L448
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_4/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/p27NULL_E185OC_4_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/p27NULL_E185OC_4 > logs/p27NULL_E185OC_4.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/p27NULL_E185OC_4.RSEM.slurm >> commands.txt
# L598
# StartWT_E185OC_1-submission                                                  #
# L601
if [ ! -d RSEM/Ensembl/WT_E185OC_1 ]; then
# L602
    mkdir -p RSEM/Ensembl/WT_E185OC_1
# L609
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/WT_E185OC_1.fastqc.slurm >> commands.txt
# L616
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_1/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_1_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/WT_E185OC_1 > logs/WT_E185OC_1.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/WT_E185OC_1.RSEM.slurm >> commands.txt
# L619
# StartWT_E185OC_2-submission                                                  #
# L622
if [ ! -d RSEM/Ensembl/WT_E185OC_2 ]; then
# L623
    mkdir -p RSEM/Ensembl/WT_E185OC_2
# L630
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/WT_E185OC_2.fastqc.slurm >> commands.txt
# L637
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_2/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_2_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/WT_E185OC_2 > logs/WT_E185OC_2.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/WT_E185OC_2.RSEM.slurm >> commands.txt
# L640
# StartWT_E185OC_3-submission                                                  #
# L643
if [ ! -d RSEM/Ensembl/WT_E185OC_3 ]; then
# L644
    mkdir -p RSEM/Ensembl/WT_E185OC_3
# L651
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/WT_E185OC_3.fastqc.slurm >> commands.txt
# L658
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_3/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_3_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/WT_E185OC_3 > logs/WT_E185OC_3.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/WT_E185OC_3.RSEM.slurm >> commands.txt
# L661
# StartWT_E185OC_4-submission                                                  #
# L664
if [ ! -d RSEM/Ensembl/WT_E185OC_4 ]; then
# L665
    mkdir -p RSEM/Ensembl/WT_E185OC_4
# L672
sbatch --time=12:00:00 --wrap "fastqc --outdir FASTQC/ --threads 8 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_trimgalore_R1.fastq.gz" --job-name=rll352A -c 1 --mem-per-cpu=7000 -o logs/WT_E185OC_4.fastqc.slurm >> commands.txt
# L679
sbatch --time=12:00:00 --wrap "rsem-calculate-expression --temporary-folder <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_4/temp/ --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file --forward-prob 0.0 <RSEM_PROJECT_DIR>/FASTQ_files/WT_E185OC_4_trimgalore_R1.fastq.gz <REFERENCE_DIR>/mus_musculus/ensembl/GRCm38/release-89/genome_idx/rsem/star/100bp/genome RSEM/Ensembl/WT_E185OC_4 > logs/WT_E185OC_4.log 2>&1" --job-name=rll352A -c 12 --mem-per-cpu=7000 -o logs/WT_E185OC_4.RSEM.slurm >> commands.txt
# L801
p27NULL_E185OC_1
# L802
p27NULL_E185OC_2
# L803
p27NULL_E185OC_3
# L804
p27NULL_E185OC_4
# L812
WT_E185OC_1
# L813
WT_E185OC_2
# L814
WT_E185OC_3
# L815
WT_E185OC_4

## ---- count matrix (all 22 samples; RSEM/1.2.31 module loaded for this step) ----
rsem-generate-data-matrix <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E135OC_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E135OC_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E135OC_4.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_2.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27NULL_E185OC_4.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27null_PND8_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27null_PND8_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/p27null_PND8_4.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E135OC_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E135OC_2.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E135OC_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E135OC_4.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_2.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_E185OC_4.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_PND8_1.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_PND8_2.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_PND8_3.genes.results <RSEM_PROJECT_DIR>/workdir/RSEM/Ensembl/WT_PND8_4.genes.results > ./RSEM/rll352A.count.data.txt
