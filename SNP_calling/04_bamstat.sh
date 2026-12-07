#!/bin/bash
#SBATCH --cpus-per-task=48
#SBATCH --mem=192000M
#SBATCH --time=3:00:00
#SBATCH --job-name=04_bamstat

set -exo pipefail

echo Job begins at: $(date)

# Initialize
mkdir -p ./04_bamstat/


# 
cut -f1 samples_fastq.list | sort -u | parallel -j48 "samtools stats -d ./02_merge/{}.merged.bam > ./04_bamstat/{}.bamstat"


echo Job ends at: $(date)
