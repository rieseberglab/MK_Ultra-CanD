#!/bin/bash
set -euo pipefail

# Align Illumina paired-end RNA-seq reads using STAR

INDEX_DIR="STAR_index"
READ1="RNA_R1.fastq.gz"
READ2="RNA_R2.fastq.gz"
OUTPREFIX="RNA_"
THREADS=20

STAR \
    --runThreadN "$THREADS" \
    --genomeDir "$INDEX_DIR" \
    --readFilesIn "$READ1" "$READ2" \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix "$OUTPREFIX"

samtools index "${OUTPREFIX}Aligned.sortedByCoord.out.bam"