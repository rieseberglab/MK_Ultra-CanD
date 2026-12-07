#!/bin/bash
set -euo pipefail

# Align Nanopore cDNA RNA-seq reads using minimap2

INDEX="genome.mmi"
READS="Nanopore_RNA.fastq.gz"
OUTPUT="long_RNA.sorted.bam"
THREADS=20

minimap2 \
    -ax splice \
    -t "$THREADS" \
    "$INDEX" \
    "$READS" \
    | samtools sort -@ 8 -o "$OUTPUT"

samtools index "$OUTPUT"