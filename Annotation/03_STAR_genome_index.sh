#!/bin/bash
set -euo pipefail

# Generate genome index for short-read RNA-seq alignment

GENOME="genome.fasta"
INDEX_DIR="STAR_index"
THREADS=20

mkdir -p "$INDEX_DIR"

STAR \
    --runThreadN "$THREADS" \
    --runMode genomeGenerate \
    --genomeDir "$INDEX_DIR" \
    --genomeFastaFiles "$GENOME"