#!/bin/bash
set -euo pipefail

# Gene prediction using BRAKER3
# Evidence: short-read RNA-seq, long-read RNA-seq, and protein sequences

# Input files
GENOME="genome.softmasked.fasta"
SHORT_BAM="short_RNA.sorted.bam"
LONG_BAM="long_RNA.sorted.bam"
PROTEINS="Viridiplantae.fa"

# Parameters
SPECIES="species_name"
THREADS=30
OUTDIR="BRAKER3_output"

# AUGUSTUS configuration directory
AUGUSTUS_CONFIG_PATH="$HOME/.augustus"

# Combine RNA-seq alignments
BAMS="${SHORT_BAM},${LONG_BAM}"

# Create output directory
mkdir -p "$OUTDIR"

# Run BRAKER3 with RNA-seq and protein evidence
braker.pl \
    --genome="$GENOME" \
    --bam="$BAMS" \
    --prot_seq="$PROTEINS" \
    --gff3 \
    --softmasking \
    --species="$SPECIES" \
    --threads="$THREADS" \
    --workingdir="$OUTDIR" \
    --AUGUSTUS_CONFIG_PATH="$AUGUSTUS_CONFIG_PATH"

echo "BRAKER3 gene annotation completed."