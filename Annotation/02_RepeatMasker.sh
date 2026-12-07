#!/bin/bash
set -euo pipefail

# Repeat annotation and soft masking using RepeatMasker

GENOME="genome.fasta"
REPEAT_LIB="consensi.fa.classified"
OUTDIR="RepeatMasker_output"
THREADS=20

mkdir -p "$OUTDIR"

RepeatMasker \
    -pa "$THREADS" \
    -lib "$REPEAT_LIB" \
    -gff \
    -a \
    -xsmall \
    -dir "$OUTDIR" \
    "$GENOME"