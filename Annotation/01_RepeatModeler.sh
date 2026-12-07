#!/bin/bash
set -euo pipefail

# De novo identification of repetitive elements using RepeatModeler

GENOME="genome.fasta"
DATABASE="RM_db"
THREADS=20

# Build RepeatModeler database
BuildDatabase -name "$DATABASE" "$GENOME"

# Identify repetitive elements
RepeatModeler \
    -database "$DATABASE" \
    -engine rmblast \
    -threads "$THREADS" \
    -LTRStruct