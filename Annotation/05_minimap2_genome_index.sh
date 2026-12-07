#!/bin/bash
set -euo pipefail

# Generate genome index for long-read RNA-seq alignment

GENOME="genome.fasta"
INDEX="genome.mmi"

minimap2 -d "$INDEX" "$GENOME"