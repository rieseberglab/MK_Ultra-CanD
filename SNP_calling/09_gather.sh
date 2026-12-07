#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=10000M
#SBATCH --time=3:00:00
#SBATCH --job-name=09_gather

set -exo pipefail

echo Job begins at: $(date)

# Initialize
interval=$(cat | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./09_gather/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.09_gather.XXXXXX)


# Gather
ref="MK_ultra_Hap1.fasta"
mkdir -p ${workdir}/gatk

inputs=""
while read chr
do
	inputs="$inputs -I ./08_filter/$chr.snps.filtered.vcf.gz"
done < chromosomes.list

gatk GatherVcfs \
	--java-options "-Xmx8g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	$inputs \
	-O ${workdir}/gather.vcf.gz
gatk IndexFeatureFile -F ${workdir}/gather.vcf.gz # gatk/4.1.2.0


# Clean up
mv -v ${workdir}/gather.vcf.gz ${workdir}/gather.vcf.gz.tbi ./09_gather/

echo Job ends at: $(date)
