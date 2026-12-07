#!/bin/bash
#SBATCH --cpus-per-task=10
#SBATCH --mem=40000M
#SBATCH --time=24:00:00
#SBATCH --job-name=03_gvcf

set -exo pipefail

echo Job begins at: $(date)

# Initialize
sample=$(cut -f1 samples_fastq.list | sort -u | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./03_gvcf/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.03_gvcf.XXXXXX)


# HaplotypeCaller in parallel
ref="MK_ultra_Hap1.fasta"
bam="./02_merge/$sample.merged.bam"
cat chromosomes.list | parallel -j 10 gatk HaplotypeCaller --java-options -Xmx4G \
	-R $ref \
	-I $bam \
	--emit-ref-confidence GVCF \
	-L {} \
	--heterozygosity 0.010000 \
	-G StandardAnnotation -G AS_StandardAnnotation -G StandardHCAnnotation \
	-O ${workdir}/chr.{}.g.vcf

# Merge
inputs=""
while read chr
do
	inputs="$inputs -I ${workdir}/chr.$chr.g.vcf"
done < chromosomes.list

gatk GatherVcfs \
	$inputs \
	-O ${workdir}/$sample.g.vcf.gz


# Clean up
mv -v ${workdir}/$sample.g.vcf.gz ${workdir}/$sample.g.vcf.gz.tbi ./03_gvcf/

echo Job ends at: $(date)
