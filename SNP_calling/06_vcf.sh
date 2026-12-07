#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=192000M
#SBATCH --time=3-00:00:00
#SBATCH --job-name=06_vcf

set -exo pipefail

echo Job begins at: $(date)

# Initialize
chr=$(cat chromosomes.list | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./06_vcf/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.06_vcf.XXXXXX)


# Call VCF
ref="MK_ultra_Hap1.fasta"
mkdir -p ${workdir}/gatk

gatk GenomicsDBImport \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	--genomicsdb-workspace-path ${workdir}/gendb_${chr}.db \
	-L $chr \
	--batch-size 100 \
	--sample-name-map sample_map.txt \
	--reader-threads 5

gatk GenotypeGVCFs \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	-R $ref \
	-V gendb://${workdir}/gendb_${chr}.db \
	-G StandardAnnotation \
	-G AS_StandardAnnotation \
	-O ${workdir}/${chr}.raw.vcf.gz \
	--heterozygosity 0.01

# Brief VariantFiltration (ExcessHet)
gatk VariantFiltration \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	-V ${workdir}/${chr}.raw.vcf.gz \
	-O ${workdir}/${chr}.excess_het.vcf.gz \
	--filter-expression "ExcessHet > 54.69" \
	--filter-name ExcessHet

# Make site-only VCF for VQSR
gatk MakeSitesOnlyVcf \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--TMP_DIR=${workdir}/gatk \
	--INPUT=${workdir}/${chr}.excess_het.vcf.gz \
	--OUTPUT=${workdir}/${chr}.sites_only.vcf.gz


# Clean up
mv -v ${workdir}/${chr}.raw.vcf.gz ${workdir}/${chr}.raw.vcf.gz.tbi ./06_vcf/
mv -v ${workdir}/${chr}.excess_het.vcf.gz ${workdir}/${chr}.excess_het.vcf.gz.tbi ./06_vcf/
mv -v ${workdir}/${chr}.sites_only.vcf.gz ${workdir}/${chr}.sites_only.vcf.gz.tbi ./06_vcf/

echo Job ends at: $(date)
