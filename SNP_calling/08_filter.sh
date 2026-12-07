#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=40000M
#SBATCH --time=24:00:00
#SBATCH --job-name=08_filter

set -exo pipefail

echo Job begins at: $(date)

# Initialize
chr=$(cat chromosomes.list | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./08_filter/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.08_filter.XXXXXX)


# VQSR
ref="MK_ultra_Hap1.fasta"
mkdir -p ${workdir}/gatk

gatk ApplyVQSR \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	--variant ./06_vcf/${chr}.excess_het.vcf.gz \
	--mode SNP \
	--truth-sensitivity-filter-level 50.00 \
	--tranches-file ./07_model/snp.tranches \
	--recal-file ./07_model/snp.recal.vcf.gz \
	--create-output-variant-index true \
	--output ${workdir}/${chr}.vqsr_snp.vcf.gz


# Hard filter
gatk SelectVariants \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	-V ${workdir}/${chr}.vqsr_snp.vcf.gz \
	-O ${workdir}/${chr}.snps.filtered.vcf.gz \
	--restrict-alleles-to BIALLELIC \
	--select "vc.isSNP()" \
	--select "AF > 0.01 && AF < 0.99" \
	--select "vc.isNotFiltered() || vc.getFilters().contains('VQSRTrancheSNP50.00to70.00') || vc.getFilters().contains('VQSRTrancheSNP70.00to90.00')" \
	--max-nocall-fraction 0.1

# Clean up
mv -v ${workdir}/${chr}.snps.filtered.vcf.gz ${workdir}/${chr}.snps.filtered.vcf.gz.tbi ./08_filter/

echo Job ends at: $(date)
