#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=192000M
#SBATCH --time=1-00:00:00
#SBATCH --job-name=07_model

set -exo pipefail

echo Job begins at: $(date)

# Initialize
mkdir -p ./07_model/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.07_model.XXXXXX)


ref="MK_ultra_Hap1.fasta"
mkdir -p ${workdir}/gatk

# Make single goldeset vcf
inputs=""
while read chr
do
	inputs="$inputs -I ./05_goldset/goldset.snps.$chr.sites_only.vcf.gz"
done < chromosomes.list
gatk GatherVcfs \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	$inputs \
	-O ./05_goldset/goldset.snps.vcf.gz
gatk IndexFeatureFile -F ./05_goldset/goldset.snps.vcf.gz # gatk/4.1.2.0

# Make single sites_only vcf
while read chr
do
	echo -I "./06_vcf/$chr.sites_only.vcf.gz"
done < chromosomes.list > ./07_model/arguments.txt
gatk GatherVcfs \
	--java-options '-Xmx10G' \
	--arguments_file ./07_model/arguments.txt \
	-O ./07_model/sites_only_all.vcf.gz
gatk IndexFeatureFile -F ./07_model/sites_only_all.vcf.gz # gatk/4.1.2.0

# Build the model (SNPs)
gatk VariantRecalibrator \
	--java-options "-Xmx185g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	-V ./07_model/sites_only_all.vcf.gz \
	--resource:GOLD,known=false,training=true,truth=true,prior=10.0 ./05_goldset/goldset.snps.vcf.gz \
	--mode SNP \
	-an AS_QD -an AS_MQRankSum -an AS_ReadPosRankSum -an AS_FS -an AS_MQ -an AS_SOR -an DP \
	--trust-all-polymorphic \
	--truth-sensitivity-tranche 100.0 --truth-sensitivity-tranche 99.0 --truth-sensitivity-tranche 90.0 --truth-sensitivity-tranche 70.0 --truth-sensitivity-tranche 50.0 \
	--max-gaussians 6 \
	--rscript-file ./07_model/snp.recal.Rscript \
	--tranches-file ./07_model/snp.tranches \
	-AS \
	--output ./07_model/snp.recal.vcf.gz


echo Job ends at: $(date)
