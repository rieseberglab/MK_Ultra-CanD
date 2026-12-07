#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=40000M
#SBATCH --time=12:00:00
#SBATCH --job-name=05_goldvcf

set -exo pipefail

echo Job begins at: $(date)

# Initialize
chr=$(cat chromosomes.list | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./05_goldset/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.05_goldvcf.XXXXXX)


# Call VCF
ref="MK_ultra_Hap1.fasta"
mkdir -p ${workdir}/gatk

gatk GenomicsDBImport \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	--genomicsdb-workspace-path ${workdir}/gendb_${chr}.db \
	-L $chr \
	--batch-size 20 \
	--sample-name-map sample_map.goldset.txt \
	--reader-threads 5

gatk GenotypeGVCFs \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--tmp-dir ${workdir}/gatk \
	-R $ref \
	-V gendb://${workdir}/gendb_${chr}.db \
	-O ${workdir}/goldset.${chr}.raw.vcf.gz \
	--heterozygosity 0.01

# DP calculation
bcftools query -f '%DP\n' ${workdir}/goldset.${chr}.raw.vcf.gz > ${workdir}/DP.txt
MEAN_DP=$(cat ${workdir}/DP.txt | awk '{s+=$0; n++} END{a=s/n; print a}')
SD_DP=$(cat ${workdir}/DP.txt | awk '{x[NR]=$0; s+=$0; n++} END{a=s/n; for (i in x){ss += (x[i]-a)^2} sd = sqrt(ss/n); print sd}')
LOW_DP=$(echo "scale=0; ($MEAN_DP - $SD_DP)/1" | bc)
UP_DP=$(echo "scale=0; ($MEAN_DP + $SD_DP)/1" | bc)
gatk SelectVariants \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	-V ${workdir}/goldset.${chr}.raw.vcf.gz \
	-O ${workdir}/goldset.snps.${chr}.filtered.vcf.gz \
	--restrict-alleles-to BIALLELIC \
	--select "vc.isSNP()" \
	--select "AF > 0.25 && AF < 0.75" \
	--select "MQ > 50.0 && SOR > -1.0 && SOR < 1.0 && ExcessHet < 10.0 && BaseQRankSum > -1.0 && BaseQRankSum < 1.0 && DP > $LOW_DP && DP < $UP_DP" \
	--max-nocall-fraction 0.1

gatk MakeSitesOnlyVcf \
	--java-options "-Xmx38g -DGATK_STACKTRACE_ON_USER_EXCEPTION=true" \
	--TMP_DIR=${workdir}/gatk \
	--INPUT=${workdir}/goldset.snps.${chr}.filtered.vcf.gz \
	--OUTPUT=${workdir}/goldset.snps.${chr}.sites_only.vcf.gz


# Clean up
mv -v ${workdir}/goldset.snps.${chr}.sites_only.vcf.gz ${workdir}/goldset.snps.${chr}.sites_only.vcf.gz.tbi ./05_goldset/

echo Job ends at: $(date)
