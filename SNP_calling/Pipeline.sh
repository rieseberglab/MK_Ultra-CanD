## SNP calling of CanD samples
## Kaichi Huang 2021 Dec

# Prepare the reference genome
# Index 1
ngm -r MK_ultra_Hap1.fasta
# Index 2
samtools faidx MK_ultra_Hap1.fasta
# Index 3
gatk CreateSequenceDictionary --java-options -Xmx2G -R MK_ultra_Hap1.fasta


# Preprare sample FASTQ list
ll samples_fastq.list # in format: sample\tlane\tfastq


# Run the jobs -----------------------------------------------------------------------------------------------
mkdir -p ./SNP_calling/; cd SNP_calling # submitted jobs from here
mkdir -p ./00_script/ # scripts here
mkdir -p ./99_log/ ./tmp/

# Trim + align
ll adapters.fa # common Illumina adapter sequences
LANE_ARRAY=$(cut -f1,2 samples_fastq.list | sort -u | wc -l)
job01=$(sbatch --array=1-${LANE_ARRAY} --parsable ./00_script/01_align.sh)

# Merge
SPECIES_ARRAY=$(cut -f1 samples_fastq.list | sort -u | wc -l)
job02=$(sbatch --array=1-${SPECIES_ARRAY} --dependency=afterok:$job01 --parsable ./00_script/02_merge.sh)

# G.VCF
ll chromosomes.list # chromosomes of the reference genome
SPECIES_ARRAY=$(cut -f1 samples_fastq.list | sort -u | wc -l)
job03=$(sbatch --array=1-${SPECIES_ARRAY} --dependency=afterok:$job02 --parsable ./00_script/03_gvcf.sh)

# Gold set sample list
job04=$(sbatch --dependency=afterok:$job02 --parsable ./00_script/04_bamstat.sh)
if [ -f ./04_bamstat/bases_mapped_all.txt ]
then
	rm ./04_bamstat/bases_mapped_all.txt
fi
for sample in `cut -f1 samples_fastq.list | sort -u`
do
	bases_mapped=$(grep '^SN' ./04_bamstat/${sample}.bamstat | grep 'cigar' | grep -v 'error' | cut -f3)
	echo -e ${sample}'\t'${bases_mapped} >> ./04_bamstat/bases_mapped_all.txt
done
for i in `ls $PWD/03_gvcf | grep "vcf" | grep -v ".tbi" | sed s/.g.vcf.gz//g`; do echo -e "$i\t$PWD/03_gvcf/$i.g.vcf.gz"; done > sample_map.txt
sort -k2,2nr ./04_bamstat/bases_mapped_all.txt | head -20 | cut -f1 | grep -f - sample_map.txt > sample_map.goldset.txt

# Gold set VCF
ll chromosomes.list
CHR_ARRAY=$(cat chromosomes.list | wc -l)
job05=$(sbatch --array=1-${CHR_ARRAY} --dependency=afterok:$job04 --parsable ./00_script/05_goldvcf.sh)

# Cohort VCF1
CHR_ARRAY=$(cat chromosomes.list | wc -l)
job06=$(sbatch --array=1-${CHR_ARRAY} --dependency=afterok:$job03 --parsable ./00_script/06_vcf.sh)

# Build VQSR model
job07=$(sbatch --dependency=afterok:$job05:$job06 --parsable ./00_script/07_model.sh)

# Cohort VCF2
CHR_ARRAY=$(cat chromosomes.list | wc -l)
job08=$(sbatch --array=1-${CHR_ARRAY} --dependency=afterok:$job07 --parsable ./00_script/08_filter.sh)

# Final gathering
sbatch --dependency=afterok:$job08 ./00_script/09_gather.sh
