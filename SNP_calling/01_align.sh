#!/bin/bash
#SBATCH --cpus-per-task=48
#SBATCH --mem=192000M
#SBATCH --time=24:00:00
#SBATCH --job-name=01_align

set -exo pipefail

echo Job begins at: $(date)

# Initialize
sample=$(cut -f1,2 samples_fastq.list | sort -u | sed "${SLURM_ARRAY_TASK_ID}q;d" | cut -f1)
lane=$(cut -f1,2 samples_fastq.list | sort -u | sed "${SLURM_ARRAY_TASK_ID}q;d" | cut -f2)

mkdir -p ./01_align/$sample

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.01_align.XXXXXX)

awk '$1=="'$sample'" && $2=="'$lane'"{print $3}' samples_fastq.list > $workdir/tmp.fastqs
lane_num=$(cat $workdir/tmp.fastqs | wc -l)
if [[ $lane_num != 2 ]]
then
	echo "Incorrect number of FASTQ files."
	exit 8 # random non-zero exit code
fi


# Trim
fastq1=$(sed '1q;d' $workdir/tmp.fastqs)
fastq2=$(sed '2q;d' $workdir/tmp.fastqs)
adapters="adapters.fa"
java -Xmx185G -jar trimmomatic-0.36.jar PE \
	-threads 48 \
	-phred33 \
	$fastq1 \
	$fastq2 \
	$workdir/${lane}_R1.paired.fastq \
	$workdir/${lane}_R1.unpaired.fastq \
	$workdir/${lane}_R2.paired.fastq \
	$workdir/${lane}_R2.unpaired.fastq \
	ILLUMINACLIP:${adapters}:2:30:10:8:T SLIDINGWINDOW:4:15 MINLEN:36
# Mend empty outputs
[ -s $workdir/${lane}_R1.unpaired.fastq ] || echo -e "@pseudo\nAAA\n+\nFFF" >> $workdir/${lane}_R1.unpaired.fastq
[ -s $workdir/${lane}_R2.unpaired.fastq ] || echo -e "@pseudo\nAAA\n+\nFFF" >> $workdir/${lane}_R2.unpaired.fastq

# Align with NGM
ref="MK_ultra_Hap1.fasta"
ngm -r $ref \
	-t 48 \
	-o $workdir/${lane}.paired.sam \
	-p \
	--qry1 $workdir/${lane}_R1.paired.fastq \
	--qry2 $workdir/${lane}_R2.paired.fastq \
	--rg-id ${lane} --rg-pu ${lane} --rg-sm ${sample} --rg-lb ${sample} --rg-pl ILLUMINA \
	--no-progress
ngm -r $ref \
	-t 48 \
	-o $workdir/${lane}.R1.unpaired.sam \
	-q $workdir/${lane}_R1.unpaired.fastq \
	--rg-id ${lane} --rg-pu ${lane} --rg-sm ${sample} --rg-lb ${sample} --rg-pl ILLUMINA \
	--no-progress
ngm -r $ref \
	-t 48 \
	-o $workdir/${lane}.R2.unpaired.sam \
	-q $workdir/${lane}_R2.unpaired.fastq \
	--rg-id ${lane} --rg-pu ${lane} --rg-sm ${sample} --rg-lb ${sample} --rg-pl ILLUMINA \
	--no-progress


# Catenate, sort and mark duplicates
samtools view -Su $workdir/${lane}.paired.sam -o $workdir/${lane}.paired.bam
samtools view -Su $workdir/${lane}.R1.unpaired.sam -o $workdir/${lane}.R1.unpaired.bam
samtools view -Su $workdir/${lane}.R2.unpaired.sam -o $workdir/${lane}.R2.unpaired.bam
samtools cat -o $workdir/${lane}.raw.bam $workdir/${lane}.paired.bam $workdir/${lane}.R1.unpaired.bam $workdir/${lane}.R2.unpaired.bam
samtools sort -l 5 -m 3G -@ 48 -o $workdir/${lane}.sorted.bam $workdir/${lane}.raw.bam

mkdir -p $workdir/gatk/
gatk MarkDuplicates --java-options -Xmx185G \
	--INPUT $workdir/${lane}.sorted.bam \
	--OUTPUT $workdir/${lane}.dup.bam \
	--METRICS_FILE $workdir/${lane}.dupmetrics.txt \
	--TMP_DIR $workdir/gatk/ \
	--MAX_RECORDS_IN_RAM 50000000 --VALIDATION_STRINGENCY LENIENT --CREATE_INDEX true


# Clean up
mv -v -- $workdir/${lane}.dup.bam ./01_align/$sample/${lane}.bam
mv -v -- $workdir/${lane}.dup.bai ./01_align/$sample/${lane}.bam.bai
rm -r -- $workdir

echo Job ends at: $(date)
