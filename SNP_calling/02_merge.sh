#!/bin/bash
#SBATCH --cpus-per-task=24
#SBATCH --mem=96000M
#SBATCH --time=12:00:00
#SBATCH --job-name=02_merge

set -exo pipefail

echo Job begins at: $(date)

# Initialize
sample=$(cut -f1 samples_fastq.list | sort -u | sed "${SLURM_ARRAY_TASK_ID}q;d")

mkdir -p ./02_merge/

workdir=$(mktemp -d -p $SLURM_TMPDIR tmp.02_merge.XXXXXX)


lane_num=$(ls ./01_align/$sample/*.bam | wc -l)
if [[ $lane_num > 1 ]]
then
	samtools merge -@ 24 ${workdir}/merged.bam ./01_align/$sample/*.bam
	gatk MarkDuplicates --java-options -Xmx90G \
		--INPUT ${workdir}/merged.bam \
		--OUTPUT ./02_merge/$sample.merged.bam \
		--METRICS_FILE ${workdir}/merge.dupmetrics.txt \
		--TMP_DIR ${workdir}/gatk/ \
		--MAX_RECORDS_IN_RAM 50000000 --VALIDATION_STRINGENCY LENIENT --CREATE_INDEX true
else
	ln -sfT $PWD/01_align/$sample/*.bam ./02_merge/$sample.merged.bam
	ln -sfT $PWD/01_align/$sample/*.bam.bai ./02_merge/$sample.merged.bam.bai
fi


echo Job ends at: $(date)
