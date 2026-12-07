#!/bin/bash
#SBATCH --cpus-per-task=20
#SBATCH --mem=20G
#SBATCH --time=100:00:00
#SBATCH --job-name=flagger_MK_ultra

export PATH=bin/Winnowmap/bin:$PATH

genome='MK_ultra'

mkdir ${genome}
cd ${genome}

ln -s ./reference_genomes_final_orientation/${genome}_* ./
cat *.fasta > $genome.fasta
samtools faidx $genome.fasta
meryl count k=15 output merylDB $genome.fasta
meryl print greater-than distinct=0.9998 merylDB > repetitive_k15.${genome}.txt

ln -s ../../HIFI/${genome}.* ./
winnowmap -W repetitive_k15.${genome}.txt -t 20 -ax map-pb -Y -L --eqx --cs $genome.fasta $genome.merged.ccs.fastq.gz | samtools view -hb -@ 20 > $genome.bam
samtools sort $genome.bam -o ${genome}_sorted.bam
rm $genome.bam
samtools index ${genome}_sorted.bam
gzip $genome.fasta

#flagger v0.3.2
cp ../run_flagger_pipeline/inputs.secphase.json ./$genome.inputs.secphase.json 
sed -i "s/input/$genome/g" $genome.inputs.secphase.json
java -jar ../run_flagger_pipeline/cromwell-85.jar run ../run_flagger_pipeline/flagger/wdls/workflows/flagger_end_to_end_no_variant_calling_no_ref.wdl -i $genome.inputs.secphase.json -m $genome.outputs.secphase.json