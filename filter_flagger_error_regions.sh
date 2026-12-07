#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=100:00:00
#SBATCH --job-name=filter_flagger_errors

genome='MK_ultra'
mkdir -p Filtered_flagger_error_regions/${genome}/

FLAGGER="/Flagger_final_genomes/${genome}"
FLAGGER_BED="/Flagger_final_genomes/Flagger_final_BED_files"
FILTERED_FLAGGER="/Flagger_final_genomes/Filtered_flagger_error_regions/${genome}"

###############revise flagger-inferred errors based on MAPQ (regions spanned by reads with MAPQ >= 20 are not errors)
#exclude 'Hap' (i.e. correct) and 'Unk' (i.e. unknown) regions, keep only inferred errors 
grep -vw Hap ${FLAGGER_BED}/$genome.$genome.flagger_final.bed | grep -v Unk > ${FILTERED_FLAGGER}/$genome.flagger_errors.bed

#get BED file from alignment BAM (i.e. coordinates of aligned reads) 
bedtools bamtobed -i $FLAGGER/${genome}_sorted.bam > ${FILTERED_FLAGGER}/$genome.fastq_reads.bed

#remove reads that were swapped by secphase, from the bam file
grep ccs ${FLAGGER_BED}/${genome}.secphase_v0.4.3.out.log | cut -f 2 > ${FILTERED_FLAGGER}/$genome.reads_to_filter_out.txt
grep -vf ${FILTERED_FLAGGER}/$genome.reads_to_filter_out.txt ${FILTERED_FLAGGER}/$genome.fastq_reads.bed > ${FILTERED_FLAGGER}/$genome.fastq_reads.filtered.bed

#get the coordinates of reads that overlap with flagger-inferred error regions; consider only reads with MAPQ >= 20
bedtools intersect -a ${FILTERED_FLAGGER}/$genome.fastq_reads.filtered.bed -b ${FILTERED_FLAGGER}/$genome.flagger_errors.bed -wa | awk '$5 >= 20 {print $0}' > ${FILTERED_FLAGGER}/$genome.error_overlapping_reads.MAPQ20.bed

#merge coordinates of MAPQ >= 20 reads that span an 'error' region 
bedtools merge -i ${FILTERED_FLAGGER}/$genome.error_overlapping_reads.MAPQ20.bed > ${FILTERED_FLAGGER}/$genome.error_overlapping_reads.MAPQ20.consensus.bed
rm ${FILTERED_FLAGGER}/$genome.error_overlapping_reads.MAPQ20.bed

#get the revised error regions (i.e. those not spanned by MAPQ >= 20 alignments)
bedtools subtract -a ${FILTERED_FLAGGER}/$genome.flagger_errors.bed -b ${FILTERED_FLAGGER}/$genome.error_overlapping_reads.MAPQ20.consensus.bed > ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision1.bed

###############revise flagger-based errors based on overlap with non-error regions (sequences with at least 1kb alignment in a non-error region are considered correctly aligned; stretches of error regions covered by these reads are then revised to non-errors) 
#merge adjacent or overlapping error regions
bedtools merge -i ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision1.bed > ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision1.consensus.bed

#get non-error genome coordinates
awk '{print $1,0,$2}' $FLAGGER/${genome}.fasta.fai | sed 's/ /\t/g' > ${FILTERED_FLAGGER}/${genome}.fasta.bed
bedtools subtract -a ${FILTERED_FLAGGER}/${genome}.fasta.bed -b ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision1.consensus.bed > ${FILTERED_FLAGGER}/${genome}.revision1.error_free.bed
rm ${FILTERED_FLAGGER}/${genome}.fasta.bed

#get reads that cover non-error regions of the genome for at least 1kb
bedtools intersect -a ${FILTERED_FLAGGER}/${genome}.fastq_reads.filtered.bed -b ${FILTERED_FLAGGER}/${genome}.revision1.error_free.bed -wo | awk '$10 >= 1000 {print $1,$2,$3,$4,$5,$6}' | uniq | sed 's/ /\t/g' > ${FILTERED_FLAGGER}/$genome.reads_1kb_overlap_nonerror_regions.bed
bedtools subtract -a ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision1.bed -b ${FILTERED_FLAGGER}/$genome.reads_1kb_overlap_nonerror_regions.bed > ${FILTERED_FLAGGER}/${genome}.flagger_errors.revision2.bed
rm ${FILTERED_FLAGGER}/$genome.reads_1kb_overlap_nonerror_regions.bed ${FILTERED_FLAGGER}/${genome}.revision1.error_free.bed