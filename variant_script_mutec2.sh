#!/bin/bash
# this is a GATK4 somatic variant calling pipeline developed by Abutaleb19604009


echo 'write up directories, short cut.....'
# write up the directories
res='/project/data/resources'
ref='/project/data/reference'
normal='/project/data/fastq/normal'
tumor='/project/data/fastq/tumor'
result='/project/results'
align_read='/project/align_read'
data='/home/taleb/variant_calling/data'

# download the seqenecig data 

# this is raw fasta reads

if false; then

wget -c -P ${data}/normal https://zenodo.org/record/2582555/files/SLGFSK-N_231335_r1_chr5_12_17.fastq.gz
wget -c -P ${data}/normal https://zenodo.org/record/2582555/files/SLGFSK-N_231335_r2_chr5_12_17.fastq.gz

# lets download the raw tumor reads
wget -c -P ${data}/tumor https://zenodo.org/record/2582555/files/SLGFSK-T_231336_r1_chr5_12_17.fastq.gz
wget -c -P ${data}/tumor https://zenodo.org/record/2582555/files/SLGFSK-T_231336_r2_chr5_12_17.fastq.gz

# now download the reference genome file and generate reusable fies from the reference file
wget -c -P /home/taleb/variant_calling/reference https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz




#now take all the necessary path into variable
ref='/project/data/reference'

# index the ref genome file fore downstream analysis

samtools faidx ${ref}/hg38.fa.bgz.fa


# generation of dict file from the reference genome file by gatk tool

echo 'reference variable is loaded'
ref='/project/data/reference'
gatk CreateSequenceDictionary -R ${ref}/hg38.fa.bgz.fa -O ${ref}/hg38.dict

# download the BQSR file from the GATK resource bundle
echo 'base quality score re-calibration...'
res='/project/data/resources'

wget -P ${res} https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf
wget -P ${res} https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.idx


echo 'write up directories, short cut.....'
# write up the directories 
res='/project/data/resources'
ref='/project/data/reference'
normal='/project/data/fastq/normal'
tumor='/project/data/fastq/tumor'
result='/project/results'
align_read='/project/align_read'


#-------------------------------------------------------------------------
#-------------------------------------------------------------------------
# start the qc step

# now do the QC of raw read obtained from the sample

echo 'now check the quality of the raw normal reads'

fastqc --outdir ${normal} ${normal}/SLGFSK-N_231335_r1_chr5_12_17.fastq.gz 
fastqc --outdir ${normal} ${normal}/SLGFSK-N_231335_r2_chr5_12_17.fastq.gz 

echo 'now check the quality of the raw tumor reads...'
tumor='/project/data/fastq/tumor'
fastqc --outdir ${tumor} ${tumor}/SLGFSK-T_231336_r1_chr5_12_17.fastq.gz
fastqc --outdir ${tumor} ${tumor}/SLGFSK-T_231336_r2_chr5_12_17.fastq.gz

#------------------------------------------------------------------------------
# map to the reference genome using BWA-MEM

# BWA index to the reference genome
ref='/project/data/reference'
echo 'bwa indexing...'
bwa index ${ref}/hg38.fa.bgz.fa


#now alignment with the reference genome after indexing
# first step is aligning the normal reads to the reference genome
ref='/project/data/reference'
bwa mem -t 4 \
${ref}/hg38.fa.bgz.fa \
${normal}/SLGFSK-N_231335_r1_chr5_12_17.fastq.gz \
${normal}/SLGFSK-N_231335_r2_chr5_12_17.fastq.gz \
> ${normal}/normal.sam


# second step is aligning the tumor reads to the reference genome


bwa mem -t 4 \
${ref}/hg38.fa.bgz.fa \
${tumor}/SLGFSK-T_231336_r1_chr5_12_17.fastq.gz \
${tumor}/SLGFSK-T_231336_r2_chr5_12_17.fastq.gz \
> ${tumor}/tumor.sam


#--------------------------------------------------------------------
# the next step is the markduplicate and sort by gatk
# check the readgroup header first before running this with # samtools view -H normal.sam
# grep '^@RG' normal.sam
#if readgropu are not present, we have to add them first
#-----------------------------------------------------------------------
# add the read gropu first

gatk AddOrReplaceReadGroups \
-I ${tumor}/tumor.sam \
-O ${tumor}/tumor_RG.bam \
-RGID tumor \
-RGLB tumor_library \
-RGPL ILLUMINA \
-RGPU tumor_unit \
-RGSM tumor

gatk AddOrReplaceReadGroups \
-I ${normal}/normal.sam \
-O ${normal}/normal_RG.bam \
-RGID normal \
-RGLB normal_library \
-RGPL ILLUMINA \
-RGPU normal_unit \
-RGSM normal



gatk MarkDuplicatesSpark -I ${normal}/normal_RG.bam -O ${normal}/normal_dedup.bam

gatk MarkDuplicatesSpark -I ${tumor}/tumor_RG.bam -O ${tumor}/tumor_dedup.bam

#----------------------------------------------------------------
# now check the bam integrity
echo 'quichcheck bam integrity...'
samtools quickcheck ${normal}/normal_dedup.bam
samtools quickcheck ${tumor}/tumor_dedup.bam
# no output for this means both the files have passed the integrity test
#------------------------------------------------------------------

gatk CreateSequenceDictionary \
-R /project/data/reference/hg38.fa.bgz.fa \
-O /project/data/reference/hg38.fa.bgz.dict

echo "STEP 4: Base quality recalibration"
echo 'direcotry rewritten...'

known_sites='/project/data/resources/Homo_sapiens_assembly38.dbsnp138.vcf'
normal='/project/data/fastq/normal'
tumor='/project/data/fastq/tumor'
ref='/project/data/reference'

# Build recalibration models
gatk BaseRecalibrator \
-I ${normal}/normal_dedup.bam \
-R ${ref}/hg38.fa \
--known-sites ${known_sites} \
-O ${normal}/normal_recal_data.table

gatk BaseRecalibrator \
-I ${tumor}/tumor_dedup.bam \
-R ${ref}/hg38.fa \
--known-sites ${known_sites} \
-O ${tumor}/tumor_recal_data.table



#-------------test and generate a log file 

# Apply recalibration
echo 'BASE QUALTIY RECALIBRATION...'
gatk ApplyBQSR \
-I ${normal}/normal_dedup.bam \
-R ${ref}/hg38.fa \
--bqsr-recal-file ${normal}/normal_recal_data.table \
-O ${normal}/normal_dedup_bqsr.bam

gatk ApplyBQSR \
-I ${tumor}/tumor_dedup.bam \
-R ${ref}/hg38.fa \
--bqsr-recal-file ${tumor}/tumor_recal_data.table \
-O ${tumor}/tumor_dedup_bqsr.bam
#--------------------------------------------------------------------------

echo "STEP 5: Collect Alignment & Insert Size Metrics"

# Normal
gatk CollectAlignmentSummaryMetrics \
-R ${ref}/hg38.fa \
-I ${normal}/normal_dedup_bqsr.bam \
-O ${normal}/normal_alignment_metrics.txt

gatk CollectInsertSizeMetrics \
-I ${normal}/normal_dedup_bqsr.bam \
-O ${normal}/normal_insert_size_metrics.txt \
-H ${normal}/normal_insert_size_histogram.pdf

# Tumor
gatk CollectAlignmentSummaryMetrics \
-R ${ref}/hg38.fa \
-I ${tumor}/tumor_dedup_bqsr.bam \
-O ${tumor}/tumor_alignment_metrics.txt

gatk CollectInsertSizeMetrics \
-I ${tumor}/tumor_dedup_bqsr.bam \
-O ${tumor}/tumor_insert_size_metrics.txt \
-H ${tumor}/tumor_insert_size_histogram.pdf
fi
#-------------------------------------------------------------
echo 'run mutec2...'
# now run mutec2

gatk Mutect2 \
-R ${ref}/hg38.fa \
-I ${tumor}/tumor_dedup_bqsr.bam \
-I ${normal}/normal_dedup_bqsr.bam \
-normal normal \
-O /project/data/somatic_variants.vcf.gz
