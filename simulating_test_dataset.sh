################################### I ####################################
# Workflow of Simulated Metagenomic Test Dataset

# Steps:
# 1. Simulate sequencing short reads from the test dataset contigs with InSilicoSeq.
# 2. Assembly of simulated reads with MetaviralSPAdes.
# 3. Mapping of contigs longer than 3kb to the test dataset contigs. 

# Requirements:
# - InSilicoSeq (v2.0.1)
# - SPAdes (v4.2.0)
# - seqkit (v2.10.0)
# - minimap2 (v2.30-r1287)

# Author: Erfan Khamespanah
# Date: 16/June/2026
################################### I ####################################


############ 1. Read Simulation ############
iss generate \
--cpus 6 \
--compress \
--n_reads 50000000 \
--abundance uniform \
--model NovaSeq \
--genomes /path/to/test_dataset_contigs.fasta \
--fragment-length 150 \
--fragment-length-sd 10 \
--sequence_type metagenomics \
--output /path/to/simulated_reads


############ 2. Assembly ############
PAIR_1=/path/to/simulated_reads/simulated_reads_R1.fastq.gz
PAIR_2=/path/to/simulated_reads/simulated_reads_R2.fastq.gz
OUT_DIR=/path/to/output_dir_assembly/
FILENAME=$(basename $PAIR_1)

metaspades.py \
-1 $PAIR_1 \
-2 $PAIR_2 \
-o $OUT_DIR \
-t 10


############ 3. Length Filtering and Mapping Long Contigs to The Reference Genomes ############
seqkit seq \
--min-len 3000 \
/path/to/output_dir_assembly/simulated_contigs.fasta > /path/to/output_dir_assembly/simulated_contigs_3k.fasta


QUERY=/path/to/output_dir_assembly/simulated_contigs_3k.fasta
REFERENCE=/path/to/reference_test_contigs/mavrich_or_ncbi_ref_contigs.fasta
OUTPUT_DIR=/path/to/output_dir_mapping/

minimap2 \
-x lr:hq \
--secondary=no \
-t 6 \
-o /path/to/output_dir_mapping/mimimap2_mapping.tsv \
$REFERENCE \
$QUERY

