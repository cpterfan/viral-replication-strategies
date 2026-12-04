################################### III ####################################
# Workflow of IBD analysis

# Steps:
# 1. Quality control and trimming with fastp
# 2. Removal of host (human) contamination with Bowtie2
# 3. Map non-human reads to the Gut Phage Database genome library using Bowtie2
# 4. Convert SAM → BAM, sort, index and read quantification using samtools
# 5. Calculate TPM values from the filtered read counts and genome sizes

# Requirements:
# - fastp (v0.23.2)
# - bowtie2 (v2.5.4)
# - Human genome Bowtie2 index (e.g., GRCh38_noalt_as)
# - seqkit (v2.10.0)
# - samtools (v1.23)



# Author: Erfan Khamespanah
# Date: 16/June/2026
################################### III ####################################

############ 1. Quality control and trimming with fastp ############
# Output directory
OUT_DIR=/path/to/output/directory/trimmed_reads

# Input paired-end reads
PAIR_1=/path/to/sample_UC_5_R1.fastq.gz
PAIR_2=/path/to/sample_UC_5_R2.fastq.gz

# Extract filenames
FILENAME_1=$(basename $PAIR_1)
FILENAME_2=$(basename $PAIR_2)

# Run fastp for quality control and trimming
fastp \
  --in1 $PAIR_1 \
  --in2 $PAIR_2 \
  --out1 $OUT_DIR/"trimmed_${FILENAME_1}" \
  --out2 $OUT_DIR/"trimmed_${FILENAME_2}" \
  --html $OUT_DIR/fastp_${FILENAME_1}.html \
  --json $OUT_DIR/fastp_${FILENAME_1}.json \
  --compression 4 \
  --n_base_limit 10 \
  --length_required 60 \
  --cut_front \
  --cut_tail \
  --cut_window_size 4 \
  --cut_mean_quality 20 \
  --correction \
  --trim_poly_g \
  --trim_poly_x \
  --threads 8 

############ 2. Removal of human contamination with Bowtie2 ############
# Define output directory and reference index
OUT_DIR=/path/to/output/directory/clean_reads
BOWTIE_INDEX=/path/to/human_genome_index/GRCh38_noalt_as

# Define input paired-end read files
PAIR_1=$OUT_DIR/"trimmed_sample_UC_5_R1.fastq.gz"
PAIR_2=$OUT_DIR/"trimmed_sample_UC_5_R2.fastq.gz"

# Extract the base name of the first read file (used for naming outputs)
FILENAME=$(basename $PAIR_1)

# Run Bowtie2 to align reads to the human genome
bowtie2 \
  -x $BOWTIE_INDEX \
  --end-to-end \
  -1 $PAIR_1 \
  -2 $PAIR_2 \
  --un-conc-gz $OUT_DIR/"clean_${FILENAME:8:-12}.fastq.gz" \
  -S /dev/null \
  --threads 8

############ 3. (1/2) Creating bowtie2 index from Gut Phage Database Genomes ############
OUT_DIR=/path/to/output/directory/bowtie_mapping/
IN_FILE=/path/to/output/directory/Gut_Phage_Database.fna
INDEX_DIR=/path/to/output/directory/bowtie_mapping/bowtie_index/gpd_index

bowtie2-build \
--threads 20 \
--verbose \
$IN_FILE \
$INDEX_DIR


############ 3. (2/2) Mapping Non-human Reads to Gut Phage Database Library ############
OUT_DIR=/path/to/output/directory/bowtie_mapping
BOWTIE_INDEX=/path/to/output/directory/bowtie_mapping/bowtie_index/gpd_index
PAIR_1=/path/to/output/directory/clean_reads/clean_sample_UC_5.fastq.1.gz
PAIR_2=/path/to/output/directory/clean_reads/clean_sample_UC_5.fastq.2.gz
FILENAME=$(basename $PAIR_1)

bowtie2 \
  -x $BOWTIE_INDEX \
  --sensitive \
  -1 $PAIR_1 \
  -2 $PAIR_2 \
  -S $OUT_DIR/"mapping_${FILENAME:6:-11}.sam" \
  --threads 12

############ 4. SAM to BAM Conversion, Sorting, Indexing and Read quantification ############
OUT_DIR=/path/to/output/directory/bowtie_mapping
SAMFILE=/path/to/output/directory/bowtie_mapping/sample_UC_5.sam
FILENAME=$(basename $SAMFILE)
SORTED_FILE=$OUT_DIR/"sorted_${FILENAME::-4}.bam"

samtools view --threads 4 -bS $SAMFILE | samtools sort --threads 4 -o $SORTED_FILE
samtools index --threads 4 $SORTED_FILE
samtools idxstats $SORTED_FILE > $OUT_DIR/"counts_${FILENAME::-4}.tsv"

############ 5. TPM Calculation ############
# Usage: ./calculate_tpm_from_bowtie.sh input.tsv raw_count_column genome_size_column output.tsv
# Example: ./calculate_tpm_from_bowtie.sh counts_sample_1.tsv 3 2 tpm_sample_1.tsv

INPUT_FILE="$1"
RAW_COUNT_COL="$2"
GENOME_SIZE_COL="$3"
OUTPUT_FILE="$4"


if [ $# -ne 4 ]; then
  echo "Usage: $0 <input_file> <raw_count_column> <genome_size_column> <output_file>"
  exit 1
fi

# calculate sum of RPKs
RPK_SUM=$(awk -v RC="$RAW_COUNT_COL" -v GS="$GENOME_SIZE_COL" '
BEGIN { FS = OFS = "\t" }
{
  RAW_COUNT = $RC + 0
  GENOME_SIZE = $GS + 0
  if (RAW_COUNT > 0 && GENOME_SIZE > 0) {
    RPK = RAW_COUNT / (GENOME_SIZE / 1000)
      sum += RPK
  }
} END { print sum }' "$INPUT_FILE")

# calculate TPM and append it as a new column
awk -v RC="$RAW_COUNT_COL" -v GS="$GENOME_SIZE_COL" -v SUM_RPK="$RPK_SUM" '
BEGIN { FS = OFS = "\t" }
{
  RAW_COUNT = $RC + 0
  GENOME_SIZE = $GS + 0
  if (RAW_COUNT > 0 && GENOME_SIZE > 0 && SUM_RPK > 0) {
    RPK = RAW_COUNT / (GENOME_SIZE / 1000)
    TPM = (RPK / SUM_RPK) * 1e6
  } else {
    TPM = 0
  }
  print $0, TPM  # Add TPM as new last column
}' "$INPUT_FILE" > "$OUTPUT_FILE"

echo "TPM calculation done. Output written to $OUTPUT_FILE"
