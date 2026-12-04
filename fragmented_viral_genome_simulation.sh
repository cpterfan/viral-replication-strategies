################################### II ####################################
# Workflow of fragmented viral contigs

# Steps:
# 1. Simulate fragments of the test dataset contigs with bbmap (randomreads.sh).
# 2. Check terminal repeats with checkV.


# Requirements:
# - bbmap (v40.02)
# - CheckV  (v0.7.0)


# Author: Erfan Khamespanah
# Date: 16/June/2026
################################### II ####################################

############ 1. Simulate fragments of the test dataset contigs with bbmap ############

REF=/path/to/merged_test_dataset_contigs.fna
OUT_DIR=/path/to/randomreads_output
for LEN in {1000..50000..1000};do
    OUT_FILE=$OUT_DIR/rand_contigs_${LEN}.fna
    randomreads.sh \
    ref=$REF \
    out=$OUT_FILE \
    length=$LEN \
    reads=500
done


############ 2. Check terminal repeats with checkV ############

IN_DIR=/path/to/random_contigs_1_50kb/
OUT_DIR=/path/to/random_contigs_1_50kb/checkv_output
CHECKV_DB=/path/to/checkv_database

for IN_FILE in $IN_DIR/*.fna; do
    FILENAME=$(basename $IN_FILE)

    checkv end_to_end \
    $IN_FILE \
    $OUT_DIR/${FILENAME%.*} \
    -d $CHECKV_DB

done
