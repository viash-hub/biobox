#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
# An unsorted BAM: read 1 and read 2 of each pair are next to each other
create_test_fasta "$test_data_dir/reference.fasta" 1 1000
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools view -b -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"
expected_positions="1 21 41 101 121 141"

# Print the positions of the reads of a SAM/BAM/CRAM file on one line
read_positions() {
  samtools view "$@" | cut -f4 | tr '\n' ' ' | sed 's/ $//'
}

log "Starting TEST 1: Sort a BAM file by coordinate"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/sorted.bam"
check_file_exists "$out_dir/sorted.bam" "sorted BAM"
check_equals "$(read_positions "$out_dir/sorted.bam")" "$expected_positions" "read positions"
check_file_contains <(samtools view -H "$out_dir/sorted.bam") "SO:coordinate" "BAM header"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Sort a BAM file by read name (ASCII)"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --ascii_sort \
  --output "$out_dir/ascii_sorted.bam"
check_file_exists "$out_dir/ascii_sorted.bam" "sorted BAM"
check_equals "$(samtools view "$out_dir/ascii_sorted.bam" | cut -f1 | tr '\n' ' ')" \
  "pair1 pair1 pair2 pair2 pair3 pair3 " "read names"
check_file_contains <(samtools view -H "$out_dir/ascii_sorted.bam") "SO:queryname" "BAM header"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Sort a BAM file with --compression"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --compression 5 \
  --output "$out_dir/compressed_sorted.bam"
check_file_exists "$out_dir/compressed_sorted.bam" "sorted BAM"
check_equals "$(samtools view "$out_dir/compressed_sorted.bam")" \
  "$(samtools view "$out_dir/sorted.bam")" "reads compared with TEST 1"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Sort a BAM file with CPU and memory settings"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/resources_sorted.bam" \
  ---cpus 2 \
  ---memory 1GB
check_file_exists "$out_dir/resources_sorted.bam" "sorted BAM"
check_file_contains <(samtools view -H "$out_dir/resources_sorted.bam") \
  '^@PG.*samtools sort.* -@ 2 -m [0-9]*M' "samtools sort @PG line"
check_equals "$(samtools view "$out_dir/resources_sorted.bam")" \
  "$(samtools view "$out_dir/sorted.bam")" "reads compared with TEST 1"
log "✅ TEST 4 completed successfully"

log "Starting TEST 5: Sort a BAM file to CRAM with --reference"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/sorted.cram" \
  --output_fmt CRAM \
  --reference "$test_data_dir/reference.fasta"
check_file_exists "$out_dir/sorted.cram" "sorted CRAM"
check_equals "$(head -c 4 "$out_dir/sorted.cram")" "CRAM" "CRAM magic"
check_equals "$(read_positions -T "$test_data_dir/reference.fasta" "$out_dir/sorted.cram")" \
  "$expected_positions" "read positions"
log "✅ TEST 5 completed successfully"

print_test_summary "All tests"
