#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
create_test_fasta "$test_data_dir/reference.fasta" 1 1000
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
expected_reads=$(samtools view "$test_data_dir/reads.sam")

log "Starting TEST 1: Convert SAM to BAM"
"$meta_executable" \
  ---cpus 2 \
  --bam \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/reads.bam"
check_file_exists "$out_dir/reads.bam" "BAM output"
check_equals "$(gzip -dc "$out_dir/reads.bam" | head -c 3)" "BAM" "BAM magic"
check_equals "$(samtools view "$out_dir/reads.bam")" "$expected_reads" "reads"
check_file_contains <(samtools view -H "$out_dir/reads.bam") \
  '^@PG.*samtools view.* -@ 2' "samtools view @PG line"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Convert SAM to CRAM with --reference"
"$meta_executable" \
  --cram \
  --reference "$test_data_dir/reference.fasta" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/reads.cram"
check_file_exists "$out_dir/reads.cram" "CRAM output"
check_equals "$(head -c 4 "$out_dir/reads.cram")" "CRAM" "CRAM magic"
check_equals "$(samtools view -T "$test_data_dir/reference.fasta" "$out_dir/reads.cram" | cut -f1-11)" \
  "$(echo "$expected_reads" | cut -f1-11)" "reads"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Count reads with --count"
"$meta_executable" \
  --count \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/reads.count"
check_file_exists "$out_dir/reads.count" "count output"
check_equals "$(cat "$out_dir/reads.count")" "6" "number of reads"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Keep only read 1 of each pair with --excl_flags"
"$meta_executable" \
  --excl_flags "0x80" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/read1.sam"
check_file_exists "$out_dir/read1.sam" "SAM output"
check_equals "$(cut -f1,2 "$out_dir/read1.sam" | tr '\t\n' ': ')" \
  "pair1:99 pair2:99 pair3:99 " "read names and flags"
log "✅ TEST 4 completed successfully"

print_test_summary "All tests"
