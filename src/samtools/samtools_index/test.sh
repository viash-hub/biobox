#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
# Read 1 of the 3 pairs starts at 1, 21 and 41 (50 bp), read 2 at 101, 121
# and 141, so 3 reads overlap seq1:1-50
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools sort -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"

# Check that an index works for a region query: put the BAM and the index
# together in a new directory and count the reads in seq1:1-50
check_region_query() {
  local index="$1"
  local index_ext="$2"
  local query_dir="$test_data_dir/query_$index_ext"
  mkdir -p "$query_dir"
  cp "$test_data_dir/reads.bam" "$query_dir/reads.bam"
  cp "$index" "$query_dir/reads.bam.$index_ext"
  check_equals "$(samtools view -c "$query_dir/reads.bam" seq1:1-50)" "3" \
    "number of reads in seq1:1-50 with the $index_ext index"
}

log "Starting TEST 1: Create a BAI index"
"$meta_executable" \
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --bai \
  --output "$out_dir/reads.bam.bai"
check_file_exists "$out_dir/reads.bam.bai" "BAI index"
check_equals "$(head -c 3 "$out_dir/reads.bam.bai")" "BAI" "BAI index magic"
check_region_query "$out_dir/reads.bam.bai" bai
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Create a CSI index"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --csi \
  --output "$out_dir/reads.bam.csi"
check_file_exists "$out_dir/reads.bam.csi" "CSI index"
check_equals "$(gzip -dc "$out_dir/reads.bam.csi" | head -c 3)" "CSI" "CSI index magic"
check_region_query "$out_dir/reads.bam.csi" csi
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Create a CSI index with --min_shift"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --csi \
  --min_shift 16 \
  --output "$out_dir/min_shift.bam.csi"
check_file_exists "$out_dir/min_shift.bam.csi" "CSI index"
# The CSI header is the magic "CSI\1" followed by min_shift as a 32-bit integer
check_equals "$(gzip -dc "$out_dir/min_shift.bam.csi" | od -An -tu4 -j4 -N4 | tr -d ' ')" "16" \
  "CSI index min_shift"
check_region_query "$out_dir/min_shift.bam.csi" csi
log "✅ TEST 3 completed successfully"

print_test_summary "All tests"
