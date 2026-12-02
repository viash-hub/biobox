#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
# A coordinate-sorted BAM with 4 read pairs, so that mates are not next to
# each other
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 4
samtools sort -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"

# Check that a BAM has 8 reads and that the two reads of each pair are next
# to each other
check_collated() {
  local bam="$1"
  check_file_exists "$bam" "collated BAM"
  check_equals "$(samtools view -c "$bam")" "8" "number of reads in $bam"
  check_equals "$(samtools view "$bam" | cut -f1 | uniq | wc -l)" "4" \
    "number of read name groups in $bam"
}

log "Starting TEST 1: Collate a coordinate-sorted BAM"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/collated.bam"
check_collated "$out_dir/collated.bam"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Collate with --fast"
"$meta_executable" \
  --fast \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/fast_collated.bam"
check_collated "$out_dir/fast_collated.bam"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Collate with --compression"
"$meta_executable" \
  --compression 8 \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/comp_collated.bam"
check_collated "$out_dir/comp_collated.bam"
log "✅ TEST 3 completed successfully"

print_test_summary "All tests"
