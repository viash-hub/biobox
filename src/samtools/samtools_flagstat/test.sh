#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

log "Starting TEST 1: Count the reads of a BAM file"
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools sort -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"
samtools index "$test_data_dir/reads.bam"
"$meta_executable" \
  --bam "$test_data_dir/reads.bam" \
  --bai "$test_data_dir/reads.bam.bai" \
  --output "$out_dir/reads.flagstat"
check_file_exists "$out_dir/reads.flagstat" "flagstat output"
check_file_contains "$out_dir/reads.flagstat" "^6 + 0 in total" "flagstat output"
check_file_contains "$out_dir/reads.flagstat" "^6 + 0 properly paired" "flagstat output"
check_file_contains "$out_dir/reads.flagstat" "^0 + 0 singletons" "flagstat output"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Count the reads of a BAM file with a singleton"
# Add a pair whose second read is unmapped (placed at the position of its mate)
{
  cat "$test_data_dir/reads.sam"
  printf 'single1\t73\tseq1\t500\t60\t50M\t=\t500\t0\t%s\t%s\n' \
    "$(atcg_sequence 500 50)" "$(printf 'I%.0s' $(seq 1 50))"
  printf 'single1\t133\tseq1\t500\t0\t*\t=\t500\t0\t%s\t%s\n' \
    "$(atcg_sequence 500 50)" "$(printf 'I%.0s' $(seq 1 50))"
} > "$test_data_dir/singleton.sam"
samtools sort -o "$test_data_dir/singleton.bam" "$test_data_dir/singleton.sam"
samtools index "$test_data_dir/singleton.bam"
"$meta_executable" \
  --bam "$test_data_dir/singleton.bam" \
  --bai "$test_data_dir/singleton.bam.bai" \
  --output "$out_dir/singleton.flagstat"
check_file_exists "$out_dir/singleton.flagstat" "flagstat output"
check_file_contains "$out_dir/singleton.flagstat" "^8 + 0 in total" "flagstat output"
check_file_contains "$out_dir/singleton.flagstat" "^7 + 0 mapped" "flagstat output"
check_file_contains "$out_dir/singleton.flagstat" "^1 + 0 singletons" "flagstat output"
log "✅ TEST 2 completed successfully"

print_test_summary "All tests"
