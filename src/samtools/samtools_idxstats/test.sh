#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

log "Starting TEST 1: Report the reads of an indexed BAM file"
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools sort -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"
# Write the index to a different directory, so samtools only finds it with -X
mkdir -p "$test_data_dir/index"
samtools index -o "$test_data_dir/index/reads.bai" "$test_data_dir/reads.bam"
"$meta_executable" \
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --customized_index "$test_data_dir/index/reads.bai" \
  --output "$out_dir/reads.idxstats" 2> "$out_dir/reads.log"
check_file_exists "$out_dir/reads.idxstats" "idxstats output"
# Without the index, samtools reverts to a slow method and writes an error
check_file_not_contains "$out_dir/reads.log" "fail to load index" "idxstats log"
check_equals "$(cat "$out_dir/reads.idxstats")" \
  "$(printf 'seq1\t1000\t6\t0\n*\t0\t0\t0')" "idxstats output"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Report the reads of a BAM file with a placed unmapped read"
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
  --input "$test_data_dir/singleton.bam" \
  --output "$out_dir/singleton.idxstats"
check_file_exists "$out_dir/singleton.idxstats" "idxstats output"
check_equals "$(cat "$out_dir/singleton.idxstats")" \
  "$(printf 'seq1\t1000\t7\t1\n*\t0\t0\t0')" "idxstats output"
log "✅ TEST 2 completed successfully"

print_test_summary "All tests"
