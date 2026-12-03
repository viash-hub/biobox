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
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --bai "$test_data_dir/reads.bam.bai" \
  --output "$out_dir/reads.flagstat"
check_file_exists "$out_dir/reads.flagstat" "flagstat output"
check_equals "$(cat "$out_dir/reads.flagstat")" "$(cat <<'EOF'
6 + 0 in total (QC-passed reads + QC-failed reads)
6 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
6 + 0 mapped (100.00% : N/A)
6 + 0 primary mapped (100.00% : N/A)
6 + 0 paired in sequencing
3 + 0 read1
3 + 0 read2
6 + 0 properly paired (100.00% : N/A)
6 + 0 with itself and mate mapped
0 + 0 singletons (0.00% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
EOF
)" "flagstat output"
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
  --input "$test_data_dir/singleton.bam" \
  --bai "$test_data_dir/singleton.bam.bai" \
  --output "$out_dir/singleton.flagstat"
check_file_exists "$out_dir/singleton.flagstat" "flagstat output"
check_equals "$(cat "$out_dir/singleton.flagstat")" "$(cat <<'EOF'
8 + 0 in total (QC-passed reads + QC-failed reads)
8 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
7 + 0 mapped (87.50% : N/A)
7 + 0 primary mapped (87.50% : N/A)
8 + 0 paired in sequencing
4 + 0 read1
4 + 0 read2
6 + 0 properly paired (75.00% : N/A)
6 + 0 with itself and mate mapped
1 + 0 singletons (12.50% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
EOF
)" "flagstat output"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Write the counts in JSON format with --output_fmt"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output_fmt json \
  --output "$out_dir/reads.json"
check_file_exists "$out_dir/reads.json" "flagstat output"
check_file_contains "$out_dir/reads.json" '"QC-passed reads"' "flagstat JSON output"
check_file_contains "$out_dir/reads.json" '"total": 6' "flagstat JSON output"
log "✅ TEST 3 completed successfully"

print_test_summary "All tests"
