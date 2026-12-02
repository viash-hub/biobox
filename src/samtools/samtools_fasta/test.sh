#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# FASTQ records start with "@", FASTA records with ">"
ext="fa"
header=">"

# --- Shared fixtures ---
# 3 read pairs, so read names "pair1" to "pair3"
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools view -b -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"

# Print the read names of a FASTA/FASTQ file on one line
read_names() {
  grep "^$header" "$1" | sed "s/^$header//" | tr '\n' ' '
}

log "Starting TEST 1: Convert all reads of a BAM file"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/reads.$ext"
check_file_exists "$out_dir/reads.$ext" "output"
check_equals "$(read_names "$out_dir/reads.$ext")" \
  "pair1/1 pair1/2 pair2/1 pair2/2 pair3/1 pair3/2 " "read names"
check_equals "$(sed -n 2p "$out_dir/reads.$ext")" "$(atcg_sequence 1 50)" "sequence of pair1/1"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Convert all reads of a SAM file"
"$meta_executable" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/reads_from_sam.$ext"
check_file_exists "$out_dir/reads_from_sam.$ext" "output"
check_equals "$(cat "$out_dir/reads_from_sam.$ext")" "$(cat "$out_dir/reads.$ext")" \
  "output compared with TEST 1"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Write read 1 and read 2 to separate files"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --read1 "$out_dir/reads.1.$ext" \
  --read2 "$out_dir/reads.2.$ext" \
  --output "$out_dir/reads.other.$ext"
check_file_exists "$out_dir/reads.1.$ext" "read 1 output"
check_file_exists "$out_dir/reads.2.$ext" "read 2 output"
check_file_exists "$out_dir/reads.other.$ext" "output"
# samtools adds the /1 and /2 suffixes only when both reads go to the same file
check_equals "$(read_names "$out_dir/reads.1.$ext")" "pair1 pair2 pair3 " "read 1 names"
check_equals "$(read_names "$out_dir/reads.2.$ext")" "pair1 pair2 pair3 " "read 2 names"
check_file_empty "$out_dir/reads.other.$ext" "output for other reads"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Keep only read 1 of each pair with --excl_flags"
"$meta_executable" \
  --input "$test_data_dir/reads.sam" \
  --excl_flags "0x80" \
  --output "$out_dir/read1_only.$ext"
check_file_exists "$out_dir/read1_only.$ext" "output"
check_equals "$(read_names "$out_dir/read1_only.$ext")" "pair1/1 pair2/1 pair3/1 " "read names"
log "✅ TEST 4 completed successfully"

print_test_summary "All tests"
