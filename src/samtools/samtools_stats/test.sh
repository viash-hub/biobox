#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
# 3 read pairs whose reads overlap by 20 bp (50 bp reads, 80 bp fragments),
# plus a copy of pair1 marked as duplicates: 8 reads, 400 bases, 2 duplicates
create_test_paired_sam "$test_data_dir/pairs.sam" seq1 1000 3 50 80
{
  cat "$test_data_dir/pairs.sam"
  samtools view "$test_data_dir/pairs.sam" \
    | awk -v OFS='\t' '$1 == "pair1" { $1 = "dup1"; $2 = $2 + 1024; print }'
} > "$test_data_dir/reads.sam"
samtools sort -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"
samtools index "$test_data_dir/reads.bam"

# Print the value of a summary number (SN) line
summary_number() {
  local stats_file="$1"
  local name="$2"
  awk -F'\t' -v name="$name:" '$1 == "SN" && $2 == name { print $3 }' "$stats_file"
}

log "Starting TEST 1: Statistics of a BAM file"
"$meta_executable" \
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --bai "$test_data_dir/reads.bam.bai" \
  --output "$out_dir/reads.stats"
check_file_exists "$out_dir/reads.stats" "stats output"
check_equals "$(summary_number "$out_dir/reads.stats" "raw total sequences")" "8" "raw total sequences"
check_equals "$(summary_number "$out_dir/reads.stats" "reads duplicated")" "2" "reads duplicated"
check_equals "$(summary_number "$out_dir/reads.stats" "bases mapped (cigar)")" "400" "bases mapped (cigar)"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Statistics with --remove_dups"
"$meta_executable" \
  --remove_dups \
  --input "$test_data_dir/reads.bam" \
  --bai "$test_data_dir/reads.bam.bai" \
  --output "$out_dir/remove_dups.stats"
check_file_exists "$out_dir/remove_dups.stats" "stats output"
check_equals "$(summary_number "$out_dir/remove_dups.stats" "filtered sequences")" "2" "filtered sequences"
check_equals "$(summary_number "$out_dir/remove_dups.stats" "reads duplicated")" "0" "reads duplicated"
check_equals "$(summary_number "$out_dir/remove_dups.stats" "bases mapped (cigar)")" "300" "bases mapped (cigar)"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Statistics with --remove_overlaps"
"$meta_executable" \
  --remove_overlaps \
  --input "$test_data_dir/reads.bam" \
  --bai "$test_data_dir/reads.bam.bai" \
  --output "$out_dir/remove_overlaps.stats"
check_file_exists "$out_dir/remove_overlaps.stats" "stats output"
# Each of the 4 pairs overlaps by 20 bp, so 80 bases fewer than in TEST 1
check_equals "$(summary_number "$out_dir/remove_overlaps.stats" "bases mapped (cigar)")" "320" "bases mapped (cigar)"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Statistics of a CRAM file with --reference"
create_test_fasta "$test_data_dir/cram_reference.fasta" 1 1000
samtools view -C -T "$test_data_dir/cram_reference.fasta" -o "$test_data_dir/reads.cram" "$test_data_dir/reads.bam"
# Move the reference, so that samtools cannot find it from the CRAM header
mkdir -p "$test_data_dir/reference"
mv "$test_data_dir/cram_reference.fasta" "$test_data_dir/reference/reference.fasta"
rm -f "$test_data_dir/cram_reference.fasta.fai"
"$meta_executable" \
  --reference "$test_data_dir/reference/reference.fasta" \
  --input "$test_data_dir/reads.cram" \
  --output "$out_dir/cram.stats"
check_file_exists "$out_dir/cram.stats" "stats output"
check_equals "$(summary_number "$out_dir/cram.stats" "raw total sequences")" "8" "raw total sequences"
check_equals "$(summary_number "$out_dir/cram.stats" "bases mapped (cigar)")" "400" "bases mapped (cigar)"
log "✅ TEST 4 completed successfully"

print_test_summary "All tests"
