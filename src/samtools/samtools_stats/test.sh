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
# samtools builds the missing .fai of the reference, but not next to the reference
check_file_not_exists "$test_data_dir/reference/reference.fasta.fai" "reference index next to the reference"
check_equals "$(summary_number "$out_dir/cram.stats" "raw total sequences")" "8" "raw total sequences"
check_equals "$(summary_number "$out_dir/cram.stats" "bases mapped (cigar)")" "400" "bases mapped (cigar)"
log "✅ TEST 4 completed successfully"

# --- Fixtures for the split tests ---
# Give pair2 the read group rg2: rg1 has 6 reads, rg2 has 2 reads
awk '/^@/ { print; next } $1 == "pair2" { sub(/RG:Z:rg1/, "RG:Z:rg2") } { print }' \
  "$test_data_dir/reads.sam" > "$test_data_dir/two_groups.sam"

log "Starting TEST 5: Write statistics for each read group to --split_output"
"$meta_executable" \
  --split RG \
  --input "$test_data_dir/two_groups.sam" \
  --output "$out_dir/split.stats" \
  --split_output "$out_dir/split"
check_file_exists "$out_dir/split.stats" "stats output"
check_equals "$(summary_number "$out_dir/split.stats" "raw total sequences")" "8" "raw total sequences"
check_equals "$(ls "$out_dir/split" | tr '\n' ' ')" \
  "two_groups.sam_rg1.bamstat two_groups.sam_rg2.bamstat " "split files"
check_equals "$(summary_number "$out_dir/split/two_groups.sam_rg1.bamstat" "raw total sequences")" \
  "6" "raw total sequences of rg1"
check_equals "$(summary_number "$out_dir/split/two_groups.sam_rg2.bamstat" "raw total sequences")" \
  "2" "raw total sequences of rg2"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Set the names of the split files with --split_prefix"
"$meta_executable" \
  --split RG \
  --split_prefix sample \
  --input "$test_data_dir/two_groups.sam" \
  --output "$out_dir/prefix.stats" \
  --split_output "$out_dir/prefix"
check_equals "$(ls "$out_dir/prefix" | tr '\n' ' ')" \
  "sample_rg1.bamstat sample_rg2.bamstat " "split files"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Check the combinations of --split, --split_output and --split_prefix"
if "$meta_executable" \
  --split RG \
  --input "$test_data_dir/two_groups.sam" \
  --output "$out_dir/no_split_output.stats" > "$out_dir/no_split_output.log" 2>&1; then
  log_error "✗ --split without --split_output did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_split_output.log" "split requires --split_output" "error message"
if "$meta_executable" \
  --split_prefix sample \
  --input "$test_data_dir/two_groups.sam" \
  --output "$out_dir/no_split.stats" > "$out_dir/no_split.log" 2>&1; then
  log_error "✗ --split_prefix without --split did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_split.log" "split_prefix is only used with --split" "error message"
"$meta_executable" \
  --input "$test_data_dir/two_groups.sam" \
  --output "$out_dir/split_output_only.stats" \
  --split_output "$out_dir/split_output_only"
check_file_exists "$out_dir/split_output_only.stats" "stats output"
check_dir_not_exists "$out_dir/split_output_only" "split output directory"
log "✅ TEST 7 completed successfully"

log "Starting TEST 8: Accept an index in a different directory with --customized_index"
# samtools stats uses the index only for regions, so the statistics do not change
mkdir -p "$test_data_dir/index"
samtools index -o "$test_data_dir/index/reads.bai" "$test_data_dir/reads.bam"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --customized_index "$test_data_dir/index/reads.bai" \
  --output "$out_dir/customized_index.stats"
check_file_exists "$out_dir/customized_index.stats" "stats output"
check_equals "$(summary_number "$out_dir/customized_index.stats" "raw total sequences")" "8" "raw total sequences"
log "✅ TEST 8 completed successfully"

log "Starting TEST 9: Statistics of the regions given with --region"
# Copy the BAM without its index, so samtools only finds the index of TEST 8 with -X.
# seq1:1-10 has read 1 of pair1 and dup1, seq1:91-100 has read 2 of pair2 and pair3
mkdir -p "$test_data_dir/no_index"
cp "$test_data_dir/reads.bam" "$test_data_dir/no_index/reads.bam"
"$meta_executable" \
  --input "$test_data_dir/no_index/reads.bam" \
  --customized_index "$test_data_dir/index/reads.bai" \
  --region seq1:1-10 \
  --region seq1:91-100 \
  --output "$out_dir/regions.stats"
check_file_exists "$out_dir/regions.stats" "stats output"
check_equals "$(summary_number "$out_dir/regions.stats" "raw total sequences")" "4" "raw total sequences"
log "✅ TEST 9 completed successfully"

log "Starting TEST 10: Statistics of the reference with --ref_stats"
create_test_fasta "$test_data_dir/ref_stats.fasta" 1 1000
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --ref_seq "$test_data_dir/ref_stats.fasta" \
  --ref_stats \
  --output "$out_dir/ref_stats.stats"
check_file_exists "$out_dir/ref_stats.stats" "stats output"
check_file_not_exists "$test_data_dir/ref_stats.fasta.fai" "reference index next to the reference"
# Name, length, GC content and number of unknown bases of seq1
check_equals "$(awk -F'\t' '$1 == "RFS" && $2 == "seq1"' "$out_dir/ref_stats.stats")" \
  "$(printf 'RFS\tseq1\t1000\t0.50\t0')" "reference statistics"
log "✅ TEST 10 completed successfully"

print_test_summary "All tests"
