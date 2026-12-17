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
# samtools builds the missing .fai of the reference, but not next to the reference
check_file_not_exists "$test_data_dir/reference.fasta.fai" "reference index next to the reference"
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

# --- Fixtures for the region tests ---
# A sorted and indexed BAM. Read 1 of the 3 pairs starts at 1, 21 and 41
# (50 bp), read 2 at 101, 121 and 141, so only the read 1s overlap seq1:1-50
samtools sort -o "$test_data_dir/sorted.bam" "$test_data_dir/reads.sam"
samtools index "$test_data_dir/sorted.bam"
printf 'seq1\t0\t50\n' > "$test_data_dir/region.bed"

log "Starting TEST 5: Mark reads that do not pass the filters with --unmap"
"$meta_executable" \
  --require_flags "0x40" \
  --unmap \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/unmap.sam"
check_file_exists "$out_dir/unmap.sam" "SAM output"
# Read 2 of each pair does not have flag 0x40, so it gets the UNMAP flag (4)
check_equals "$(awk -F'\t' '{ print $1 ":" and($2, 4) }' "$out_dir/unmap.sam" | tr '\n' ' ')" \
  "pair1:0 pair1:4 pair2:0 pair2:4 pair3:0 pair3:4 " "read names and UNMAP flags"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Use the index with --use_index and --target_file"
"$meta_executable" \
  --use_index \
  --target_file "$test_data_dir/region.bed" \
  --input "$test_data_dir/sorted.bam" \
  --output "$out_dir/use_index.sam"
check_file_exists "$out_dir/use_index.sam" "SAM output"
check_equals "$(cut -f1,4 "$out_dir/use_index.sam" | tr '\t\n' ': ')" \
  "pair1:1 pair2:21 pair3:41 " "read names and positions"
# With --use_index, samtools reads the regions through the index, so a copy of
# the BAM without its index fails. Without -M, samtools would scan the file.
mkdir -p "$test_data_dir/use_index_no_index"
cp "$test_data_dir/sorted.bam" "$test_data_dir/use_index_no_index/sorted.bam"
if "$meta_executable" \
  --use_index \
  --target_file "$test_data_dir/region.bed" \
  --input "$test_data_dir/use_index_no_index/sorted.bam" \
  --output "$out_dir/use_index_no_index.sam" > "$out_dir/use_index_no_index.log" 2>&1; then
  log_error "✗ --use_index without an index did not fail"
  exit 1
fi
check_file_contains "$out_dir/use_index_no_index.log" "only works for indexed" "error message"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Get the mates outside the region with --fetch_pairs"
"$meta_executable" \
  --fetch_pairs \
  --target_file "$test_data_dir/region.bed" \
  --input "$test_data_dir/sorted.bam" \
  --output "$out_dir/fetch_pairs.sam"
check_file_exists "$out_dir/fetch_pairs.sam" "SAM output"
check_equals "$(cut -f1,4 "$out_dir/fetch_pairs.sam" | tr '\t\n' ': ')" \
  "pair1:1 pair2:21 pair3:41 pair1:101 pair2:121 pair3:141 " "read names and positions"
log "✅ TEST 7 completed successfully"

log "Starting TEST 8: Keep only the reads with a value listed in --tag_file"
# Give pair2 the read group rg2, and keep only that read group
awk '/^@/ { print; next } $1 == "pair2" { sub(/RG:Z:rg1/, "RG:Z:rg2") } { print }' \
  "$test_data_dir/reads.sam" > "$test_data_dir/two_groups.sam"
printf 'rg2\n' > "$test_data_dir/read_groups.txt"
"$meta_executable" \
  --input "$test_data_dir/two_groups.sam" \
  --tag_file "$test_data_dir/read_groups.txt" \
  --tag_file_tag RG \
  --output "$out_dir/rg2.sam"
check_file_exists "$out_dir/rg2.sam" "output"
check_equals "$(cut -f1 "$out_dir/rg2.sam" | tr '\n' ' ')" "pair2 pair2 " "read names"
log "✅ TEST 8 completed successfully"

log "Starting TEST 9: Fail when --tag_file is set without --tag_file_tag"
if "$meta_executable" \
  --input "$test_data_dir/two_groups.sam" \
  --tag_file "$test_data_dir/read_groups.txt" \
  --output "$out_dir/no_tag.sam" > "$out_dir/no_tag.log" 2>&1; then
  log_error "✗ the component did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_tag.log" "must be set together" "error message"
log "✅ TEST 9 completed successfully"

log "Starting TEST 10: Remove read 1 of each pair with a hexadecimal --excl_all_flags"
# Read 1 has both bits of 0x41 (paired and first in pair), read 2 has only 0x1
"$meta_executable" \
  --excl_all_flags "0x41" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/read2.sam"
check_file_exists "$out_dir/read2.sam" "SAM output"
check_equals "$(cut -f1,2 "$out_dir/read2.sam" | tr '\t\n' ': ')" \
  "pair1:147 pair2:147 pair3:147 " "read names and flags"
log "✅ TEST 10 completed successfully"

log "Starting TEST 11: Write a BAI index to --output_index"
"$meta_executable" \
  --input "$test_data_dir/sorted.bam" \
  --bam \
  --write_index \
  --output "$out_dir/indexed.bam" \
  --output_index "$out_dir/indexed.custom.bai"
check_file_exists "$out_dir/indexed.bam" "BAM output"
check_file_exists "$out_dir/indexed.custom.bai" "BAI index"
check_equals "$(head -c 3 "$out_dir/indexed.custom.bai")" "BAI" "BAI magic"
check_file_not_exists "$out_dir/indexed.bam.csi" "default CSI index"
check_equals "$(samtools view -c -X "$out_dir/indexed.bam" "$out_dir/indexed.custom.bai" seq1:1-50)" \
  "3" "number of reads in seq1:1-50"
log "✅ TEST 11 completed successfully"

log "Starting TEST 12: Fail when --write_index is set without --output_index"
if "$meta_executable" \
  --input "$test_data_dir/sorted.bam" \
  --bam \
  --write_index \
  --output "$out_dir/no_index.bam" > "$out_dir/no_index.log" 2>&1; then
  log_error "✗ the component did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_index.log" "write_index requires --output_index" "error message"
log "✅ TEST 12 completed successfully"

log "Starting TEST 13: Ignore --output_index without --write_index"
"$meta_executable" \
  --input "$test_data_dir/sorted.bam" \
  --bam \
  --output "$out_dir/no_write.bam" \
  --output_index "$out_dir/no_write.bai"
check_file_exists "$out_dir/no_write.bam" "BAM output"
check_file_not_exists "$out_dir/no_write.bai" "index"
check_file_not_exists "$out_dir/no_write.bam.csi" "default CSI index"
log "✅ TEST 13 completed successfully"

log "Starting TEST 14: Write the reads that do not pass the filters to --output_unselected"
"$meta_executable" \
  --excl_flags "0x80" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/selected.sam" \
  --output_unselected "$out_dir/unselected.sam"
check_file_exists "$out_dir/unselected.sam" "unselected output"
check_equals "$(cut -f1,2 "$out_dir/selected.sam" | tr '\t\n' ': ')" \
  "pair1:99 pair2:99 pair3:99 " "selected read names and flags"
check_equals "$(cut -f1,2 "$out_dir/unselected.sam" | tr '\t\n' ': ')" \
  "pair1:147 pair2:147 pair3:147 " "unselected read names and flags"
log "✅ TEST 14 completed successfully"

log "Starting TEST 15: Use an index in a different directory with --customized_index"
# Copy the BAM without its index, so samtools only finds the index with -X
mkdir -p "$test_data_dir/no_index" "$test_data_dir/index"
cp "$test_data_dir/sorted.bam" "$test_data_dir/no_index/sorted.bam"
samtools index -o "$test_data_dir/index/sorted.bai" "$test_data_dir/sorted.bam"
"$meta_executable" \
  --use_index \
  --target_file "$test_data_dir/region.bed" \
  --input "$test_data_dir/no_index/sorted.bam" \
  --customized_index "$test_data_dir/index/sorted.bai" \
  --output "$out_dir/customized_index.sam"
check_file_exists "$out_dir/customized_index.sam" "SAM output"
check_equals "$(cut -f1,4 "$out_dir/customized_index.sam" | tr '\t\n' ': ')" \
  "pair1:1 pair2:21 pair3:41 " "read names and positions"
log "✅ TEST 15 completed successfully"

log "Starting TEST 16: Keep only the reads in the regions given with --region"
# seq1:1-50 has the 3 read 1s, seq1:120-130 has read 2 of pair1 (101-150) and pair2 (121-170)
"$meta_executable" \
  --input "$test_data_dir/no_index/sorted.bam" \
  --customized_index "$test_data_dir/index/sorted.bai" \
  --region seq1:1-50 \
  --region seq1:120-130 \
  --output "$out_dir/regions.sam"
check_file_exists "$out_dir/regions.sam" "SAM output"
check_equals "$(cut -f1,4 "$out_dir/regions.sam" | tr '\t\n' ': ')" \
  "pair1:1 pair2:21 pair3:41 pair1:101 pair2:121 " "read names and positions"
log "✅ TEST 16 completed successfully"

log "Starting TEST 17: Write the numbers of passed and failed reads to --save_counts"
"$meta_executable" \
  --excl_flags "0x80" \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/counted.sam" \
  --save_counts "$out_dir/counts.json"
check_file_exists "$out_dir/counts.json" "counts output"
check_file_contains "$out_dir/counts.json" '"records_filter_accepted" : 3' "counts output"
check_file_contains "$out_dir/counts.json" '"records_filter_rejected" : 3' "counts output"
log "✅ TEST 17 completed successfully"

log "Starting TEST 18: Subsample the reads with --subsample_seed"
# With a fraction of 0.5, seed 2 keeps only pair1 and the default seed (auto)
# keeps pair2 and pair3
"$meta_executable" \
  --subsample 0.5 \
  --subsample_seed 2 \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/subsample_seed.sam"
check_file_exists "$out_dir/subsample_seed.sam" "SAM output"
check_equals "$(cut -f1 "$out_dir/subsample_seed.sam" | uniq | tr '\n' ' ')" "pair1 " "read names with seed 2"
"$meta_executable" \
  --subsample 0.5 \
  --subsample_seed auto \
  --input "$test_data_dir/reads.sam" \
  --output "$out_dir/subsample_auto.sam"
check_file_exists "$out_dir/subsample_auto.sam" "SAM output"
check_equals "$(cut -f1 "$out_dir/subsample_auto.sam" | uniq | tr '\n' ' ')" "pair2 pair3 " "read names with seed auto"
log "✅ TEST 18 completed successfully"

print_test_summary "All tests"
