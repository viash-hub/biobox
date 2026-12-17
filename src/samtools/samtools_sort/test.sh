#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# --- Shared fixtures ---
# An unsorted BAM: read 1 and read 2 of each pair are next to each other
create_test_fasta "$test_data_dir/reference.fasta" 1 1000
create_test_paired_sam "$test_data_dir/reads.sam" seq1 1000 3
samtools view -b -o "$test_data_dir/reads.bam" "$test_data_dir/reads.sam"
expected_positions="1 21 41 101 121 141"

# Print the positions of the reads of a SAM/BAM/CRAM file on one line
read_positions() {
  samtools view "$@" | cut -f4 | tr '\n' ' ' | sed 's/ $//'
}

log "Starting TEST 1: Sort a BAM file by coordinate"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/sorted.bam"
check_file_exists "$out_dir/sorted.bam" "sorted BAM"
check_equals "$(read_positions "$out_dir/sorted.bam")" "$expected_positions" "read positions"
check_file_contains <(samtools view -H "$out_dir/sorted.bam") "SO:coordinate" "BAM header"
# Without --compression, samtools compresses the output: the BAM file is
# smaller than its decompressed content (with level 0 it is larger)
bam_size=$(wc -c < "$out_dir/sorted.bam")
content_size=$(gzip -dc "$out_dir/sorted.bam" | wc -c)
if [[ "$bam_size" -ge "$content_size" ]]; then
  log_error "✗ sorted BAM is not compressed: $bam_size bytes for $content_size bytes of content"
  exit 1
fi
log "✓ sorted BAM is compressed: $bam_size bytes for $content_size bytes of content"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Sort a BAM file by read name (ASCII)"
create_test_paired_sam "$test_data_dir/ten_pairs.sam" seq1 1000 10
"$meta_executable" \
  --input "$test_data_dir/ten_pairs.sam" \
  --ascii_sort \
  --output "$out_dir/ascii_sorted.bam"
check_file_exists "$out_dir/ascii_sorted.bam" "sorted BAM"
check_equals "$(samtools view "$out_dir/ascii_sorted.bam" | cut -f1 | tr '\n' ' ')" \
  "$(for i in 1 10 2 3 4 5 6 7 8 9; do printf 'pair%d pair%d ' "$i" "$i"; done)" "read names"
check_file_contains <(samtools view -H "$out_dir/ascii_sorted.bam") "SO:queryname" "BAM header"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Sort a BAM file with --compression 0"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --compression 0 \
  --output "$out_dir/compressed_sorted.bam"
check_file_exists "$out_dir/compressed_sorted.bam" "sorted BAM"
check_equals "$(samtools view "$out_dir/compressed_sorted.bam")" \
  "$(samtools view "$out_dir/sorted.bam")" "reads compared with TEST 1"
# With level 0, the BAM file is larger than its decompressed content
bam_size=$(wc -c < "$out_dir/compressed_sorted.bam")
content_size=$(gzip -dc "$out_dir/compressed_sorted.bam" | wc -c)
if [[ "$bam_size" -le "$content_size" ]]; then
  log_error "✗ sorted BAM is compressed: $bam_size bytes for $content_size bytes of content"
  exit 1
fi
log "✓ sorted BAM is not compressed: $bam_size bytes for $content_size bytes of content"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Sort a BAM file with CPU and memory settings"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/resources_sorted.bam" \
  ---cpus 2 \
  ---memory 1GB
check_file_exists "$out_dir/resources_sorted.bam" "sorted BAM"
check_file_contains <(samtools view -H "$out_dir/resources_sorted.bam") \
  '^@PG.*samtools sort.* -@ 2 -m [0-9][0-9]*M' "samtools sort @PG line"
check_equals "$(samtools view "$out_dir/resources_sorted.bam")" \
  "$(samtools view "$out_dir/sorted.bam")" "reads compared with TEST 1"
log "✅ TEST 4 completed successfully"

log "Starting TEST 5: Sort a BAM file to CRAM with --reference"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/sorted.cram" \
  --output_fmt CRAM \
  --reference "$test_data_dir/reference.fasta"
check_file_exists "$out_dir/sorted.cram" "sorted CRAM"
# samtools builds the missing .fai of the reference, but not next to the reference
check_file_not_exists "$test_data_dir/reference.fasta.fai" "reference index next to the reference"
check_equals "$(head -c 4 "$out_dir/sorted.cram")" "CRAM" "CRAM magic"
check_equals "$(read_positions -T "$test_data_dir/reference.fasta" "$out_dir/sorted.cram")" \
  "$expected_positions" "read positions"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Write a BAI index to --output_index"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --write_index \
  --output "$out_dir/indexed.bam" \
  --output_index "$out_dir/indexed.custom.bai"
check_file_exists "$out_dir/indexed.bam" "BAM output"
check_file_exists "$out_dir/indexed.custom.bai" "BAI index"
check_equals "$(head -c 3 "$out_dir/indexed.custom.bai")" "BAI" "BAI magic"
check_file_not_exists "$out_dir/indexed.bam.csi" "default CSI index"
check_equals "$(samtools view -c -X "$out_dir/indexed.bam" "$out_dir/indexed.custom.bai" seq1:1-50)" \
  "3" "number of reads in seq1:1-50"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Fail when --write_index is set without --output_index"
if "$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --write_index \
  --output "$out_dir/no_index.bam" > "$out_dir/no_index.log" 2>&1; then
  log_error "✗ the component did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_index.log" "write_index requires --output_index" "error message"
log "✅ TEST 7 completed successfully"

log "Starting TEST 8: Ignore --output_index without --write_index"
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/no_write.bam" \
  --output_index "$out_dir/no_write.bai"
check_file_exists "$out_dir/no_write.bam" "BAM output"
check_file_not_exists "$out_dir/no_write.bai" "index"
check_file_not_exists "$out_dir/no_write.bam.csi" "default CSI index"
log "✅ TEST 8 completed successfully"

log "Starting TEST 9: Sort a BAM file from and to paths with a space"
mkdir -p "$test_data_dir/with space" "$out_dir/with space"
cp "$test_data_dir/reads.bam" "$test_data_dir/with space/reads.bam"
"$meta_executable" \
  --input "$test_data_dir/with space/reads.bam" \
  --output "$out_dir/with space/sorted.bam"
check_file_exists "$out_dir/with space/sorted.bam" "sorted BAM"
check_equals "$(read_positions "$out_dir/with space/sorted.bam")" "$expected_positions" \
  "read positions"
log "✅ TEST 9 completed successfully"

print_test_summary "All tests"
