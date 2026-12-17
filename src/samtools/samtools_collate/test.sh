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
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/collated.bam"
check_collated "$out_dir/collated.bam"
check_file_contains <(samtools view -H "$out_dir/collated.bam") \
  '^@PG.*samtools collate.* -@ 2' "samtools collate @PG line"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Collate with --fast, which keeps only primary alignments"
# Add a secondary alignment (flag 355) of read 1 of pair1
awk -v OFS='\t' '/^@/ { print; next } { print } $1 == "pair1" && $2 == 99 { $2 = 355; print }' \
  "$test_data_dir/reads.sam" > "$test_data_dir/secondary.sam"
samtools sort -o "$test_data_dir/secondary.bam" "$test_data_dir/secondary.sam"
"$meta_executable" \
  --fast \
  --input "$test_data_dir/secondary.bam" \
  --output "$out_dir/fast_collated.bam"
check_collated "$out_dir/fast_collated.bam"
check_equals "$(samtools view -c -f 0x100 "$out_dir/fast_collated.bam")" "0" "number of secondary alignments"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Collate with --compression 0"
"$meta_executable" \
  --compression 0 \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/comp_collated.bam"
check_collated "$out_dir/comp_collated.bam"
# With level 0, the BAM file is larger than its decompressed content
bam_size=$(wc -c < "$out_dir/comp_collated.bam")
content_size=$(gzip -dc "$out_dir/comp_collated.bam" | wc -c)
if [[ "$bam_size" -le "$content_size" ]]; then
  log_error "✗ collated BAM is compressed: $bam_size bytes for $content_size bytes of content"
  exit 1
fi
log "✓ collated BAM is not compressed: $bam_size bytes for $content_size bytes of content"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Collate without a @PG line with --no_pg"
"$meta_executable" \
  --no_pg \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/no_pg_collated.bam"
check_collated "$out_dir/no_pg_collated.bam"
check_file_not_contains <(samtools view -H "$out_dir/no_pg_collated.bam") \
  "^@PG.*samtools collate" "BAM header"
log "✅ TEST 4 completed successfully"

log "Starting TEST 5: Collate to SAM with --output_fmt"
"$meta_executable" \
  --output_fmt SAM \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/collated.sam"
check_collated "$out_dir/collated.sam"
check_equals "$(head -c 3 "$out_dir/collated.sam")" "@HD" "start of the SAM file"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Collate to CRAM with --reference"
create_test_fasta "$test_data_dir/reference.fasta" 1 1000
"$meta_executable" \
  --output_fmt CRAM \
  --reference "$test_data_dir/reference.fasta" \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/collated.cram"
check_file_exists "$out_dir/collated.cram" "collated CRAM"
# samtools builds the missing .fai of the reference, but not next to the reference
check_file_not_exists "$test_data_dir/reference.fasta.fai" "reference index next to the reference"
check_equals "$(head -c 4 "$out_dir/collated.cram")" "CRAM" "CRAM magic"
check_equals "$(samtools view -c -T "$test_data_dir/reference.fasta" "$out_dir/collated.cram")" "8" \
  "number of reads in the CRAM file"
log "✅ TEST 6 completed successfully"

print_test_summary "All tests"
