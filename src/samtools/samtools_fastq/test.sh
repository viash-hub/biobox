#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# FASTQ records start with "@", FASTA records with ">"
ext="fq"
header="@"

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
  ---cpus 2 \
  --input "$test_data_dir/reads.bam" \
  --output "$out_dir/reads.$ext"
check_file_exists "$out_dir/reads.$ext" "output"
check_equals "$(cat "$out_dir/reads.$ext")" "$(expected_fastx_records fastq 3 12 yes)" "output"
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
check_equals "$(cat "$out_dir/reads.1.$ext")" "$(expected_fastx_records fastq 3 1 no)" "read 1 output"
check_equals "$(cat "$out_dir/reads.2.$ext")" "$(expected_fastx_records fastq 3 2 no)" "read 2 output"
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

log "Starting TEST 5: Keep only the reads with a value listed in --tag_file"
# Give pair2 the read group rg2, and keep only that read group
awk '/^@/ { print; next } $1 == "pair2" { sub(/RG:Z:rg1/, "RG:Z:rg2") } { print }' \
  "$test_data_dir/reads.sam" > "$test_data_dir/two_groups.sam"
printf 'rg2\n' > "$test_data_dir/read_groups.txt"
"$meta_executable" \
  --input "$test_data_dir/two_groups.sam" \
  --tag_file "$test_data_dir/read_groups.txt" \
  --tag_file_tag RG \
  --output "$out_dir/rg2.$ext"
check_file_exists "$out_dir/rg2.$ext" "output"
check_equals "$(read_names "$out_dir/rg2.$ext")" "pair2/1 pair2/2 " "read names"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Fail when --tag_file is set without --tag_file_tag"
if "$meta_executable" \
  --input "$test_data_dir/two_groups.sam" \
  --tag_file "$test_data_dir/read_groups.txt" \
  --output "$out_dir/no_tag.$ext" > "$out_dir/no_tag.log" 2>&1; then
  log_error "✗ the component did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_tag.log" "must be set together" "error message"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Keep only read 1 of each pair with a hexadecimal --require_flags"
"$meta_executable" \
  --input "$test_data_dir/reads.sam" \
  --require_flags "0x40" \
  --output "$out_dir/filter_read1.$ext"
check_file_exists "$out_dir/filter_read1.$ext" "output"
check_equals "$(read_names "$out_dir/filter_read1.$ext")" "pair1/1 pair2/1 pair3/1 " "read names"
log "✅ TEST 7 completed successfully"

log "Starting TEST 8: Remove read 1 of each pair with a hexadecimal --excl_all_flags"
# Read 1 has both bits of 0x41 (paired and first in pair), read 2 has only 0x1
"$meta_executable" \
  --input "$test_data_dir/reads.sam" \
  --excl_all_flags "0x41" \
  --output "$out_dir/excl_read1.$ext"
check_file_exists "$out_dir/excl_read1.$ext" "output"
check_equals "$(read_names "$out_dir/excl_read1.$ext")" "pair1/2 pair2/2 pair3/2 " "read names"
log "✅ TEST 8 completed successfully"

log "Starting TEST 9: Write the read without a mate to --singleton and an unpaired read to --output"
# Remove read 2 of pair3, so read 1 of pair3 has no mate, and add an unpaired
# read (flag 0), which is neither READ1 nor READ2
{
  awk '!($1 == "pair3" && $2 == 147)' "$test_data_dir/reads.sam"
  printf 'unpaired1\t0\tseq1\t500\t60\t4M\t*\t0\t0\tACGT\tIIII\n'
} > "$test_data_dir/singleton.sam"
"$meta_executable" \
  --input "$test_data_dir/singleton.sam" \
  --read1 "$out_dir/paired.1.$ext" \
  --read2 "$out_dir/paired.2.$ext" \
  --singleton "$out_dir/singleton.$ext" \
  --output "$out_dir/paired.other.$ext"
check_file_exists "$out_dir/singleton.$ext" "singleton output"
check_equals "$(read_names "$out_dir/singleton.$ext")" "pair3 " "singleton read names"
check_equals "$(read_names "$out_dir/paired.1.$ext")" "pair1 pair2 " "read 1 names"
check_equals "$(read_names "$out_dir/paired.other.$ext")" "unpaired1 " "other read names"
log "✅ TEST 9 completed successfully"

log "Starting TEST 10: Write the index reads to --index1 and --index2"
# Add the barcode tag BC:Z:ACGTTGCA, which has index 1 ACGT and index 2 TGCA
awk '/^@/ { print; next } { print $0 "\tBC:Z:ACGTTGCA" }' \
  "$test_data_dir/reads.sam" > "$test_data_dir/barcodes.sam"
"$meta_executable" \
  --input "$test_data_dir/barcodes.sam" \
  --index_format i4i4 \
  --index1 "$out_dir/index.1.$ext" \
  --index2 "$out_dir/index.2.$ext" \
  --output "$out_dir/barcodes.$ext"
check_file_exists "$out_dir/index.1.$ext" "index 1 output"
check_file_exists "$out_dir/index.2.$ext" "index 2 output"
check_equals "$(sed -n 2p "$out_dir/index.1.$ext")" "ACGT" "first index 1 sequence"
check_equals "$(sed -n 2p "$out_dir/index.2.$ext")" "TGCA" "first index 2 sequence"
log "✅ TEST 10 completed successfully"

# --- Fixtures for the UMI and soft-clip tests ---
# r1 has the UMI AACC and 2 soft-clipped bases (GG), r2 is unmapped
printf '@SQ\tSN:seq1\tLN:1000\n' > "$test_data_dir/clipped.sam"
printf 'r1\t0\tseq1\t10\t60\t2S6M\t*\t0\t0\tGGACGTAC\tABCDEFGH\tRX:Z:AACC\n' >> "$test_data_dir/clipped.sam"
printf 'r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n' >> "$test_data_dir/clipped.sam"

log "Starting TEST 11: Add the UMI to the read names with --umi"
"$meta_executable" \
  --input "$test_data_dir/clipped.sam" \
  --umi \
  --output "$out_dir/umi.$ext"
check_file_exists "$out_dir/umi.$ext" "output"
check_equals "$(read_names "$out_dir/umi.$ext")" "r1:AACC r2 " "read names"
log "✅ TEST 11 completed successfully"

log "Starting TEST 12: Remove the soft-clipped bases with --no_sc"
"$meta_executable" \
  --input "$test_data_dir/clipped.sam" \
  --no_sc \
  --output "$out_dir/no_sc.$ext"
check_file_exists "$out_dir/no_sc.$ext" "output"
check_equals "$(sed -n 2p "$out_dir/no_sc.$ext")" "ACGTAC" "sequence of r1"
log "✅ TEST 12 completed successfully"

log "Starting TEST 13: Set the quality of the index reads with --default_quality"
# The reads of TEST 10 have a BC tag but no QT tag, so the index reads have no quality values
"$meta_executable" \
  --input "$test_data_dir/barcodes.sam" \
  --index_format i4i4 \
  --default_quality 30 \
  --index1 "$out_dir/quality_index.1.$ext" \
  --output "$out_dir/quality_barcodes.$ext"
check_file_exists "$out_dir/quality_index.1.$ext" "index 1 output"
# Quality 30 is "?" (30 + 33), the default quality 1 is '"'
check_equals "$(sed -n 4p "$out_dir/quality_index.1.$ext")" "????" "first index 1 quality"
check_equals "$(sed -n 4p "$out_dir/index.1.$ext")" '""""' "first index 1 quality of TEST 10"
log "✅ TEST 13 completed successfully"

log "Starting TEST 14: Convert a CRAM file with --reference"
create_test_fasta "$test_data_dir/cram_reference.fasta" 1 1000
samtools view -C -T "$test_data_dir/cram_reference.fasta" -o "$test_data_dir/reads.cram" "$test_data_dir/reads.sam"
# Move the reference, so that samtools cannot find it from the CRAM header
mkdir -p "$test_data_dir/reference"
mv "$test_data_dir/cram_reference.fasta" "$test_data_dir/reference/reference.fasta"
rm -f "$test_data_dir/cram_reference.fasta.fai"
"$meta_executable" \
  --input "$test_data_dir/reads.cram" \
  --reference "$test_data_dir/reference/reference.fasta" \
  --output "$out_dir/from_cram.$ext"
check_file_exists "$out_dir/from_cram.$ext" "output"
# samtools builds the missing .fai of the reference, but not next to the reference
check_file_not_exists "$test_data_dir/reference/reference.fasta.fai" "reference index next to the reference"
check_equals "$(cat "$out_dir/from_cram.$ext")" "$(cat "$out_dir/reads.$ext")" "output compared with TEST 1"
log "✅ TEST 14 completed successfully"

log "Starting TEST 15: Do not pass the optional outputs set to force_null"
# The executable runner passes the default "force_null", with the Docker engine
# as a path in the Docker mount
"$meta_executable" \
  --input "$test_data_dir/reads.bam" \
  --read1 force_null \
  --read2 "$out_dir/force_null" \
  --output_reads force_null \
  --output_reads_both "$out_dir/force_null" \
  --singleton force_null \
  --index1 "$out_dir/force_null" \
  --index2 force_null \
  --output "$out_dir/force_null_output.$ext"
check_equals "$(cat "$out_dir/force_null_output.$ext")" "$(cat "$out_dir/reads.$ext")" \
  "output compared with TEST 1"
check_file_not_exists "force_null" "force_null file in the working directory"
check_file_not_exists "$out_dir/force_null" "force_null file in the output directory"
log "✅ TEST 15 completed successfully"

log "Starting TEST 16: Write paired and other reads with --output_reads and --output_reads_both"
"$meta_executable" \
  --input "$test_data_dir/singleton.sam" \
  --output_reads "$out_dir/both_reads.$ext" \
  --output_reads_both "$out_dir/other_reads.$ext" \
  --output "$out_dir/remaining.$ext"
check_equals "$(read_names "$out_dir/both_reads.$ext")" "pair1 pair1 pair2 pair2 pair3 " \
  "read names in --output_reads"
check_equals "$(read_names "$out_dir/other_reads.$ext")" "unpaired1 " "read names in --output_reads_both"
check_file_empty "$out_dir/remaining.$ext" "output"
log "✅ TEST 16 completed successfully"

print_test_summary "All tests"
