#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

# Run the component with the given arguments, check that it fails and that the
# log contains the error message
expect_failure() {
  local name="$1"
  local message="$2"
  shift 2
  if "$meta_executable" "$@" > "$out_dir/$name.log" 2>&1; then
    log_error "✗ the component did not fail: $name"
    exit 1
  fi
  check_file_contains "$out_dir/$name.log" "$message" "error message"
}

# --- Shared fixtures ---
# Two 100 bp sequences on one line each, so the index columns are known:
# name, length, offset, bases per line, bytes per line
create_test_fasta "$test_data_dir/reference.fasta" 2 100
expected_fai=$(printf 'seq1\t100\t6\t100\t101\nseq2\t100\t113\t100\t101')

log "Starting TEST 1: Index a FASTA file"
"$meta_executable" \
  ---cpus 2 \
  --input "$test_data_dir/reference.fasta" \
  --output "$out_dir/reference.fasta.fai"
check_file_exists "$out_dir/reference.fasta.fai" "FASTA index"
check_equals "$(cat "$out_dir/reference.fasta.fai")" "$expected_fai" "FASTA index"
log "✅ TEST 1 completed successfully"

log "Starting TEST 2: Index a bgzip-compressed FASTA file with --output_gzi"
bgzip -c "$test_data_dir/reference.fasta" > "$test_data_dir/reference.fasta.gz"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta.gz" \
  --output "$out_dir/reference.fasta.gz.fai" \
  --output_gzi "$out_dir/reference.fasta.gz.gzi"
check_file_exists "$out_dir/reference.fasta.gz.fai" "FASTA index"
check_equals "$(cat "$out_dir/reference.fasta.gz.fai")" "$expected_fai" "FASTA index"
check_file_exists "$out_dir/reference.fasta.gz.gzi" "compressed file index"
check_file_not_exists "$test_data_dir/reference.fasta.gz.gzi" "compressed file index next to the input"
log "✅ TEST 2 completed successfully"

log "Starting TEST 3: Index a FASTQ file"
create_test_fastq "$test_data_dir/reads.fastq" 3 35
"$meta_executable" \
  --input "$test_data_dir/reads.fastq" \
  --output "$out_dir/reads.fastq.fai"
check_file_exists "$out_dir/reads.fastq.fai" "FASTQ index"
check_equals "$(cut -f1,2 "$out_dir/reads.fastq.fai" | tr '\t\n' ': ')" \
  "read1:35 read2:35 read3:35 " "FASTQ index names and lengths"
check_equals "$(awk -F'\t' '{print NF}' "$out_dir/reads.fastq.fai" | uniq)" "6" \
  "FASTQ index number of columns"
log "✅ TEST 3 completed successfully"

log "Starting TEST 4: Extract regions with --region_file, --continue and --length"
printf 'seq1:1-20\nmissing:1-5\nseq2:5-14\n' > "$test_data_dir/regions.txt"
cp "$test_data_dir/reference.fasta" "$test_data_dir/regions_reference.fasta"
"$meta_executable" \
  --input "$test_data_dir/regions_reference.fasta" \
  --output "$out_dir/regions.fasta" \
  --length 10 \
  --continue \
  --region_file "$test_data_dir/regions.txt"
check_file_exists "$out_dir/regions.fasta" "extracted regions"
# Without --input_fai, samtools builds the index in a temporary directory
check_file_not_exists "$test_data_dir/regions_reference.fasta.fai" "FASTA index next to the input"
# With --continue, samtools writes the header of a missing region with no sequence
expected_regions=$(printf '>seq1:1-20\n%s\n%s\n>missing:1-5\n>seq2:5-14\n%s' \
  "$(atcg_sequence 1 10)" "$(atcg_sequence 11 10)" "$(atcg_sequence 5 10)")
check_equals "$(cat "$out_dir/regions.fasta")" "$expected_regions" "extracted regions"
log "✅ TEST 4 completed successfully"

log "Starting TEST 5: Extract a region with --reverse_complement"
printf 'seq1:1-8\n' > "$test_data_dir/rc_region.txt"
cp "$test_data_dir/reference.fasta" "$test_data_dir/rc_reference.fasta"
"$meta_executable" \
  --input "$test_data_dir/rc_reference.fasta" \
  --output "$out_dir/rc.fasta" \
  --region_file "$test_data_dir/rc_region.txt" \
  --reverse_complement
check_file_exists "$out_dir/rc.fasta" "extracted region"
# The reverse complement of ATCGATCG is CGATCGAT
check_equals "$(cat "$out_dir/rc.fasta")" "$(printf '>seq1:1-8/rc\nCGATCGAT')" "extracted region"
log "✅ TEST 5 completed successfully"

log "Starting TEST 6: Fail for a bgzip-compressed input without --output_gzi"
expect_failure no_gzi "output_gzi must be set" \
  --input "$test_data_dir/reference.fasta.gz" \
  --output "$out_dir/no_gzi.fai"
check_file_not_exists "$test_data_dir/reference.fasta.gz.gzi" "compressed file index next to the input"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Extract the regions given with --region, with an index in another directory"
cp "$test_data_dir/reference.fasta" "$test_data_dir/cli_reference.fasta"
# Rename seq2 to "renamed" in the index, so the region renamed:5-8 works only if
# samtools uses --input_fai
mkdir -p "$test_data_dir/index"
sed 's/^seq2/renamed/' "$out_dir/reference.fasta.fai" > "$test_data_dir/index/renamed.fai"
"$meta_executable" \
  --input "$test_data_dir/cli_reference.fasta" \
  --input_fai "$test_data_dir/index/renamed.fai" \
  --region seq1:1-8 \
  --region renamed:5-8 \
  --output "$out_dir/cli_regions.fasta"
check_file_exists "$out_dir/cli_regions.fasta" "extracted regions"
check_equals "$(cat "$out_dir/cli_regions.fasta")" \
  "$(printf '>seq1:1-8\n%s\n>renamed:5-8\n%s' "$(atcg_sequence 1 8)" "$(atcg_sequence 5 4)")" "extracted regions"
check_file_not_exists "$test_data_dir/cli_reference.fasta.fai" "FASTA index next to the input"
log "✅ TEST 7 completed successfully"

log "Starting TEST 8: Extract a region of a bgzip-compressed FASTA file with --input_fai and --input_gzi"
mkdir -p "$test_data_dir/gz"
cp "$test_data_dir/reference.fasta.gz" "$test_data_dir/gz/reference.fasta.gz"
"$meta_executable" \
  --input "$test_data_dir/gz/reference.fasta.gz" \
  --input_fai "$out_dir/reference.fasta.gz.fai" \
  --input_gzi "$out_dir/reference.fasta.gz.gzi" \
  --region seq2:5-8 \
  --output "$out_dir/gz_region.fasta"
check_equals "$(cat "$out_dir/gz_region.fasta")" "$(printf '>seq2:5-8\n%s' "$(atcg_sequence 5 4)")" "extracted region"
check_file_not_exists "$test_data_dir/gz/reference.fasta.gz.fai" "FASTA index next to the input"
check_file_not_exists "$test_data_dir/gz/reference.fasta.gz.gzi" "compressed file index next to the input"
log "✅ TEST 8 completed successfully"

log "Starting TEST 9: Extract a region of a bgzip-compressed FASTA file without an index"
"$meta_executable" \
  --input "$test_data_dir/gz/reference.fasta.gz" \
  --region seq2:5-8 \
  --output "$out_dir/gz_region_no_index.fasta"
check_equals "$(cat "$out_dir/gz_region_no_index.fasta")" "$(cat "$out_dir/gz_region.fasta")" \
  "extracted region compared with TEST 8"
check_file_not_exists "$test_data_dir/gz/reference.fasta.gz.fai" "FASTA index next to the input"
check_file_not_exists "$test_data_dir/gz/reference.fasta.gz.gzi" "compressed file index next to the input"
log "✅ TEST 9 completed successfully"

log "Starting TEST 10: Index the extracted regions with --write_index and --output_index"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --region seq2:5-8 \
  --write_index \
  --output "$out_dir/indexed_regions.fasta" \
  --output_index "$out_dir/indexed_regions.custom.fai"
check_file_exists "$out_dir/indexed_regions.custom.fai" "index of the extracted regions"
check_equals "$(cut -f1,2 "$out_dir/indexed_regions.custom.fai" | tr '\t\n' ': ')" \
  "seq1:1-8:8 seq2:5-8:4 " "index names and lengths"
check_file_not_exists "$out_dir/indexed_regions.fasta.fai" "default index of the output"
log "✅ TEST 10 completed successfully"

log "Starting TEST 11: Write bgzip-compressed regions with --write_index, --output_index and --output_gzi"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --write_index \
  --output "$out_dir/indexed_regions.fasta.gz" \
  --output_index "$out_dir/indexed_regions.gz.custom.fai" \
  --output_gzi "$out_dir/indexed_regions.gz.custom.gzi"
check_equals "$(htsfile "$out_dir/indexed_regions.fasta.gz" | cut -f2-)" \
  "FASTA BGZF-compressed sequence data" "file format"
check_file_exists "$out_dir/indexed_regions.gz.custom.fai" "index of the extracted regions"
check_file_exists "$out_dir/indexed_regions.gz.custom.gzi" "compressed file index of the extracted regions"
check_file_not_exists "$out_dir/indexed_regions.fasta.gz.gzi" "default compressed file index of the output"
log "✅ TEST 11 completed successfully"

log "Starting TEST 12: Fail for arguments that do not match the mode"
expect_failure index_mode_input_fai "only used with --region or --region_file" \
  --input "$test_data_dir/reference.fasta" \
  --input_fai "$out_dir/reference.fasta.fai" \
  --output "$out_dir/index_mode_input_fai.fai"
expect_failure index_mode_write_index "only used with --region or --region_file" \
  --input "$test_data_dir/reference.fasta" \
  --write_index \
  --output "$out_dir/index_mode_write_index.fai" \
  --output_index "$out_dir/index_mode_write_index.custom.fai"
expect_failure no_output_index "write_index requires --output_index" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --write_index \
  --output "$out_dir/no_output_index.fasta"
expect_failure gz_no_output_gzi "output_gzi must be set" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --write_index \
  --output "$out_dir/gz_no_output_gzi.fasta.gz" \
  --output_index "$out_dir/gz_no_output_gzi.fai"
expect_failure input_gzi_only "input_gzi requires --input_fai" \
  --input "$test_data_dir/gz/reference.fasta.gz" \
  --input_gzi "$out_dir/reference.fasta.gz.gzi" \
  --region seq2:5-8 \
  --output "$out_dir/input_gzi_only.fasta"
log "✅ TEST 12 completed successfully"

log "Starting TEST 13: Ignore output arguments without their flag"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta" \
  --output "$out_dir/ignored.fasta.fai" \
  --output_gzi "$out_dir/ignored_index_mode.gzi" \
  --output_index "$out_dir/ignored_index_mode.fai"
check_equals "$(cat "$out_dir/ignored.fasta.fai")" "$expected_fai" "FASTA index"
check_file_not_exists "$out_dir/ignored_index_mode.gzi" "compressed file index"
check_file_not_exists "$out_dir/ignored_index_mode.fai" "index of the output"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --output "$out_dir/ignored_regions.fasta" \
  --output_gzi "$out_dir/ignored_extract_mode.gzi" \
  --output_index "$out_dir/ignored_extract_mode.fai"
check_file_exists "$out_dir/ignored_regions.fasta" "extracted region"
check_file_not_exists "$out_dir/ignored_extract_mode.gzi" "compressed file index"
check_file_not_exists "$out_dir/ignored_extract_mode.fai" "index of the output"
check_file_not_exists "$out_dir/ignored_regions.fasta.fai" "default index of the output"
log "✅ TEST 13 completed successfully"

log "Starting TEST 14: Write bgzip-compressed regions to a .bgz output with --write_index"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta" \
  --region seq1:1-8 \
  --write_index \
  --output "$out_dir/indexed_regions.fasta.bgz" \
  --output_index "$out_dir/indexed_regions.bgz.custom.fai" \
  --output_gzi "$out_dir/indexed_regions.bgz.custom.gzi"
check_equals "$(htsfile "$out_dir/indexed_regions.fasta.bgz" | cut -f2-)" \
  "FASTA BGZF-compressed sequence data" "file format"
check_file_exists "$out_dir/indexed_regions.bgz.custom.gzi" "compressed file index of the extracted regions"
check_file_not_exists "$out_dir/indexed_regions.fasta.bgz.gzi" "default compressed file index of the output"
log "✅ TEST 14 completed successfully"

print_test_summary "All tests"
