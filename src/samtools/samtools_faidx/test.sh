#!/bin/bash

## VIASH START
## VIASH END

source "$meta_resources_dir/test_helpers.sh"
source "$meta_resources_dir/samtools/test_helpers.sh"

samtools_test_init

out_dir="$meta_temp_dir/out"
mkdir -p "$out_dir"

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

log "Starting TEST 2: Index a bgzip-compressed FASTA file with --gzi_idx"
bgzip -c "$test_data_dir/reference.fasta" > "$test_data_dir/reference.fasta.gz"
"$meta_executable" \
  --input "$test_data_dir/reference.fasta.gz" \
  --output "$out_dir/reference.fasta.gz.fai" \
  --gzi_idx "$out_dir/reference.fasta.gz.gzi"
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
  --region_file "$test_data_dir/regions.txt" \
  --fai_idx "$out_dir/regions_reference.fasta.fai"
check_file_exists "$out_dir/regions.fasta" "extracted regions"
check_file_exists "$out_dir/regions_reference.fasta.fai" "FASTA index"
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

log "Starting TEST 6: Fail for a bgzip-compressed input without --gzi_idx"
if "$meta_executable" \
  --input "$test_data_dir/reference.fasta.gz" \
  --output "$out_dir/no_gzi.fai" > "$out_dir/no_gzi.log" 2>&1; then
  log_error "✗ the component did not fail"
  exit 1
fi
check_file_contains "$out_dir/no_gzi.log" "gzi_idx must be set" "error message"
check_file_not_exists "$test_data_dir/reference.fasta.gz.gzi" "compressed file index next to the input"
log "✅ TEST 6 completed successfully"

log "Starting TEST 7: Extract the regions given with --region"
cp "$test_data_dir/reference.fasta" "$test_data_dir/cli_reference.fasta"
"$meta_executable" \
  --input "$test_data_dir/cli_reference.fasta" \
  --region seq1:1-8 \
  --region seq2:5-8 \
  --output "$out_dir/cli_regions.fasta" \
  --fai_idx "$out_dir/cli_reference.fasta.fai"
check_file_exists "$out_dir/cli_regions.fasta" "extracted regions"
check_equals "$(cat "$out_dir/cli_regions.fasta")" \
  "$(printf '>seq1:1-8\n%s\n>seq2:5-8\n%s' "$(atcg_sequence 1 8)" "$(atcg_sequence 5 4)")" "extracted regions"
log "✅ TEST 7 completed successfully"

print_test_summary "All tests"
