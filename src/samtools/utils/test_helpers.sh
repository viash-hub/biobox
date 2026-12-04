#!/bin/bash

# samtools test helper functions for biobox components
#
# Source this file (in addition to the global /src/_utils/test_helpers.sh)
# via:
#   source "$meta_resources_dir/samtools/test_helpers.sh"

# Create a .fai index for a FASTA file using samtools.
#
# Usage: create_test_fasta_fai "/path/to/input.fasta" "/path/to/output.fai"
create_test_fasta_fai() {
  local fasta_path="$1"
  local fai_path="$2"

  log "Creating FASTA index (.fai) for: $fasta_path"

  samtools faidx "$fasta_path"

  if [[ "$fai_path" != "${fasta_path}.fai" ]]; then
    mv "${fasta_path}.fai" "$fai_path"
  fi

  log "✓ Created FASTA index: $fai_path"
}

# Count the number of reads in a SAM/BAM file with samtools
#
# Usage: count_bam_reads "/path/to/file.bam"
count_bam_reads() {
  local bam_path="$1"
  samtools view -c "$bam_path"
}

# Write a SAM file with one read-group-tagged 100bp read (ATCG-repeat
# content, matching the global create_test_fasta helper's output) at each
# given 1-based position. Positions may repeat, e.g. to create duplicate
# reads for a MarkDuplicates test.
#
# Usage: create_test_sam "/path/to/reads.sam" contig_name contig_length \
#          read_group_id sample_name pos1 [pos2 ...]
create_test_sam() {
  local sam_path="$1"
  local contig_name="$2"
  local contig_length="$3"
  local read_group_id="$4"
  local sample_name="$5"
  shift 5
  local positions=("$@")

  local read_length=100
  local read_seq
  read_seq=$(printf 'ATCG%.0s' $(seq 1 $((read_length / 4))))
  local qual
  qual=$(printf 'I%.0s' $(seq 1 "$read_length"))

  log "Writing SAM reads for $sample_name (${#positions[@]} reads) to: $sam_path"

  {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    printf '@SQ\tSN:%s\tLN:%d\n' "$contig_name" "$contig_length"
    printf '@RG\tID:%s\tSM:%s\tLB:lib1\tPL:ILLUMINA\n' "$read_group_id" "$sample_name"
    local i=0
    local pos
    for pos in "${positions[@]}"; do
      i=$((i + 1))
      printf 'read%d\t0\t%s\t%d\t60\t%dM\t*\t0\t0\t%s\t%s\tRG:Z:%s\n' \
        "$i" "$contig_name" "$pos" "$read_length" "$read_seq" "$qual" "$read_group_id"
    done
  } > "$sam_path"

  log "✓ Wrote SAM reads: $sam_path"
}

# Convenience wrapper around create_test_sam: N 100bp reads tiled across the
# contig at a fixed step (default step 50, i.e. consecutive reads overlap by
# half their length).
#
# Usage: create_test_sam_reads "/path/to/reads.sam" contig_name contig_length \
#          read_group_id sample_name [num_reads=6] [step=50]
create_test_sam_reads() {
  local sam_path="$1"
  local contig_name="$2"
  local contig_length="$3"
  local read_group_id="$4"
  local sample_name="$5"
  local num_reads="${6:-6}"
  local step="${7:-50}"

  local positions=()
  local i
  for ((i = 0; i < num_reads; i++)); do
    positions+=("$((i * step + 1))")
  done

  create_test_sam "$sam_path" "$contig_name" "$contig_length" "$read_group_id" "$sample_name" "${positions[@]}"
}

# Convert a BAM to CRAM with samtools and index it (`.crai`). If an index
# path is given, the index is moved there.
#
# Usage: create_test_cram "/path/to/in.bam" "/path/to/reference.fasta" \
#          "/path/to/out.cram" ["/path/to/index_dir/out.cram.crai"]
create_test_cram() {
  local bam_path="$1"
  local reference_path="$2"
  local cram_path="$3"
  local index_path="${4:-}"

  log "Writing CRAM: $cram_path"

  mkdir -p "$(dirname "$cram_path")"
  samtools view -C -T "$reference_path" -o "$cram_path" "$bam_path"
  samtools index "$cram_path"
  if [[ -n "$index_path" ]]; then
    mkdir -p "$(dirname "$index_path")"
    mv "${cram_path}.crai" "$index_path"
  fi

  check_file_exists "$cram_path" "CRAM file"
  check_file_exists "${index_path:-${cram_path}.crai}" "CRAM index"
}

# Set up the test environment and the test data directory. Sets
# `test_data_dir` to "$meta_temp_dir/test_data".
#
# Usage: samtools_test_init
samtools_test_init() {
  setup_test_env
  log "Starting tests for $meta_name"
  test_data_dir="$meta_temp_dir/test_data"
  mkdir -p "$test_data_dir"
}

# Print the part of the "ATCG" repeat (as written by create_test_fasta) that
# starts at a 1-based position.
#
# Usage: atcg_sequence position length
atcg_sequence() {
  local position="$1"
  local length="$2"
  local offset=$(( (position - 1) % 4 ))
  local repeat
  repeat=$(printf 'ATCG%.0s' $(seq 1 $(( length / 4 + 2 ))))
  printf '%s' "${repeat:$offset:$length}"
}

# Write a SAM file with properly paired reads that match the "ATCG" repeat
# of create_test_fasta. Pair i (1-based) is named "pair<i>". Read 1 is on the
# forward strand at position (i - 1) * step + 1 (flag 99), read 2 is on the
# reverse strand at the end of the fragment (flag 147). All reads have read
# group "rg1".
#
# Usage: create_test_paired_sam "/path/to/reads.sam" contig_name contig_length \
#          num_pairs [read_length=50] [fragment_length=150] [step=20]
create_test_paired_sam() {
  local sam_path="$1"
  local contig_name="$2"
  local contig_length="$3"
  local num_pairs="$4"
  local read_length="${5:-50}"
  local fragment_length="${6:-150}"
  local step="${7:-20}"

  local qual
  qual=$(printf 'I%.0s' $(seq 1 "$read_length"))

  log "Writing $num_pairs read pairs to: $sam_path"

  {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    printf '@SQ\tSN:%s\tLN:%d\n' "$contig_name" "$contig_length"
    printf '@RG\tID:rg1\tSM:sample1\tLB:lib1\tPL:ILLUMINA\n'
    local i pos1 pos2
    for ((i = 1; i <= num_pairs; i++)); do
      pos1=$(( (i - 1) * step + 1 ))
      pos2=$(( pos1 + fragment_length - read_length ))
      printf 'pair%d\t99\t%s\t%d\t60\t%dM\t=\t%d\t%d\t%s\t%s\tRG:Z:rg1\n' \
        "$i" "$contig_name" "$pos1" "$read_length" "$pos2" "$fragment_length" \
        "$(atcg_sequence "$pos1" "$read_length")" "$qual"
      printf 'pair%d\t147\t%s\t%d\t60\t%dM\t=\t%d\t%d\t%s\t%s\tRG:Z:rg1\n' \
        "$i" "$contig_name" "$pos2" "$read_length" "$pos1" "-$fragment_length" \
        "$(atcg_sequence "$pos2" "$read_length")" "$qual"
    done
  } > "$sam_path"

  log "✓ Wrote read pairs: $sam_path"
}

# Print the FASTA or FASTQ records that samtools fasta/fastq writes for the
# reads of create_test_paired_sam with the default read length, fragment
# length and step. Read 2 is on the reverse strand, so samtools writes the
# reverse complement of its sequence.
#
# Usage: expected_fastx_records fasta|fastq num_pairs reads suffix
#   reads: "1", "2" or "12" (both reads of each pair, read 1 first)
#   suffix: "yes" to add /1 and /2 to the read names, "no" to leave them out
expected_fastx_records() {
  local format="$1"
  local num_pairs="$2"
  local reads="$3"
  local suffix="$4"

  local qual
  qual=$(printf 'I%.0s' $(seq 1 50))

  local i read pos name sequence
  for ((i = 1; i <= num_pairs; i++)); do
    for read in $(grep -o . <<< "$reads"); do
      pos=$(( (i - 1) * 20 + 1 ))
      if [[ "$read" == "1" ]]; then
        sequence=$(atcg_sequence "$pos" 50)
      else
        sequence=$(atcg_sequence $(( pos + 100 )) 50 | rev | tr ACGT TGCA)
      fi
      name="pair$i"
      [[ "$suffix" == "yes" ]] && name+="/$read"
      if [[ "$format" == "fastq" ]]; then
        printf '@%s\n%s\n+\n%s\n' "$name" "$sequence" "$qual"
      else
        printf '>%s\n%s\n' "$name" "$sequence"
      fi
    done
  done
}

# Check that a value is exactly the expected value.
#
# Usage: check_equals "actual" "expected" "description"
check_equals() {
  local actual="$1"
  local expected="$2"
  local description="$3"

  if [[ "$actual" == "$expected" ]]; then
    log "✓ $description: $actual"
  else
    log_error "✗ $description: got '$actual', expected '$expected'"
    exit 1
  fi
}
