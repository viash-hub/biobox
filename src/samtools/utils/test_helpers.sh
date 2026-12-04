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
