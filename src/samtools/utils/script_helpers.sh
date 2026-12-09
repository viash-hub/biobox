#!/bin/bash

# Shared functions for the samtools component scripts. Source this file with:
#   source "$meta_resources_dir/samtools/script_helpers.sh"

# Link a reference FASTA, and its .fai and .gzi indexes if they exist, into a
# new directory in tmp_dir and print the path of the link. htslib writes a
# missing index next to the reference path it is given, so the index is then
# written in tmp_dir and not next to the user's file.
#
# Usage: par_reference=$(stage_reference "$tmp_dir" "$par_reference")
stage_reference() {
  local tmp_dir="$1"
  local reference="$2"
  local dir
  dir=$(mktemp -d "$tmp_dir/reference.XXXXXX") || exit 1
  local staged="$dir/$(basename "$reference")"

  ln -s "$(readlink -f "$reference")" "$staged" || exit 1
  local ext
  for ext in fai gzi; do
    if [[ -f "$reference.$ext" ]]; then
      ln -s "$(readlink -f "$reference.$ext")" "$staged.$ext" || exit 1
    fi
  done

  echo "$staged"
}
