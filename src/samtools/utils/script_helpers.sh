#!/bin/bash

# Shared functions for the samtools component scripts. Source this file with:
#   source "$meta_resources_dir/samtools/script_helpers.sh"

# Create a temp dir for the component in $meta_temp_dir and remove it when the
# script exits. Sets the `tmp_dir` variable. Call it directly, not in $(...),
# so that the trap is set in the main shell.
#
# Usage: setup_tmp_dir
setup_tmp_dir() {
  tmp_dir=$(mktemp -d "$meta_temp_dir/${meta_name}.XXXXXX") || exit 1
  trap 'rm -rf "$tmp_dir"' EXIT
}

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
