#!/bin/bash

# Shared functions for biobox component scripts. Add this file to the
# component resources with `dest: _utils/script_helpers.sh` and source it with:
#   source "$meta_resources_dir/_utils/script_helpers.sh"

# Create a temp dir for the component in $meta_temp_dir and remove it when the
# script exits. Sets the `tmp_dir` variable. Call it directly, not in $(...),
# so that the trap is set in the main shell.
#
# Usage: setup_tmp_dir
setup_tmp_dir() {
  tmp_dir=$(mktemp -d "$meta_temp_dir/${meta_name}.XXXXXX") || exit 1
  trap 'rm -rf "$tmp_dir"' EXIT
}
