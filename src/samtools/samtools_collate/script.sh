#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/_utils/script_helpers.sh"
source "$meta_resources_dir/samtools/script_helpers.sh"

unset_if_false=(
  par_uncompressed
  par_fast
  par_no_pg
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# htslib writes a missing .fai (and .gzi) next to the reference, so link the
# reference into a temp dir first
if [[ -n "${par_reference:-}" ]]; then
  setup_tmp_dir
  par_reference=$(stage_reference "$tmp_dir" "$par_reference")
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_input"
  ${par_output:+-o "$par_output"}
  ${par_reference:+--reference "$par_reference"}
  ${par_uncompressed:+-u}
  ${par_fast:+-f}
  ${par_working_reads:+-r "$par_working_reads"}
  ${par_compression:+-l "$par_compression"}
  ${par_nb_tmp_files:+-n "$par_nb_tmp_files"}
  ${par_tmp_prefix:+-T "$par_tmp_prefix"}
  ${par_no_pg:+--no-PG}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_output_fmt:+--output-fmt "$par_output_fmt"}
  ${par_output_fmt_option:+--output-fmt-option "$par_output_fmt_option"}
)

samtools collate "${cmd_args[@]}"
