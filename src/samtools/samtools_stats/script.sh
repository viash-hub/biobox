#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

unset_if_false=(
  par_remove_dups
  par_customized_index_file
  par_sparse
  par_remove_overlaps
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# Viash joins multiple values with ";", samtools expects "min,max,step"
par_coverage=$(echo "$par_coverage" | tr ';' ',')

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_coverage:+-c "$par_coverage"}
  ${par_remove_dups:+-d}
  ${par_required_flag:+-f "$par_required_flag"}
  ${par_filtering_flag:+-F "$par_filtering_flag"}
  ${par_GC_depth:+--GC-depth "$par_GC_depth"}
  ${par_insert_size:+-i "$par_insert_size"}
  ${par_id:+-I "$par_id"}
  ${par_read_length:+-l "$par_read_length"}
  ${par_most_inserts:+-m "$par_most_inserts"}
  ${par_split_prefix:+-P "$par_split_prefix"}
  ${par_trim_quality:+-q "$par_trim_quality"}
  ${par_ref_seq:+-r "$par_ref_seq"}
  ${par_split:+-S "$par_split"}
  ${par_target_regions:+-t "$par_target_regions"}
  ${par_sparse:+-x}
  ${par_remove_overlaps:+-p}
  ${par_cov_threshold:+-g "$par_cov_threshold"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_reference:+--reference "$par_reference"}
  "$par_input"
)

samtools stats "${cmd_args[@]}" > "$par_output"
