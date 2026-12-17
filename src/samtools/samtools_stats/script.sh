#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/_utils/script_helpers.sh"
source "$meta_resources_dir/samtools/script_helpers.sh"

unset_if_false=(
  par_remove_dups
  par_sparse
  par_remove_overlaps
  par_ref_stats
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# --split writes "<prefix>_<value>.bamstat" files, -P sets the path prefix.
# Ignored without --split.
if [[ -n "${par_split:-}" ]]; then
  if [[ -z "${par_split_output:-}" ]]; then
    echo "Error: --split requires --split_output." >&2
    exit 1
  fi
  mkdir -p "$par_split_output"
  split_path_prefix="$par_split_output/${par_split_prefix:-$(basename "$par_input")}"
elif [[ -n "${par_split_prefix:-}" ]]; then
  echo "Error: --split_prefix is only used with --split." >&2
  exit 1
fi

# Viash joins multiple values with ";"
IFS=';' read -ra regions <<< "${par_region:-}"

# Viash joins multiple values with ";", samtools expects "min,max,step"
par_coverage=$(echo "$par_coverage" | tr ';' ',')

# htslib writes a missing .fai (and .gzi) next to the reference, so link the
# references into a temp dir first
if [[ -n "${par_reference:-}" || -n "${par_ref_seq:-}" ]]; then
  setup_tmp_dir
  if [[ -n "${par_reference:-}" ]]; then
    par_reference=$(stage_reference "$tmp_dir" "$par_reference")
  fi
  if [[ -n "${par_ref_seq:-}" ]]; then
    par_ref_seq=$(stage_reference "$tmp_dir" "$par_ref_seq")
  fi
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_coverage:+-c "$par_coverage"}
  ${par_remove_dups:+-d}
  ${par_required_flag:+-f "$par_required_flag"}
  ${par_filtering_flag:+-F "$par_filtering_flag"}
  ${par_gc_depth:+--GC-depth "$par_gc_depth"}
  ${par_insert_size:+-i "$par_insert_size"}
  ${par_id:+-I "$par_id"}
  ${par_read_length:+-l "$par_read_length"}
  ${par_most_inserts:+-m "$par_most_inserts"}
  ${split_path_prefix:+-P "$split_path_prefix"}
  ${par_trim_quality:+-q "$par_trim_quality"}
  ${par_ref_seq:+-r "$par_ref_seq"}
  ${par_split:+-S "$par_split"}
  ${par_target_regions:+-t "$par_target_regions"}
  ${par_sparse:+-x}
  ${par_remove_overlaps:+-p}
  ${par_cov_threshold:+-g "$par_cov_threshold"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_reference:+--reference "$par_reference"}
  ${par_ref_stats:+--ref-stats}
  ${par_ref_stats_chunk:+--ref-stats-chunk "$par_ref_stats_chunk"}
  ${par_customized_index:+-X}
  "$par_input"
  # With -X, samtools reads the index from the argument after the input file
  ${par_customized_index:+"$par_customized_index"}
  "${regions[@]}"
)

samtools stats "${cmd_args[@]}" > "$par_output"
