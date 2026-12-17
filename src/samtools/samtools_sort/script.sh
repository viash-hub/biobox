#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/_utils/script_helpers.sh"
source "$meta_resources_dir/samtools/script_helpers.sh"

unset_if_false=(
  par_uncompressed
  par_minimiser
  par_not_reverse
  par_homopolymers
  par_natural_sort
  par_ascii_sort
  par_template_coordinate
  par_write_index
  par_no_pg
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# --write-index writes the index to the path after "##idx##" in -o. It is
# ignored without --write_index.
if [[ -n "${par_write_index:-}" && -z "${par_output_index:-}" ]]; then
  echo "Error: --write_index requires --output_index." >&2
  exit 1
fi
if [[ -z "${par_write_index:-}" ]]; then
  unset par_output_index
fi

# -m is the memory per thread and "-@ N" means N additional threads, so samtools
# can use (N + 1) * -m in total. Give 80% of the memory to the sort and keep the
# rest for other samtools overhead.
if [[ -n "${meta_memory_mb:-}" ]]; then
  mem_per_thread=$(( meta_memory_mb * 8 / 10 / ( ${meta_cpus:-0} + 1 ) ))
  if [[ "$mem_per_thread" -lt 128 ]]; then
    mem_per_thread=128
  fi
fi

# htslib writes a missing .fai (and .gzi) next to the reference, so link the
# reference into a temp dir first
if [[ -n "${par_reference:-}" ]]; then
  setup_tmp_dir
  par_reference=$(stage_reference "$tmp_dir" "$par_reference")
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${mem_per_thread:+-m "${mem_per_thread}M"}
  ${par_compression:+-l "$par_compression"}
  ${par_uncompressed:+-u}
  ${par_minimiser:+-M}
  ${par_not_reverse:+-R}
  ${par_kmer_size:+-K "$par_kmer_size"}
  ${par_order:+-I "$par_order"}
  ${par_window:+-w "$par_window"}
  ${par_homopolymers:+-H}
  ${par_natural_sort:+-n}
  ${par_ascii_sort:+-N}
  ${par_tag:+-t "$par_tag"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_template_coordinate:+--template-coordinate}
  ${par_write_index:+--write-index}
  ${par_prefix:+-T "$par_prefix"}
  ${par_no_pg:+--no-PG}
  ${par_output_fmt:+-O "$par_output_fmt"}
  ${par_output_fmt_option:+--output-fmt-option "$par_output_fmt_option"}
  ${par_reference:+--reference "$par_reference"}
  -o "${par_output}${par_output_index:+##idx##$par_output_index}"
  "$par_input"
)

samtools sort "${cmd_args[@]}"
