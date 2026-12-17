#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

unset_if_false=(
  par_continue
  par_reverse_complement
  par_fastq
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# For a bgzip-compressed (BGZF) input, samtools writes a .gzi index next to the
# input unless --gzi-idx is set. Detect BGZF the same way as htslib.
if [[ -z "${par_gzi_idx:-}" && "$(htsfile "$par_input" | cut -f2-)" == *BGZF* ]]; then
  echo "Error: the input is bgzip-compressed, so --gzi_idx must be set." >&2
  exit 1
fi

# Viash joins multiple values with ";"
IFS=';' read -ra regions <<< "${par_region:-}"

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_input"
  ${par_output:+-o "$par_output"}
  ${par_length:+-n "$par_length"}
  ${par_continue:+-c}
  ${par_region_file:+-r "$par_region_file"}
  ${par_reverse_complement:+-i}
  ${par_mark_strand:+--mark-strand "$par_mark_strand"}
  ${par_fai_idx:+--fai-idx "$par_fai_idx"}
  ${par_gzi_idx:+--gzi-idx "$par_gzi_idx"}
  ${par_fastq:+-f}
  ${par_output_fmt_option:+--output-fmt-option "$par_output_fmt_option"}
  "${regions[@]}"
)

samtools faidx "${cmd_args[@]}"
