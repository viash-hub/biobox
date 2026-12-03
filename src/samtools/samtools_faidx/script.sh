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
# input unless --gzi-idx is set. BGZF files start with the bytes 1f 8b 08 04.
if [[ -z "${par_gzi_idx:-}" ]] && \
  [[ "$(head -c 4 "$par_input" | od -An -tx1 | tr -d ' \n')" == "1f8b0804" ]]; then
  echo "Error: the input is bgzip-compressed, so --gzi_idx must be set." >&2
  exit 1
fi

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
)

samtools faidx "${cmd_args[@]}"
