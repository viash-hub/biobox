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

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_input"
  ${par_output:+-o "$par_output"}
  ${par_length:+-n "$par_length"}
  ${par_continue:+-c}
  ${par_region_file:+-r "$par_region_file"}
  ${par_reverse_complement:+-r}
  ${par_mark_strand:+--mark-strand "$par_mark_strand"}
  ${par_fai_idx:+--fai-idx "$par_fai_idx"}
  ${par_gzi_idx:+--gzi-idx "$par_gzi_idx"}
  ${par_fastq:+-f}
)

samtools faidx "${cmd_args[@]}"
