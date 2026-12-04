#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

unset_if_false=(
  par_bai
  par_csi
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_input"
  ${par_csi:+-c}
  ${par_bai:+-b}
  ${par_min_shift:+-m "$par_min_shift"}
  -o "$par_output"
)

samtools index "${cmd_args[@]}"
