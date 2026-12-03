#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_customized_index:+-X}
  "$par_bam"
  ${par_customized_index:+"$par_customized_index"}
)

samtools idxstats "${cmd_args[@]}" > "$par_output"
