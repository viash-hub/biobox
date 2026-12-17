#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_customized_index:+-X}
  "$par_bam"
  # With -X, samtools reads the index from the argument after the input file
  ${par_customized_index:+"$par_customized_index"}
)

samtools idxstats "${cmd_args[@]}" > "$par_output"
