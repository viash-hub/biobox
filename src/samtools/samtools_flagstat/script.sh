#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_bam"
)

samtools flagstat "${cmd_args[@]}" > "$par_output"
