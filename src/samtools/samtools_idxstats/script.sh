#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

cmd_args=(
  "$par_bam"
)

samtools idxstats "${cmd_args[@]}" > "$par_output"
