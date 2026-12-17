#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_output_fmt:+-O "$par_output_fmt"}
  "$par_input"
)

samtools flagstat "${cmd_args[@]}" > "$par_output"
