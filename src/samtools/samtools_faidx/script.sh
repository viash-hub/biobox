#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

unset_if_false=(
  par_continue
  par_reverse_complement
  par_fastq
  par_write_index
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# Viash joins multiple values with ";"
IFS=';' read -ra regions <<< "${par_region:-}"

# Detect BGZF the same way as htslib
is_bgzf() {
  [[ "$(htsfile "$1" | cut -f2-)" == *BGZF* ]]
}

if [[ -n "${par_write_index:-}" || -n "${par_output_index:-}" ]]; then
  if [[ -z "${par_write_index:-}" || -z "${par_output_index:-}" ]]; then
    echo "Error: --write_index and --output_index must be set together." >&2
    exit 1
  fi
fi

if [[ ${#regions[@]} -eq 0 && -z "${par_region_file:-}" ]]; then
  # Index mode: samtools writes the .fai of the input to --output, and the .gzi
  # of a bgzip-compressed input to --gzi-idx
  if [[ -n "${par_input_fai:-}" || -n "${par_input_gzi:-}" || -n "${par_write_index:-}" ]]; then
    echo "Error: --input_fai, --input_gzi and --write_index are only used with --region or --region_file." >&2
    exit 1
  fi
  if is_bgzf "$par_input"; then
    if [[ -z "${par_output_gzi:-}" ]]; then
      echo "Error: the input is bgzip-compressed, so --output_gzi must be set." >&2
      exit 1
    fi
  elif [[ -n "${par_output_gzi:-}" ]]; then
    echo "Error: --output_gzi is set, but the input is not bgzip-compressed." >&2
    exit 1
  fi
  gzi_idx="${par_output_gzi:-}"
else
  # Extract mode: samtools reads the index of the input from --fai-idx and
  # --gzi-idx, or builds it there. Build a missing index in a temporary
  # directory, so nothing is written next to the input.
  index_dir=$(mktemp -d "${meta_temp_dir:-/tmp}/samtools_faidx_XXXXXX")
  trap 'rm -rf "$index_dir"' EXIT
  fai_idx="${par_input_fai:-$index_dir/input.fai}"
  gzi_idx="${par_input_gzi:-$index_dir/input.gzi}"
  # With --write-index, samtools writes <output>.fai, and <output>.gzi for a
  # bgzip-compressed (.gz) output
  if [[ -n "${par_write_index:-}" && "$par_output" == *.gz ]]; then
    if [[ -z "${par_output_gzi:-}" ]]; then
      echo "Error: the output is bgzip-compressed, so --output_gzi must be set with --write_index." >&2
      exit 1
    fi
  elif [[ -n "${par_output_gzi:-}" ]]; then
    echo "Error: with --region or --region_file, --output_gzi is only used with --write_index and a .gz output." >&2
    exit 1
  fi
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  "$par_input"
  -o "$par_output"
  ${par_length:+-n "$par_length"}
  ${par_continue:+-c}
  ${par_region_file:+-r "$par_region_file"}
  ${par_reverse_complement:+-i}
  ${par_mark_strand:+--mark-strand "$par_mark_strand"}
  ${fai_idx:+--fai-idx "$fai_idx"}
  ${gzi_idx:+--gzi-idx "$gzi_idx"}
  ${par_fastq:+-f}
  ${par_write_index:+--write-index}
  ${par_output_fmt_option:+--output-fmt-option "$par_output_fmt_option"}
  "${regions[@]}"
)

samtools faidx "${cmd_args[@]}"

if [[ -n "${par_write_index:-}" ]]; then
  mv "$par_output.fai" "$par_output_index"
  if [[ -n "${par_output_gzi:-}" ]]; then
    mv "$par_output.gzi" "$par_output_gzi"
  fi
fi
