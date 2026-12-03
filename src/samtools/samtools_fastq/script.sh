#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/samtools/script_helpers.sh"

# This script is used by both samtools_fasta and samtools_fastq
if [[ "$meta_name" == "samtools_fasta" ]]; then
  subcommand=fasta
elif [[ "$meta_name" == "samtools_fastq" ]]; then
  subcommand=fastq
else
  echo "Unrecognized component name: $meta_name" >&2
  exit 1
fi

unset_if_false=(
  par_no_suffix
  par_suffix
  par_use_oq
  par_copy_tags
  par_casava
  par_split_pairs
  par_umi
  par_no_sc
  par_no_sc_bkp
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# -D takes "TAG:FILE", built from --tag_file and --tag_file_tag
if [[ -n "${par_tag_file:-}" || -n "${par_tag_file_tag:-}" ]]; then
  if [[ -z "${par_tag_file:-}" || -z "${par_tag_file_tag:-}" ]]; then
    echo "Error: --tag_file and --tag_file_tag must be set together." >&2
    exit 1
  fi
fi

# The read outputs are only used with --split_pairs and the index read outputs
# only with --index_format
if [[ -n "${par_split_pairs:-}" ]]; then
  if [[ -z "${par_read1:-}" || -z "${par_read2:-}" || -z "${par_singleton:-}" ]]; then
    echo "Error: --split_pairs requires --read1, --read2 and --singleton." >&2
    exit 1
  fi
else
  unset par_read1 par_read2 par_singleton
fi
if [[ -z "${par_index_format:-}" ]]; then
  unset par_index1 par_index2
fi

# htslib writes a missing .fai (and .gzi) next to the reference, so link the
# reference into a temp dir first
if [[ -n "${par_reference:-}" ]]; then
  setup_tmp_dir
  par_reference=$(stage_reference "$tmp_dir" "$par_reference")
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_no_suffix:+-n}
  ${par_suffix:+-N}
  ${par_use_oq:+-O}
  ${par_singleton:+-s "$par_singleton"}
  ${par_copy_tags:+-t}
  ${par_copy_tags_list:+-T "$par_copy_tags_list"}
  ${par_read1:+-1 "$par_read1"}
  ${par_read2:+-2 "$par_read2"}
  ${par_require_flags:+-f "$par_require_flags"}
  ${par_excl_flags:+-F "$par_excl_flags"}
  ${par_incl_flags:+--rf "$par_incl_flags"}
  ${par_excl_all_flags:+-G "$par_excl_all_flags"}
  ${par_tag:+-d "$par_tag"}
  ${par_tag_file:+-D "${par_tag_file_tag}:${par_tag_file}"}
  ${par_casava:+-i}
  ${par_compression:+-c "$par_compression"}
  ${par_index1:+--i1 "$par_index1"}
  ${par_index2:+--i2 "$par_index2"}
  ${par_barcode_tag:+--barcode-tag "$par_barcode_tag"}
  ${par_quality_tag:+--quality-tag "$par_quality_tag"}
  ${par_index_format:+--index-format "$par_index_format"}
  ${par_umi:+-U}
  ${par_umi_tag:+--UMI-tag "$par_umi_tag"}
  ${par_no_sc:+--no-sc}
  ${par_sc_aux:+--sc-aux "$par_sc_aux"}
  ${par_no_sc_bkp:+--no-sc-bkp}
  ${par_default_quality:+-v "$par_default_quality"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_reference:+--reference "$par_reference"}
  "$par_input"
)

samtools "$subcommand" "${cmd_args[@]}" > "$par_output"
