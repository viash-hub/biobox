#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/_utils/script_helpers.sh"
source "$meta_resources_dir/samtools/script_helpers.sh"

unset_if_false=(
  par_bam
  par_cram
  par_fast
  par_uncompressed
  par_with_header
  par_header_only
  par_no_header
  par_count
  par_unmap
  par_use_index
  par_fetch_pairs
  par_no_pg
  par_write_index
  par_remove_b
  par_exclude_no_read_group
  par_remove_ur
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset $par
done

# --write-index writes the index to the path after "##idx##" in -o.
# It is ignored without --write_index.
if [[ -n "${par_write_index:-}" && -z "${par_output_index:-}" ]]; then
  echo "Error: --write_index requires --output_index." >&2
  exit 1
fi
if [[ -z "${par_write_index:-}" ]]; then
  unset par_output_index
fi

# -D takes "TAG:FILE", built from --tag_file and --tag_file_tag
if [[ -n "${par_tag_file:-}" || -n "${par_tag_file_tag:-}" ]]; then
  if [[ -z "${par_tag_file:-}" || -z "${par_tag_file_tag:-}" ]]; then
    echo "Error: --tag_file and --tag_file_tag must be set together." >&2
    exit 1
  fi
fi

# Viash joins multiple values with ";"
IFS=';' read -ra regions <<< "${par_region:-}"

# htslib writes a missing .fai (and .gzi) next to the reference, so link the
# reference into a temp dir first
if [[ -n "${par_reference:-}" ]]; then
  setup_tmp_dir
  par_reference=$(stage_reference "$tmp_dir" "$par_reference")
fi

cmd_args=(
  ${meta_cpus:+-@ "$meta_cpus"}
  ${par_bam:+-b}
  ${par_cram:+-C}
  ${par_fast:+--fast}
  ${par_uncompressed:+-u}
  ${par_with_header:+--with-header}
  ${par_header_only:+-H}
  ${par_no_header:+--no-header}
  ${par_count:+-c}
  -o "${par_output}${par_output_index:+##idx##$par_output_index}"
  ${par_output_unselected:+-U "$par_output_unselected"}
  ${par_save_counts:+--save-counts "$par_save_counts"}
  ${par_remove_ur:+--remove-ur}
  ${par_unmap:+-p}
  ${par_fetch_pairs:+-P}
  ${par_fai_reference:+-t "$par_fai_reference"}
  ${par_use_index:+-M}
  ${par_region_file:+--region-file "$par_region_file"}
  ${par_customized_index:+-X}
  ${par_target_file:+-L "$par_target_file"}
  ${par_qname_file:+-N "$par_qname_file"}
  ${par_read_group:+-r "$par_read_group"}
  ${par_read_group_file:+-R "$par_read_group_file"}
  ${par_exclude_no_read_group:+-n}
  ${par_tag:+-d "$par_tag"}
  ${par_tag_file:+-D "${par_tag_file_tag}:${par_tag_file}"}
  ${par_min_mq:+-q "$par_min_mq"}
  ${par_library:+-l "$par_library"}
  ${par_min_qlen:+-m "$par_min_qlen"}
  ${par_expr:+-e "$par_expr"}
  ${par_require_flags:+-f "$par_require_flags"}
  ${par_excl_flags:+-F "$par_excl_flags"}
  ${par_incl_flags:+--rf "$par_incl_flags"}
  ${par_excl_all_flags:+-G "$par_excl_all_flags"}
  ${par_subsample:+--subsample "$par_subsample"}
  ${par_subsample_seed:+--subsample-seed "$par_subsample_seed"}
  ${par_add_flags:+--add-flags "$par_add_flags"}
  ${par_remove_flags:+--remove-flags "$par_remove_flags"}
  ${par_remove_tag:+-x "$par_remove_tag"}
  ${par_keep_tag:+--keep-tag "$par_keep_tag"}
  ${par_remove_b:+-B}
  ${par_sanitize:+-z "$par_sanitize"}
  ${par_input_fmt_option:+--input-fmt-option "$par_input_fmt_option"}
  ${par_output_fmt:+-O "$par_output_fmt"}
  ${par_output_fmt_option:+--output-fmt-option "$par_output_fmt_option"}
  ${par_reference:+-T "$par_reference"}
  ${par_write_index:+--write-index}
  ${par_no_pg:+--no-PG}
  "$par_input"
  # With -X, samtools reads the index from the argument after the input file
  ${par_customized_index:+"$par_customized_index"}
  "${regions[@]}"
)

samtools view "${cmd_args[@]}"
