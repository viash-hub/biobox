#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

# Unset flags
unset_if_false=(
  par_quick
  par_use_names
  par_report_zero_counts
  par_report_minimizer_data
  par_use_mpa_style
  par_paired
  par_gzip_compressed
  par_bzip2_compressed
  par_memory_mapping
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset "$par"
done

# --reads is a multiple argument: split it into separate filenames
IFS=";" read -ra reads <<< "$par_reads"

# The output read files must contain a '*' wildcard. With --paired, it maps
# onto Kraken2's '#', which Kraken2 replaces with _1 and _2 to write one file
# per mate. Without --paired, the wildcard is dropped and one file is written.
if [[ -n "$par_paired" ]]; then
  par_classified_out="${par_classified_out//\*/#}"
  par_unclassified_out="${par_unclassified_out//\*/#}"
else
  par_classified_out="${par_classified_out//\*/}"
  par_unclassified_out="${par_unclassified_out//\*/}"
fi

cmd_args=(
  --db "$par_db"
  ${meta_cpus:+--threads "$meta_cpus"}
  ${par_confidence:+--confidence "$par_confidence"}
  ${par_minimum_base_quality:+--minimum-base-quality "$par_minimum_base_quality"}
  ${par_quick:+--quick}
  ${par_minimum_hit_groups:+--minimum-hit-groups "$par_minimum_hit_groups"}
  ${par_use_names:+--use-names}
  --output "$par_output"
  ${par_report:+--report "$par_report"}
  ${par_report_zero_counts:+--report-zero-counts}
  ${par_report_minimizer_data:+--report-minimizer-data}
  ${par_use_mpa_style:+--use-mpa-style}
  ${par_classified_out:+--classified-out "$par_classified_out"}
  ${par_unclassified_out:+--unclassified-out "$par_unclassified_out"}
  ${par_paired:+--paired}
  ${par_gzip_compressed:+--gzip-compressed}
  ${par_bzip2_compressed:+--bzip2-compressed}
  ${par_memory_mapping:+--memory-mapping}
)

kraken2 "${cmd_args[@]}" "${reads[@]}"
