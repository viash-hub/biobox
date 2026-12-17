# Developing GATK4 components

This guide gives extra context and information for developing `gatk4` components.
It extends on the general guides in [`docs/`](../../docs/), you should read those first.

## Shared files

All GATK4 components use the shared files in [`utils/`](utils/).

| File | Use |
|---|---|
| `common_metadata.yaml` | Links, the GATK book citation, license, requirements and authors. Merged at the root of every component config. Components add their own citations. |
| `common_resources.yaml` | Resources (`script.sh`, `script_helpers.sh`), test resources, engines and runners. Merged at the root of every component config. |
| `common_engines.yaml` | Shared engine definition merged into component configs. Change the container here to update all components. |
| `engine_argument_group.yaml` | General GATK engine arguments. Merged into `argument_groups` for every component that runs a GATK engine tool (not Picard tools or tools without GATK engine options). |
| `read_argument_group.yaml` | Read filter and read validation arguments. Merged into `argument_groups` for every component whose tool reads BAM/CRAM files. |
| `vcf_output_argument_group.yaml` | VCF output arguments. Merged into `argument_groups` for every component that writes a VCF. |
| `bam_output_argument_group.yaml` | BAM/CRAM output arguments. Merged into `argument_groups` for every component that writes a BAM or CRAM file. |
| `interval_argument_group.yaml` | Interval arguments (`--intervals`, `--exclude_intervals`, their indexes, the interval rules and padding). Merged into `argument_groups` for every component that supports intervals. |
| `annotation_argument_group.yaml` | `--annotation` and `--annotation_group`. Merged into `argument_groups` for every component that annotates variant calls. Components add their own annotation arguments (for example `--annotations_to_exclude`, which has tool-specific choices) with `arguments:` on the same item. |
| `assembly_argument_group.yaml` | Local assembly arguments shared by HaplotypeCaller and Mutect2, including the assembled-haplotype BAM output (`--create_bam_output`, `--bam_output`, `--bam_output_index`). |
| `arguments/` | Single-argument files (`reference.yaml`, `reference_fai.yaml`, `reference_dict.yaml`, `read_index.yaml`, `vcf_output_index.yaml`, `variant_output_filtering.yaml`), merged with `__merge__` inside an `arguments:` list. Use them only where a component must override a field (for example `required: true`) or put the argument in its own group. |
| `script_helpers.sh` | Staging and argument helpers for `script.sh` (see below). |
| `test_helpers.sh` | Synthetic test file fixtures and other shared helpers for `test.sh`. |

Use the helpers instead of writing the same logic again in a component.
Merge only the shared argument groups that apply to the tool, so that each component has only arguments that change what the tool does.
Prefer groups over single-argument files.
A component can add arguments to a merged group and override the group `description`, but it cannot change individual arguments of the group.
Merge the root files with one `__merge__` list directly after `name:`, where other components define their metadata.
Viash drops the final line break of a config file, so if a config ends with a block scalar (for example an argument `description: |`), that text loses its trailing newline. This does not change the `--help` output.
List fields (`choices`, list `example`) of a merged argument cannot be shortened, so shared files only use string examples.
If a new component needs new logic that another component could use, add it to the helpers.

## Arguments

- Name arguments after the GATK flags (with underscores), and give the GATK short forms as `alternatives`
- Arguments should behave the same as the GATK tool.
  Do not copy defaults or behavior from reference workflows (the GATK WDL, `nf-core/sarek`, etc.).
- Put the GATK defaults in the descriptions (see [Description Formatting Guidelines](../../docs/COMPONENT_DEVELOPMENT.md#description-formatting-guidelines)).
  Get them from the generated `help.txt`.
- For tools with a few options, include all of them.
  For tools with many options, decide on a curated list of arguments.
- Examples of options that may be skipped:
  - DRAGEN, DRAGstr and PDHMM settings
  - Flow-based (Ultima) and Permutect options
  - Debug outputs
  - Deprecated options
  - General engine options that are not in the shared argument groups
- Include the settings for tool-default read filters when users need to change them
- Build the flags of the shared read filter group with `gatk_read_filter_args`.
  A read filter can only be in the `--read_filter` choices if the group also has the arguments it requires.
- GATK lists `--input` (reads) for many tools, but a tool does not always use it.
  Check each tool before you add it.
- An argument that GATK accepts as a string or a file needs two arguments so that Nextflow can stage the file.
  Check to see if these need to be mutually exclusive or if the tool accepts a mixture of strings and files.
- When you generate `choices` from `help.txt` carefully check the list.
  Possible values may be split over lines or only be listed in the description.
- Write a description that contains `: ` (for example "Default: 0.") as a block scalar (`description: |`).
  In a one-line plain scalar, the `: ` breaks the YAML parsing.
- Pass a `boolean_true` argument as a flag with no value to GATK engine tools (for example `--lenient`).
  Picard tools (for example MarkDuplicates) need a value (`--CREATE_INDEX true`).
  Unset `boolean_true` arguments that are `false` with `unset_if_false`, so that `${par_x:+--flag}` works.

## Companion files

For some file types, GATK finds companion files (like indexes) by name next to the main file, but Viash and Nextflow stage each file separately.
Each companion file needs its own argument, and the script links it next to the main file in a temporary directory.

- **Reference**: `--reference`, `--reference_fai` and `--reference_dict`, staged with `stage_reference_trio`.
- **Reads**: `--input` (BAM or CRAM) and `--read_index`, passed with GATK `--read-index` by `gatk_read_args` (matched by order for `multiple: true`).
  `--read-index` accepts an index with any name, so read files do not need to be staged.
  GATK finds a CRAM index next to the file as `.cram.crai`, `.crai` or `.cram.bai`, but not `.bai`.
  A CRAM needs the reference FASTA, GATK checks it against the MD5 in the CRAM header.
- **Picard reference**: Picard tools (for example MarkDuplicates) use the reference only for CRAM files and need the `.fai` but not the `.dict`.
  Stage them with `stage_reference_fai`.
- **VCF inputs**: every VCF input has an optional `*_index` argument, staged with `stage_vcf_with_index`, or with `stage_vcfs_with_indexes` for `multiple: true` (matched by order).
  Without an index, the helper copies the VCF, indexes it and writes a warning.
  This can be slow for large files such as gnomAD.
  If GATK does not need an index for a plain `.vcf`, pass `index_optional` as `true` so that the file is used as it is, without a copy.
  - GATK reads some plain `.vcf` inputs from start to end, so they work without an index.
    For example, `--variant` in CombineGVCFs, GenotypeGVCFs, SelectVariants, VariantFiltration and FilterMutectCalls, but only when no intervals are given ("must support random access to enable traversal by intervals").
  - Inputs that GATK queries by interval need an index, also as a plain `.vcf` or BED file ("must support random access to enable queries by interval").
    For example, BaseRecalibrator `--known_sites`, HaplotypeCaller `--dbsnp` and VariantFiltration `--mask`.
  - Check each input in the container, it is not always clear from the GATK documentation.
    For example, `--dbsnp` needs an index in GenotypeGVCFs but not in CombineGVCFs.
  - A `.vcf.gz` (or `.vcf.bgz`) without a `.tbi` fails ("An index is required but was not found")
  - A `.vcf.gz` made with `gzip` (not `bgzip`) cannot be indexed
- **Intervals**: `--intervals` and `--exclude_intervals` can be BED, interval_list or VCF files.
  `--interval_strings` and `--exclude_interval_strings` take the same intervals as strings (for example `chr1:100-200`).
  GATK accepts a mixture of files and strings, so they are not mutually exclusive.
  They are defined in `interval_argument_group.yaml`, and `stage_interval_arguments` stages them and builds all the interval flags.
  It uses `stage_interval_files`, which matches the `*_index` files to the VCF files by order.
  Use `gatk_uses_intervals` to decide if a plain `.vcf` main input needs an index (see VCF inputs above).
  A group-level merge cannot change one argument, so tool-specific text goes in the group description and a required check goes in the script.

The staging helpers run in `$(...)`, where `set -e` does not apply.
So every step in them must exit explicitly on failure (`|| exit 1`).

## Outputs

**No implicit outputs.**
Every file that GATK writes must have an output argument.
The Nextflow runner keeps only declared outputs, so an undeclared file is kept by the executable runner but lost in Nextflow.

Some components write an additional file next to the main output by default.
These may need to be handled differently.

Examples:

| Side file | Components | Name GATK uses | How the component handles it |
|---|---|---|---|
| Mutect2 stats | `gatk4_mutect2` | `<output>.stats` | Required `--output_stats`, moved after the run |
| FilterMutectCalls filtering stats | `gatk4_filtermutectcalls` | `<output>.filteringStats.tsv` | Required `--filtering_stats`, passed to GATK |
| VCF index | `gatk4_combinegvcfs`, `gatk4_filtermutectcalls`, `gatk4_genotypegvcfs`, `gatk4_haplotypecaller`, `gatk4_mutect2`, `gatk4_selectvariants`, `gatk4_variantfiltration` | `<output>.tbi` for `.vcf.gz`/`.vcf.bgz`, `<output>.idx` otherwise (`gatk_output_vcf_index_path`) | `--output_index`, required unless `--create_output_variant_index` is `false`, moved after the run |
| BAM/CRAM index | `gatk4_applybqsr`, `gatk4_haplotypecaller`, `gatk4_markduplicates`, `gatk4_mutect2` | `<output without .bam>.bai` for BAM, `<output>.bai` (BAI format, not readable by samtools) for CRAM (`gatk_output_bam_index_path`) | For example `--output_index`, required unless `--create_output_bam_index` is `false` (`--create_index` is set for `gatk4_markduplicates`) |

If two output arguments interact, the script should check the provided values are allowed before the run and stop with a clear error.

### Optional outputs

Some outputs are only written by GATK on request.
Sometimes there is an explicit boolean argument to control if an output is created or not but often it is controlled by whether a path has been provided.
The Viash Nextflow runner always gives every output argument a default path (`$id.$key.<name><ext>`) so the presence of a path cannot be used to control output creation in Nextflow.

This is handled by adding a matching `--create_*` boolean argument and setting `must_exist: false` on the output path argument.
The script should only create the output when `--create_*` is `true`.
If `--create_*` is `true` and no output path is provided the script should error.
Use `require_output_if_created` for this check, and `require_output_index` and `move_output_index` for index outputs.

## Resources

Run GATK and Picard tools with `run_gatk`, which sets the JVM heap from `meta_memory_mb` with a fallback:

```bash
run_gatk <Tool> "${cmd_args[@]}"
```

The `gatk` launcher has no default heap size of its own so a value must be set.
Without `-Xmx`, the JVM uses a part of the visible memory, which is not the memory given to the task.
This sets the heap size to 80% of the provided memory, the remaining 20% is reserved for use outside the heap.
The fallback memory value of `3072` is the same value used by `nf-core` GATK4 modules.

Give `--native-pair-hmm-threads` from `meta_cpus` for tools that have it.

## Citations

Follow the [GATK citation advice](https://gatk.broadinstitute.org/hc/en-us/articles/360035530852-How-should-I-cite-GATK-in-my-own-publications).

- Every component cites the book that GATK asks users to cite (Van der Auwera & O'Connor, 2020).
  The book has no DOI so it is a `bibtex` entry.
- Add the DOI of a paper that describes the tool, if there is one.
  For example, Poplin et al. (2017) for HaplotypeCaller and joint calling or Benjamin et al. (2019) for Mutect2.
- Picard tools (for example MarkDuplicates) also cite Picard with the `bibtex` entry from the [Picard README](https://github.com/broadinstitute/picard#citing).
- Only cite a paper for a tool if it describes that tool, not because the tool is used in the same workflow.

## Testing

- The `test_helpers.sh` script has functions for creating synthetic test fixtures and for common checks:
  - `gatk4_test_init` sets up the test environment and the `test_data_dir`
  - `check_fails_with` runs a command that must fail and checks its error message
  - `check_vcf_column`, `check_vcf_record_count`, `check_vcf_has_record` and `check_vcf_lacks_record` check VCF records
  - `check_index_moved` checks that an index output is at the requested path and not next to the output
  - `check_index_magic` checks the file signature of a `.tbi` or Tribble index
- The general SAM, BAM, CRAM and FASTA fixtures (for example `create_test_sam`, `create_test_cram` and `create_test_fasta_fai`) are in `src/samtools/utils/test_helpers.sh`, which `test_helpers.sh` sources.
  `common_resources.yaml` adds it to the test resources as `samtools/test_helpers.sh`.
- Use a local `reference_args` array when a test gives the same reference files many times
- The GATK image has `samtools`, `bgzip` and `tabix` available for creating additional test files, as well as all GATK tools
- Confirm expected behavior in the real container, not only in the GATK documentation.
  For example, side file names, index requirements and tool-default read filters.
