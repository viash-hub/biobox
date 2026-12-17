# biobox x.x.x

## BREAKING CHANGES

* `bases2fastq`: Bump from `2.4.0` to `3.0.1` (PR #287).
  - Remove `--skip_multi_qc`, because bases2fastq 3.0.0 no longer generates a MultiQC report
  - Add `--bgzf_compression`, `--unzip_to_disk` and `--well` arguments

* `gatk4/*`: Add `--output_index` to declare the index of `--output` as an output (PR #269).
  Previously GATK wrote the index next to `--output` but it was not an output of the component.

* `gatk4/*`: Rename `--bai` to `--read_index` (PR #272).
  The index is now passed to GATK with `--read-index`, so it can be a `.bai` for a BAM file or a `.crai` for a CRAM file.

* `gatk4`: Each component now has only the shared engine arguments that apply to its tool. (PR #273).

* `gatk4/*`: Remove arguments that do not work as a component argument (PR #273).
  - Remove 8 read filters from the `--read_filter` choices, because they need a setting that the components do not have
  - `gatk4_combinegvcfs`, `gatk4_genotypegvcfs`: Remove `--max_variants_per_shard`, because GATK then writes shard files and nothing at `--output`
  - `gatk4_genotypegvcfs`: Remove `--only_output_calls_starting_in_intervals`, which GATK marks as deprecated (use `--variant_output_filtering STARTS_IN`)

* `gatk4/*`: Rename arguments to follow the GATK argument names (PR #273).
  The old names are kept as alternatives.
  - `gatk4_haplotypecaller`, `gatk4_genotypegvcfs`: `--stand_call_conf` is now `--standard_min_confidence_threshold_for_calling`
  - `gatk4_selectvariants`: `--select_expressions` is now `--select`

* `gatk4/gatk4_genomicsdbimport`: Remove `--sample_name_map` and make `--variant` required (PR #268).
  The files listed in a sample name map are not staged by Viash or Nextflow, so might not be reachable.
  Use `--variant` together with `--sample_name` instead.

* `samtools/*`: Update samtools from `1.19.2` to `1.25` (PR #327).
  samtools now writes CRAM 3.1 by default (before CRAM 3.0). Use `--output_fmt CRAM,version=3.0` for tools that cannot read CRAM 3.1.

* `samtools/*`: Use the samtools defaults instead of setting them in the configs (PR #328).
  - `samtools_sort`: The output is now compressed by default. Before, the config passed `--compression 0`.
  - `samtools_view`: Without `--subsample_seed`, samtools uses its default seed (derived from the input header) instead of `0`, so `--subsample` keeps different reads.

* `samtools/samtools_sort`, `samtools/samtools_view`: `--write_index` now needs `--output_index` (PR #332).
  Before, samtools wrote `<output>.csi` next to the output, which was not an output of the component.

* `samtools/samtools_stats`: `--split` now needs `--split_output`, a directory for the split files (PR #332).
  `--split_prefix` is now a file name prefix in that directory, not a path prefix.

* `samtools/*`: Replace the `-X` arguments, which had no effect, with `--customized_index` (PR #333).
  - `samtools_idxstats`: Remove `--bai`
  - `samtools_stats`: Remove `--bai` and `--customized_index_file`
  - `samtools_view`: `--customized_index` is now a file, not a boolean

* `samtools/*`: Rename arguments to match samtools, use snake case and be consistent across components (PR #335).
  The old names are kept as alternatives on the command line, but the Nextflow parameter names change.
  - `samtools_fasta`, `samtools_fastq`: `--filter_flags` is now `--require_flags`, `--aux_tag` is now `--tag` and `--excl_flags_all` is now `--excl_all_flags`
  - `samtools_flagstat`, `samtools_idxstats`: `--bam` is now `--input`
  - `samtools_sort`, `samtools_view`: `--no_PG` is now `--no_pg`
  - `samtools_stats`: `--GC_depth` is now `--gc_depth`
  - `samtools_view`: `--min_MQ` is now `--min_mq` and `--remove_B` is now `--remove_b`

* `samtools/samtools_fasta`, `samtools/samtools_fastq`: Replace `--aux_tag_file` (`TAG:FILE`) with `--tag_file` (a file) and `--tag_file_tag` (the tag) (PR #331, PR #335).
  A `TAG:FILE` value no longer works.

* `samtools/*`: Remove arguments that had no effect (PR #335).
  - `samtools_fasta`: `--use_oq` and `--quality_tag`
  - `samtools_flagstat`: `--bai`
  - `samtools_idxstats`: `--fasta`
  - `samtools_stats`: `--fasta`

* `samtools/samtools_faidx`: Split the index arguments into inputs and outputs (PR #332, PR #335).
  - Remove `--fai_idx` and `--gzi_idx`
  - Add `--input_fai` and `--input_gzi` for an existing index of the input, used with `--region` or `--region_file`. Without them, samtools builds the index in a temporary directory.
  - Add `--output_gzi` for the `.gzi` of a bgzip-compressed input (required) or output
  - Add `--write_index` and `--output_index` for the index of the extracted sequences

* `samtools/samtools_fasta`, `samtools/samtools_fastq`: Choose the read outputs with flags (PR #336).
  - Remove `--output_reads` and `--output_reads_both`
  - `--read1`, `--read2` and `--singleton` now need the new `--split_pairs`. Without it, all reads go to `--output`.
  - `--index1` and `--index2` are only used with `--index_format`

## NEW FUNCTIONALITY

* `kraken2`: Add a component for taxonomic classification of sequencing reads with Kraken2 (PR #277).

* `gatk4/*`: Add CRAM support (PR #272).
  - All GATK4 components that read reads accept CRAM files with a `.crai` index
  - `gatk4_applybqsr` and `gatk4_markduplicates` can write CRAM files
  - `gatk4_markduplicates`: Add `--reference_sequence_fai`, the reference is required for CRAM input or output

* `gatk4`: Add components for GATK4 somatic variant calling (PR #249):
  - `gatk4/gatk4_mutect2`: Call somatic SNVs and indels in tumor-normal or tumor-only mode.
  - `gatk4/gatk4_getpileupsummaries`: Summarize the read counts of a sample at known variant sites for contamination estimation.
  - `gatk4/gatk4_calculatecontamination`: Calculate the fraction of reads that come from cross-sample contamination.
  - `gatk4/gatk4_learnreadorientationmodel`: Learn a read orientation bias model from the F1R2 counts of Mutect2.
  - `gatk4/gatk4_filtermutectcalls`: Filter the raw somatic calls of Mutect2.

* `samtools/*`: Add missing and new samtools `1.25` options (PR #334).
  - `samtools_view`: Add `--region`, `--save_counts`, `--exclude_no_read_group` and `--remove_ur`. `--subsample_seed` accepts `auto`.
  - `samtools_faidx`: Add `--region` and `--output_fmt_option`
  - `samtools_fasta`, `samtools_fastq`: Add `--reference`, `--input_fmt_option`, `--umi`, `--umi_tag`, `--no_sc`, `--sc_aux` and `--no_sc_bkp`
  - `samtools_fastq`: Add `--default_quality`
  - `samtools_flagstat`: Add `--output_fmt` (JSON or TSV) and `--input_fmt_option`
  - `samtools_idxstats`: Add `--input_fmt_option`
  - `samtools_stats`: Add `--region`, `--ref_stats` and `--ref_stats_chunk`

* `samtools/*`: Pass the number of CPUs (`meta_cpus`) to samtools as `-@` (PR #329).

* `samtools/samtools_idxstats`, `samtools/samtools_stats`, `samtools/samtools_view`: Add `--customized_index` to give an index that is not next to the input (PR #333).

## MINOR CHANGES

* Update base images without changing tool versions (PR #xxx).
  - Use the latest biocontainers build for `bowtie2`, `busco`, `fastp`, `featurecounts`, `fq`, `gffread`, `lofreq`, `mosdepth`, `pear`, `seqtk`, `trimgalore`, `umi_tools_dedup` and `umi_tools_prepareforrsem`
  - `bbmap_bbsplit`, `kallisto`, `rsem` and `star_genome_generate`: Bump `ubuntu` from `22.04` to `24.04`
  - `rseqc`: Bump `python` from `3.10` to `3.12`
  - `rsem_prepare_reference`: Bump `ubuntu` to `26.04`, build STAR, RSEM and HISAT2 for a portable `x86-64-v2` target (no AVX/AVX-512), pin HISAT2 to `2.2.1` and install `bowtie`/`bowtie2` from apt (fixes missing `bowtie2` and `hisat2-build` needing `python`)

* `gatk4/*`: Standardise component behaviour (PR #274).
  - `gatk4_selectvariants` now passes its temp dir to GATK
  - `gatk4_mutect2` stops with an error when an index is given without its resource VCF
  - `gatk4_applybqsr`, `gatk4_getpileupsummaries`, `gatk4_selectvariants` and `gatk4_variantfiltration` stop with an error when `--reference_fai` or `--reference_dict` is given without `--reference`
  - Standardise argument groups and descriptions across components

* `gatk4/*`: Add `--lenient` to all components with GATK engine options, and `--read_validation_stringency` and `--inverted_read_filter` to the components that read BAM/CRAM files (PR #273).

* `gatk4/*`: Add missing arguments (PR #273).
  - Add `--keep_read_group`, `--sample`, `--library` and `--read_group_black_list` for the read filters that need them
  - `gatk4_applybqsr`, `gatk4_baserecalibrator`, `gatk4_getpileupsummaries`, `gatk4_haplotypecaller`: `--input` and `--read_index` can now be given more than once
  - `gatk4_haplotypecaller`: Add `--bam_output` (with `--create_bam_output` and `--bam_output_index`), `--bam_writer_type`, `--maximum_mapping_quality`, `--mapping_quality_threshold_for_genotyping`, `--do_not_run_physical_phasing`, `--force_call_filtered_alleles`, `--disable_tool_default_annotations`, `--max_mnp_distance`, `--population_callset` (with `--population_callset_index`), `--num_reference_samples_if_no_call`, `--use_posteriors_to_calculate_qual`, `--contamination_fraction_per_sample_file`, `--max_genotype_count`, `--denovo_depth_threshold` and `--denovo_parent_gq_threshold`
  - `gatk4_mutect2`: Add `--min_read_length`, `--max_read_length`, `--maximum_mapping_quality`, `--genotype_germline_sites_fraction`, `--enable_dynamic_read_disqualification_for_genotyping` and `--disable_tool_default_annotations`
  - `gatk4_getpileupsummaries`: Add `--maximum_mapping_quality`
  - `gatk4_combinegvcfs`: Add `--max_distance`, `--allow_old_rms_mapping_quality_annotation_data`, `--denovo_depth_threshold` and `--denovo_parent_gq_threshold`
  - `gatk4_genotypegvcfs`: Add `--allow_old_rms_mapping_quality_annotation_data`, `--denovo_depth_threshold`, `--denovo_parent_gq_threshold` and `--force_output_interval_strings`
  - `gatk4_selectvariants` and `gatk4_variantfiltration`: Add `--variant_output_filtering`

* `gatk4/*`: Fix argument descriptions (PR #273).
  - `gatk4_mutect2`: `--af_of_alleles_not_in_resource` uses a fixed value when it is negative, it is not derived from the data
  - `gatk4_applybqsr`: `--round_down_quantized` and `--quantize_quals` refer to the correct arguments
  - Add the missing defaults to the descriptions of several arguments

* `gatk4/*`: Use shared interval arguments in all GATK4 components that support intervals (PR #270).
  - `--intervals` and `--exclude_intervals` can now be given more than once and can be BED, interval_list or VCF files, with matching `--intervals_index` and `--exclude_intervals_index` arguments
  - Add `--interval_set_rule`, `--interval_merging_rule` and `--interval_exclusion_padding` arguments
  - `gatk4_variantfiltration` now supports intervals

* `gatk4/*`: Add `--interval_strings` and `--exclude_interval_strings` to give intervals as strings (PR #271).
  - They can be combined with the `--intervals` and `--exclude_intervals` files
  - `gatk4_genomicsdbimport` and `gatk4_getpileupsummaries` need at least one of `--intervals` or `--interval_strings`

* `minimap2/minimap2_index`: Add `--preset`, `--kmer_size`, `--window_size` and
  `--homopolymer_compressed` (PR #248). Previously every index was built with
  the default indexing parameters, so aligning against it with another preset
  (e.g. `map-hifi`, `asm5`, `sr`) fell back to those parameters with only a
  warning.

* `minimap2/minimap2_align`: Add `--output_index` to declare the BAM index as a
  tracked output (PR #248).

* `gatk4`: Update the citations of all GATK4 components (PR #266).
  All components cite recommended GATK book (Van der Auwera & O'Connor, 2020) and the paper that describes the tool, where there is one.

* `samtools/*`: Share metadata, engines, arguments and test helpers across the components (PR #321, PR #322, PR #323, PR #326).
  The shared files are in `src/samtools/utils/`. The general `samtools` test helpers moved from `src/gatk4/utils/test_helpers.sh` to `src/samtools/utils/test_helpers.sh`, which the GATK4 helpers source.

* `samtools/*`: Rewrite the tests to make their own test data, write only to `$meta_temp_dir` and check the output content (PR #324).

* `samtools/*`: Follow the contributing guide conventions for argument groups, scripts and `requirements` (PR #325).

* `samtools/*`: Move the samtools defaults from `default:` to the argument descriptions, and make the input file required in `samtools_faidx`, `samtools_flagstat` and `samtools_idxstats` (PR #328).

## BUG FIXES

* `star/star_align_reads`: fixed a `duplicate parameter "readFilesCommand"` error that occurred when `--read_files_command` was set while the input files were gzipped or bzipped. The component now only derives a read files command when the user did not provide one (PR #246).

* `minimap2/minimap2_align`: Update the engine image from minimap2 `2.17` /
  samtools `1.9` to minimap2 `2.30` / samtools `1.22.1` (PR #248). The image
  shipped minimap2 2.17 (2019), which rejected the `map-hifi` and `lr:hq`
  presets that the component documented as valid, making PacBio HiFi alignment
  impossible. This also brings `minimap2_align` onto the same minimap2 version
  as `minimap2_index`.

* `minimap2/minimap2_align`: Pass `-O bam` to `samtools sort`, so `--bam`
  always writes BAM (PR #248). `samtools sort` picks its output format from the
  file extension, so an `--output` ending in `.sam` produced plain SAM and the
  following `samtools index` failed.

* `minimap2/minimap2_align`: Pass `-m` to `samtools sort`, derived from
  `meta_memory_mb` as in `winnowmap_align` (PR #248). Without it, sort used its
  768M-per-thread default regardless of the memory allocation.

* `minimap2/minimap2_align`: Reject `--cigar_bam` without `--bam` and
  `--cigar_paf` with `--bam` instead of silently ignoring the flag (PR #248).

* `samtools/samtools_sort`: Pass `-@` and `-m` arguments to `samtools sort`, using `meta_cpus` and `meta_memory_mb` (PR #280).

* `samtools/samtools_sort`: Stop writing an undocumented SAM text copy of the output to `<output>.txt` (PR #280).

* `gatk4/*`: Add index arguments for all VCF inputs (PR #267).
  Previously the index of a `.vcf.gz` input was not staged, so GATK could not find it and the run failed.
  If no index is given, a bgzipped input is copied and indexed before the run.
  A plain `.vcf` input is copied and indexed only if GATK needs an index for it.

* `gatk4/gatk4_genomicsdbimport`: Stops with an error when `--header` is used with `--variant`, because GATK fails for this combination. (PR #267)

* `gatk4/gatk4_genomicsdbimport`: Add `--sample_name` to set the sample names of the `--variant` files (PR #268).
  `--sample_name` writes a sample name map for the staged `--variant` files.

* `samtools/*`: Fix arguments that were passed with the wrong flag or value (PR #330).
  - `samtools_view`: `--unmap`, `--fetch_pairs` and `--use_index` always failed
  - `samtools_collate`: `--reference`, `--no_pg`, `--input_fmt_option`, `--output_fmt` and `--output_fmt_option` were passed with the wrong flags
  - `samtools_stats`: `--input_fmt_option` and `--reference` were passed with flags that `samtools stats` does not have
  - `samtools_faidx`: `--reverse_complement` was passed as `--region-file`
  - `samtools_index`: `--min_shift` had no effect

* `samtools/samtools_fasta`, `samtools/samtools_fastq`, `samtools/samtools_view`: Flag arguments accept hexadecimal and octal values (PR #331).

* `samtools/samtools_view`: `--tag_file` now works, with the new `--tag_file_tag` (PR #331).

* `samtools/*`: Declare all files that samtools writes as outputs, so that the Nextflow runner publishes them (PR #332).
  - `samtools_fasta`, `samtools_fastq`: `--singleton`, `--index1` and `--index2`
  - `samtools_view`: `--output_unselected`
  - Output arguments that are set without the option that writes them are ignored, because the Nextflow runner gives every output argument a default path

* `samtools/samtools_fasta`, `samtools/samtools_fastq`: Fix the failure on the Nextflow runner when `--index_format` is not set, and the empty `--read1` and `--read2` files (PR #336).

* `samtools/*`: Do not write the `.fai` index of `--reference` next to the reference (PR #337).

* `samtools/*`: Fix a broken documentation link and a keyword typo, the `-0` alternative of `--output_reads_both`, and a `samtools_index` script that used a `--multiple` argument that does not exist (PR #325).

# biobox 0.5.0

## BREAKING CHANGES

* `cellranger_count`: updated to Cell Ranger v10. This drops support for the `SC3Pv3LT` chemistry (PR #240)

## NEW FUNCTIONALITY

* `gatk4`: Added components for the Genome Analysis Toolkit (GATK4), covering a full germline short-variant discovery pipeline (PR #226):
  - `gatk4/gatk4_createsequencedictionary`: Create a sequence dictionary (`.dict`) for a reference FASTA file.
  - `gatk4/gatk4_markduplicates`: Locate and tag duplicate reads in a BAM file.
  - `gatk4/gatk4_baserecalibrator`: Generate a base quality score recalibration (BQSR) table from known variant sites.
  - `gatk4/gatk4_applybqsr`: Apply a base quality score recalibration table to a BAM file.
  - `gatk4/gatk4_haplotypecaller`: Call germline SNVs and indels from a BAM file via local re-assembly of haplotypes.
  - `gatk4/gatk4_combinegvcfs`: Combine per-sample GVCFs into a single multi-sample GVCF.
  - `gatk4/gatk4_genomicsdbimport`: Import per-sample GVCFs into a GenomicsDB workspace for scalable joint genotyping.
  - `gatk4/gatk4_genotypegvcfs`: Perform joint genotyping on GVCFs, combined GVCFs, or a GenomicsDB workspace.
  - `gatk4/gatk4_variantfiltration`: Filter variant calls based on INFO and/or FORMAT annotations.
  - `gatk4/gatk4_selectvariants`: Select a subset of variants from a VCF based on various criteria.

* `minibwa`: Added components for minibwa, the successor to bwa-mem with native Hi-C and bisulfite sequencing alignment modes (PR #225, PR #235):
  - `minibwa/minibwa_index`: Build a minibwa reference index, optionally including a bisulfite (BS-seq) index
  - `minibwa/minibwa_map`: Align short, long, Hi-C or bisulfite reads to a minibwa index

* `mosdepth`: Add mosdepth, a fast BAM/CRAM depth-of-coverage calculator (PR #227)

* `tabix`: Add tabix, a generic indexer/query tool for BGZF block-compressed, position-sorted files (PR #228, PR #235):
  - `tabix/tabix_index`: Build a tabix (`.tbi`) or CSI (`.csi`) index for a BGZF-compressed file.
  - `tabix/tabix_query`: Query an indexed file by region, or list its chromosomes.

* `snpeff`: Add `snpeff_download`: Download a pre-built SnpEff reference genome database (PR #224)

* `winnowmap`: Long-read aligner optimised for repetitive genomic regions using weighted minimizers (PR #230):
  - `winnowmap/winnowmap_align`: Map long reads against a reference genome using Winnowmap with automatic or pre-computed meryl k-mer frequencies. Outputs SAM, or a coordinate-sorted BAM with a companion index (`--bam` / `--output_index`).


## MAJOR CHANGES

* `cellranger_mkref`: updated Cell Ranger to v10 (PR #240).

## MINOR CHANGES

* `bases2fastq`: Bump version to 2.4.0 (PR #221).

* `snpeff_ann`:
  - Bump snpEff from `5.2f` to `5.4c` and remove a config patch that is no longer needed (PR #222)
  - Add `--fastaprot_no_ref` argument (`-fastaProtNoRef`) to not add reference sequences to the output when `--fastaprot` is used (PR #222)
  - Rename argument `-no_hgvs` to `--no_hgvs` for consistency. `-no_hgvs` is kept as an alternative for backwards compatibility. (PR #222)
  - Move default arguments values to descriptions (PR #235)

* Bump `viash` to 0.9.7 (PR #238)

* `hisat2`: Bump HISAT2 from `2.2.2` to `2.2.3` (PR #241)

## BUG FIXES

* `bowtie2`: Fix `--index` of `bowtie2/bowtie2_align` and `bowtie2/bowtie2_inspect` (PR #233):
  * `--index` was a `string` holding the index filename prefix, so the index files were not mounted or staged when running with Docker or Nextflow.
    It is now a `file` pointing to the directory containing the index files (as produced by `bowtie2/bowtie2_build`), and the prefix is derived from the directory contents.
  * `bowtie2_inspect`: pass the index as the last argument, as documented. The `bowtie2-inspect` wrapper reads the index basename from the final argument to decide whether to run the small or the large binary,
    so passing it first made it always pick the small one and fail on a large (`.bt2l`) index.
  * `bowtie2_inspect`: setting `--large_index` now restricts the lookup to a large index and fails if the index directory does not contain one, instead of silently inspecting a small index.
  * A new `--index_prefix` argument selects the index to use by prefix, for directories that hold more than one.

* Fix `--index` in `bwa_aln`, `bwa_mem`, `bwa_sampe`, `bwa_samse` and `bwa_mem2_mem` (PR #233).
  The argument was documented as the index base name, but a base name is a shared prefix of the index files
  rather than a path, so there was no value that worked: passing the prefix was rejected because no such file
  exists, and passing one of the index files left the aligner unable to locate the others.
  Pointing it at the reference FASTA only appeared to work with the executable runner, which mounts the parent
  directory of an input file and so happened to bring the sibling index files along; under Nextflow, which
  stages just the named file, the index files were missing.
  `--index` now takes the directory holding the index files, matching the output of `bwa_index` and
  `bwa_mem2_index`, and the base name is derived from the directory contents.
  A new `--index_prefix` argument selects the index to use by base name, for directories that hold more than one.

* `snpeff_ann`: Fix and update arguments (PR #222):
  * Fix `--stats`/`-s`/`--htmlStats` to be `string` instead of `boolean_true` to prevent it swallowing the following argument when used.
    `--stats` now sets the name of the intermediate HTML summary file snpEff writes, use the existing `--summary` argument to specify the final output path.
  * Fix `--only_tr` which referenced an incorrect variable name and always passed an empty value to `-onlyTr` instead of the provided file
  * Fix `--csv_stats` and `--fastaprot` which were missing `direction: output` and so defaulted to `direction: input`, requiring the (not yet created) output file to already exist before running
  * Fix `--cancer_samples` and `--fastaprot` which appended a stray literal `]` character to the provided value, corrupting the file path passed to `-cancerSamples`/`-fastaProt`
  * Enforce that `--no-stats` cannot be set with `--summary`/`--genes` (PR #236)
  * Resolve the path passed to `--data_dir` in case it is a symlink (PR #239)

* `cellranger/cellranger_count`: fix `min_crispr_umi` argument (PR #240)

# biobox 0.4.2

## NEW FUNCTIONALITY

* `ensembl_vep`: Added Ensembl Variant Effect Predictor (VEP) support for variant annotation and filtering (PR #205):
  * `ensembl_vep/vep_install`: Install VEP cache data, FASTA files, and plugins for variant effect prediction.
  * `ensembl_vep/filter_vep`: Filter and post-process VEP output by consequence type, phenotype, clinical significance, and more.
  * `ensembl_vep/vep`: Determine the effect of variants on genes, transcripts, and protein sequences with comprehensive annotation options.

* `bwa_mem2`: Added support for bwa-mem2, an optimized replacement of bwa mem (PR #215):
  - `bwa_mem2/bwa_mem2_index`: Create BWA index files for reference genome alignment, to use with bwa-mem2 mem.
  - `bwa_mem2/bwa_mem2_mem`: BWA-MEM algorithm for sequence alignment supporting single-end and paired-end reads.

* `minimap2`: A versatile pairwise aligner for genomic and spliced nucleotide sequences (PR #213):
  - `minimap2/minimap2_index`: Provides fasta index required by minimap2 alignment.
  - `minimap2/minimap2_align`: Maps DNA or mRNA query sequences against a reference database.

* `rustqc`: Added support for RustQC, a Rust re-implementation of several established bioinformatics QC tools.

* `hisat2`: A graph-based alignment program for mapping RNA-seq reads to a reference genome. (PR #218)
  - `hisat2/hisat2_build`: Builds a HISAT2 index from a reference FASTA file.
  - `hisat2/hisat2_align`: Aligns RNA-seq reads to a reference genome using the HISAT2 aligner.

# MINOR CHANGES

* `bases2fastq`: Bump from `2.2.1` to `2.3.0` (PR #207)

* `cutadapt`: Add output compression support (PR #206)


# biobox 0.4.1

## MINOR CHANGES

* `falco`: Update falco to 1.2.5 (PR #201).

* `bases2fastq`: Bump from 2.2.0 to 2.2.1 (PR #202).

# biobox 0.4.0

## BREAKING CHANGES

* `fq_subsample` has been removed after its functionality was previously copied to `fq/fq_subsample`. Please use the latter instead. (PR #182).

* `snpeff` has been removed. Please use `snpeff/snpeff_ann` (which is a functional copy of `snpeff`) as this is the default subcommand when running this tool (PR #194)


## NEW FUNCTIONALITY

* `fq`: Added two new components for FASTQ file processing (PR #182):
  - `fq/fq_filter`: Filter FASTQ files based on record names or sequence patterns.
  - `fq/fq_generate`: Generate a random FASTQ file pair for testing and simulation purposes.

* `bwa`: Added BWA support for single-end and paired-end read alignment (PR #183).
  - `bwa/bwa_index`: Create BWA index files for reference genome alignment.
  - `bwa/bwa_mem`: BWA-MEM algorithm for sequence alignment supporting single-end and paired-end reads.
  - `bwa/bwa_aln`: BWA aln algorithm for aligning short sequence reads to a reference genome.
  - `bwa/bwa_samse`: BWA samse - generate single-end alignment in SAM format from BWA aln SAI files.
  - `bwa/bwa_sampe`: BWA sampe - generate paired-end alignment in SAM format from BWA aln SAI files.

* `bowtie2`: Add support for Bowtie2 alignment and indexing (PR #184).
  - `bowtie2/bowtie2_build`: Build Bowtie2 index files from reference sequences.
  - `bowtie2/bowtie2_align`: Align single-end and paired-end reads using Bowtie2.
  - `bowtie2/bowtie2_inspect`: Extract information from Bowtie2 index files.

* `bedtools`: Major expansion with 32 new components providing comprehensive genomic interval analysis (PR #188):
  - `bedtools/bedtools_annotate`: Annotate coverage based on overlaps with interval files
  - `bedtools/bedtools_bedpetobam`: Convert BEDPE to BAM format
  - `bedtools/bedtools_closest`: Find closest features between two interval files
  - `bedtools/bedtools_cluster`: Cluster nearby intervals
  - `bedtools/bedtools_complement`: Report intervals not covered by features
  - `bedtools/bedtools_coverage`: Compute coverage of features
  - `bedtools/bedtools_expand`: Expand blocked BED features
  - `bedtools/bedtools_fisher`: Compute Fisher's exact test for overlaps
  - `bedtools/bedtools_flank`: Create flanking intervals around features
  - `bedtools/bedtools_igv`: Create IGV batch scripts for visualization
  - `bedtools/bedtools_jaccard`: Compute Jaccard statistic between interval sets
  - `bedtools/bedtools_makewindows`: Make windows across genome or intervals
  - `bedtools/bedtools_map`: Map values from overlapping intervals
  - `bedtools/bedtools_maskfasta`: Mask FASTA sequences using intervals
  - `bedtools/bedtools_multicov`: Count coverage across multiple BAM files
  - `bedtools/bedtools_multiinter`: Identify common intervals across multiple files
  - `bedtools/bedtools_overlap`: Compute overlaps between paired-end reads and intervals
  - `bedtools/bedtools_pairtobed`: Find overlaps between paired-end reads and intervals
  - `bedtools/bedtools_pairtopair`: Find overlaps between paired-end read sets
  - `bedtools/bedtools_random`: Generate random intervals
  - `bedtools/bedtools_reldist`: Compute relative distances between features
  - `bedtools/bedtools_sample`: Sample random subsets of intervals
  - `bedtools/bedtools_shift`: Shift intervals by specified amounts
  - `bedtools/bedtools_shuffle`: Shuffle intervals while preserving size
  - `bedtools/bedtools_slop`: Extend intervals by specified amounts
  - `bedtools/bedtools_spacing`: Report spacing between intervals
  - `bedtools/bedtools_split`: Split BED12 features into individual intervals
  - `bedtools/bedtools_subtract`: Remove overlapping features
  - `bedtools/bedtools_summary`: Summarize interval statistics
  - `bedtools/bedtools_tag`: Tag BAM alignments with overlapping intervals
  - `bedtools/bedtools_unionbedg`: Combine multiple BEDGRAPH files
  - `bedtools/bedtools_window`: Find overlapping features within specified windows

* Developer tools: Added GitHub Copilot integration (PR #192):
  - `.github/copilot-instructions.md`: Complete coding assistant guide with biobox patterns, examples, and best practices
  - `.github/prompts/update-viash-component.prompt.md`: Step-by-step prompt for updating existing components
  - `.github/prompts/add-viash-component.prompt.md`: Comprehensive prompt for creating new components from scratch

## MAJOR CHANGES

* `bedtools`: Enhanced 11 existing bedtools components with improved functionality and standardized interfaces (PR #188):
  - `bedtools/bedtools_bamtobed`: Enhanced with additional output format options
  - `bedtools/bedtools_bamtofastq`: Improved paired-end read handling
  - `bedtools/bedtools_bed12tobed6`: Standardized parameter handling
  - `bedtools/bedtools_bedtobam`: Enhanced genome file support
  - `bedtools/bedtools_genomecov`: Added scale and split options
  - `bedtools/bedtools_getfasta`: Improved FASTA extraction features
  - `bedtools/bedtools_groupby`: Enhanced grouping and operation options
  - `bedtools/bedtools_intersect`: Expanded intersection mode support
  - `bedtools/bedtools_links`: Improved link generation functionality
  - `bedtools/bedtools_merge`: Enhanced merging options and distance parameters
  - `bedtools/bedtools_sort`: Standardized sorting options

* `bcftools`: Updated components to version 1.22 with comprehensive improvements including enhanced argument coverage, improved script patterns, biobox standard compliance, and comprehensive testing overhaul (PR #193):
  * `bcftools_annotate`: Added `--verbosity` parameter; updated to use `meta_cpus` instead of `--threads` parameter
  * `bcftools_concat`: Renamed `--compact_PS` to `--compact_ps`, `--min_PQ` to `--min_pq`; added `--rm_dups`, `--drop_genotypes`, `--verbosity`, `--write_index` parameters; updated to use `meta_cpus` instead of `--threads` parameter
  * `bcftools_norm`: Renamed `--remove_duplicates` to `--rm_dup`, added `--remove_duplicates_flag` as boolean alias; added `--exclude`, `--include`, `--gff_annot`, `--multi_overlaps`, `--sort`, `--verbosity`, `--write_index` parameters; updated to use `meta_cpus` instead of `--threads` parameter
  * `bcftools_sort`: Removed `--max_mem` and `--temp_dir` parameters (now use `meta_memory_mb` and `meta_temp_dir` respectively); added `--verbosity`, `--write_index` parameters
  * `bcftools_stats`: Renamed `--allele_frequency_bins` to `--af_bins`, `--allele_frequency_bins_file` removed, `--allele_frequency_tag` to `--af_tag`, `--fasta_reference` to `--fasta_ref`, `--split_by_ID` to `--split_by_id`, `--targets_overlaps` to `--targets_overlap`

## MINOR CHANGES

* `bases2fastq`: Updated component with comprehensive argument support and latest practices (PR #190).

* `arriba`: Updated to v2.5.0 and refactored script and tests based on latest contributing guidelines (PR #187).

* `snpeff` has been updated to version `5.2f` (PR #194)

# BUG FIXES

* Fix the `commands` property from components being overwritten by the global configuration (which only included `ps`) (PR #196).

## DOCUMENTATION

* Major restructuring of the documentation pages (PR #185):
  - `CONTRIBUTING.md`: Streamlined guide with detailed sections moved to dedicated docs/ guides.
  - `README.md`: Streamlined content to guide people towards what they need.
  - `docs/COMPONENT_DEVELOPMENT.md`: New comprehensive guide covering component creation process.
  - `docs/SCRIPT_DEVELOPMENT.md`: New detailed guide for script development best practices.
  - `docs/TESTING.md`: New comprehensive testing guide.
  - `docs/DOCKER_GUIDE.md`: New Docker and engine best practices guide.

* `.github/PULL_REQUEST_TEMPLATE.md`: Fixed repository references to point to correct biobox repository instead of base template (PR #185).

# biobox 0.3.2

## NEW FUNCTIONALITY

* `fq`:
  - `fq/fq_lint`: Validate FASTQ files for common issues (PR #179).
  - `fq/fq_subsample`: Sample a subset of records from single or paired FASTQ files (PR #179).

## MAJOR CHANGES

* `fq_subsample`: This component has been deprecated in favour of `fq/fq_subsample`, and will be removed in biobox 0.4.0 (PR #179).

## MINOR CHANGES

* Update README (PR #177).

* Update author information (PR #180, PR #200).

* `fastqc`: add `--outdir` argument (PR #181).

# biobox 0.3.1

## NEW FUNCTIONALITY

* `bcl_convert`: add `force` argument (PR #171).
* `cellranger/cellranger_count`: Align fastq files using Cell Ranger count (PR #163).

## MINOR CHANGES

* Replace the deprecated use of the meta variable `functionality_name` by just `name` (PR #174).

* Bump viash to `0.9.4` (PR #175).

## DOCUMENTATION

* Update README (PR #176).

# biobox 0.3.0

## NEW FUNCTIONALITY

* `agat`:
  - `agat/agat_convert_genscan2gff`: convert a genscan file into a GFF file (PR #100).
  - `agat/agat_sp_add_introns`: add intron features to gtf/gff file without intron features (PR #104).
  - `agat/agat_sp_filter_feature_from_kill_list`: remove features in a GFF file based on a kill list (PR #105).
  - `agat/agat_sp_merge_annotations`: merge different gff annotation files in one (PR #106).
  - `agat/agat_sp_statistics`: provides exhaustive statistics of a gft/gff file (PR #107).
  - `agat/agat_sq_stat_basic`: provide basic statistics of a gtf/gff file (PR #110).

* `bd_rhapsody/bd_rhapsody_sequence_analysis`: BD Rhapsody Sequence Analysis CWL pipeline (PR #96).

* `bedtools`:
   - `bedtools/bedtools_bamtobed`: Converts BAM alignments to BED6 or BEDPE format (PR #109).

* `rsem/rsem_calculate_expression`: Calculate expression levels (PR #93).

* `cellranger`:
  - `cellranger/cellranger_mkref`: Build a Cell Ranger-compatible reference folder from user-supplied genome FASTA and gene GTF files (PR #164).

* `rseqc`:
  - `rseqc/rseqc_inner_distance`: Calculate inner distance between read pairs (PR #159).
  - `rseqc/rseqc_inferexperiment`: Infer strandedness from sequencing reads (PR #158).
  - `rseqc/bam_stat`: Generate statistics from a bam file (PR #155).

* `nanoplot`: Plotting tool for long read sequencing data and alignments (PR #95).

* `sgedemux`: demultiplexing sequencing data generated on Singular Genomics' sequencing instruments (PR #166).

* `bases2fasta`: demultiplexing sequencing data generated by Element Biosciences instruments (PR #167).

## BUG FIXES

* `falco`: Fix a typo in the `--reverse_complement` argument (PR #157).

* `cutadapt`: Fix the the non-functional `action` parameter (PR #161).

* `bbmap_bbsplit`: Change argument type of `build` to `file` and add output argument `index` (PR #162).

* `kallisto/kallisto_index`: Fix command script to use `--threads` option (PR #162).

* `kallisto/kallisto_quant`: Change type of argument `output_dir` to `file` and add output argument `log` (PR #162).

* `rsem/rsem_calculate_expression`: Fix output handling (PR #162).

* `sortmerna`: Change type pf argument `aligned` to `file`; update docker image; accept more than two reference files (PR #162).

* `umi_tools/umi_tools_extract`: Remove `umi_discard_reads` option and change `log2stderr` to input argument (PR #162).

* `star/star_genome_generate`: Fix passing of optional sjdb parameters (PR #170).

## MINOR CHANGES

* `agat_convert_bed2gff`: change type of argument `inflate_off` from `boolean_false` to `boolean_true` (PR #160).

* `cutadapt`: change type of argument `no_indels` and `no_match_adapter_wildcards` from `boolean_false` to `boolean_true` (PR #160).

* Upgrade to Viash 0.9.0.

* `bbmap_bbsplit`: Move to namespace `bbmap` (PR #162).

# biobox 0.2.0

## BREAKING CHANGES

* `star/star_align_reads`: Change all arguments from `--camelCase` to `--snake_case` (PR #62).

* `star/star_genome_generate`: Change all arguments from `--camelCase` to `--snake_case` (PR #62).

## NEW FUNCTIONALITY

* `star/star_align_reads`: Add star solo related arguments (PR #62).

* `bd_rhapsody/bd_rhapsody_make_reference`: Create a reference for the BD Rhapsody pipeline (PR #75).

* `umitools/umitools_dedup`: Deduplicate reads based on the mapping co-ordinate and the UMI attached to the read (PR #54).

* `seqtk`:
  - `seqtk/seqtk_sample`: Subsamples sequences from FASTA/Q files (PR #68).
  - `seqtk/seqtk_subseq`: Extract the sequences (complete or subsequence) from the FASTA/FASTQ files
                based on a provided sequence IDs or region coordinates file (PR #85).

* `agat`:
  - `agat_convert_sp_gff2gtf`: convert any GTF/GFF file into a proper GTF file (PR #76).
  - `agat_convert_bed2gff`: convert bed file to gff format (PR #97).
  - `agat_convert_embl2gff`: convert an EMBL file into GFF format (PR #99).
  - `agat/agat_convert_sp_gff2gtf`: convert any GTF/GFF file into a proper GTF file (PR #76).
  - `agat/agat_convert_bed2gff`: convert bed file to gff format (PR #97).
  - `agat/agat_convert_mfannot2gff`: convert MFannot "masterfile" annotation to gff format (PR #112).
  - `agat/agat_convert_embl2gff`: convert an EMBL file into GFF format (PR #99).
  - `agat/agat_convert_sp_gff2tsv`: convert gtf/gff file into tabulated file (PR #102).
  - `agat/agat_convert_sp_gxf2gxf`: fixes and/or standardizes any GTF/GFF file into full sorted GTF/GFF file (PR #103).

* `bedtools`:
  - `bedtools/bedtools_intersect`: Allows one to screen for overlaps between two sets of genomic features (PR #94).
  - `bedtools/bedtools_sort`: Sorts a feature file (bed/gff/vcf) by chromosome and other criteria (PR #98).
  - `bedtools/bedtools_genomecov`: Compute the coverage of a feature file (bed/gff/vcf/bam) among a genome (PR #128).
  - `bedtools/bedtools_groupby`: Summarizes a dataset column based upon common column groupings. Akin to the SQL "group by" command (PR #123).
  - `bedtools/bedtools_merge`: Merges overlapping BED/GFF/VCF entries into a single interval (PR #118).
  - `bedtools/bedtools_bamtofastq`: Convert BAM alignments to FASTQ files (PR #101).
  - `bedtools/bedtools_bedtobam`: Converts genomic feature records (bed/gff/vcf) to BAM format (PR #111).
  - `bedtools/bedtools_bed12tobed6`: Converts BED12 files to BED6 files (PR #140).
  - `bedtools/bedtools_links`: Creates an HTML file with links to an instance of the UCSC Genome Browser for all features / intervals in a (bed/gff/vcf) file (PR #137).

* `qualimap/qualimap_rnaseq`: RNA-seq QC analysis using qualimap (PR #74).

* `rsem/rsem_prepare_reference`: Prepare transcript references for RSEM (PR #89).

* `bcftools`:
  - `bcftools/bcftools_concat`: Concatenate or combine VCF/BCF files (PR #145).
  - `bcftools/bcftools_norm`: Left-align and normalize indels, check if REF alleles match the reference, split multiallelic sites into multiple rows; recover multiallelics from multiple rows (PR #144).
  - `bcftools/bcftools_annotate`: Add or remove annotations from a VCF/BCF file (PR #143).
  - `bcftools/bcftools_stats`: Parses VCF or BCF and produces a txt stats file which can be plotted using plot-vcfstats (PR #142).
  - `bcftools/bcftools_sort`: Sorts BCF/VCF files by position and other criteria (PR #141).

* `fastqc`: High throughput sequence quality control analysis tool (PR #92).

* `sortmerna`: Local sequence alignment tool for mapping, clustering, and filtering rRNA from
  metatranscriptomic data (PR #146).

* `fq_subsample`: Sample a subset of records from single or paired FASTQ files (PR #147).

* `kallisto`:
    - `kallisto_index`: Create a kallisto index (PR #149).
    - `kallisto_quant`: Quantifying abundances of transcripts from RNA-Seq data, or more generally of target sequences using high-throughput sequencing reads (PR #152).

* `trimgalore`: Quality and adapter trimming for fastq files (PR #117).


## MINOR CHANGES

* `busco` components: update BUSCO to `5.7.1` (PR #72).

* Update CI to reusable workflow in `viash-io/viash-actions` (PR #86).

* Update several components in order to avoid duplicate code when using `unset` on boolean arguments (PR #133).

* Bump viash to `0.9.0-RC7` (PR #134)

## DOCUMENTATION

* Extend the contributing guidelines (PR #82):

  - Update format to Viash 0.9.

  - Descriptions should be formatted in markdown.

  - Add defaults to descriptions, not as a default of the argument.

  - Explain parameter expansion.

  - Mention that the contents of the output of components in tests should be checked.

* Add authorship to existing components (PR #88).

## BUG FIXES

* `pear`: fix component not exiting with the correct exitcode when PEAR fails (PR #70).

* `cutadapt`: fix `--par_quality_cutoff_r2` argument (PR #69).

* `cutadapt`: demultiplexing is now disabled by default. It can be re-enabled by using `demultiplex_mode` (PR #69).

* `multiqc`: update multiple separator to `;` (PR #81).


# biobox 0.1.0

## NEW FEATURES

* `arriba`: Detect gene fusions from RNA-seq data (PR #1).

* `fastp`: An ultra-fast all-in-one FASTQ preprocessor (PR #3).

* `busco`:
    - `busco/busco_run`: Assess genome assembly and annotation completeness with single copy orthologs (PR #6).
    - `busco/busco_list_datasets`: Lists available busco datasets (PR #18).
    - `busco/busco_download_datasets`: Download busco datasets (PR #19).

* `cutadapt`: Remove adapter sequences from high-throughput sequencing reads (PR #7).

* `featurecounts`: Assign sequence reads to genomic features (PR #11).

* `bgzip`: Add bgzip functionality to compress and decompress files (PR #13).

* `pear`: Paired-end read merger (PR #10).

* `lofreq/call`: Call variants from a BAM file (PR #17).

* `lofreq/indelqual`: Insert indel qualities into BAM file (PR #17).

* `multiqc`: Aggregate results from bioinformatics analyses across many samples into a single report (PR #42).

* `star`:
    - `star/star_align_reads`: Align reads to a reference genome (PR #22).
    - `star/star_genome_generate`: Generate a genome index for STAR alignment (PR #58).

* `gffread`: Validate, filter, convert and perform other operations on GFF files (PR #29).

* `salmon`:
    - `salmon/salmon_index`: Create a salmon index for the transcriptome to use Salmon in the mapping-based mode (PR #24).
    - `salmon/salmon_quant`: Transcript quantification from RNA-seq data (PR #24).

* `samtools`:
    - `samtools/samtools_flagstat`: Counts the number of alignments in SAM/BAM/CRAM files for each FLAG type (PR #31).
    - `samtools/samtools_idxstats`: Reports alignment summary statistics for a SAM/BAM/CRAM file (PR #32).
    - `samtools/samtools_index`: Index SAM/BAM/CRAM files (PR #35).
    - `samtools/samtools_sort`: Sort SAM/BAM/CRAM files (PR #36).
    - `samtools/samtools_stats`: Reports alignment summary statistics for a BAM file (PR #39).
    - `samtools/samtools_faidx`: Indexes FASTA files to enable random access to fasta and fastq files (PR #41).
    - `samtools/samtools_collate`: Shuffles and groups reads in SAM/BAM/CRAM files together by their names (PR #42).
    - `samtools/samtools_view`: Views and converts SAM/BAM/CRAM files (PR #48).
    - `samtools/samtools_fastq`: Converts a SAM/BAM/CRAM file to FASTQ (PR #52).
    - `samtools/samtools_fastq`: Converts a SAM/BAM/CRAM file to FASTA (PR #53).

* `umi_tools`:
    - `umi_tools/umi_tools_extract`: Flexible removal of UMI sequences from fastq reads (PR #71).
    - `umi_tools/umi_tools_prepareforrsem`: Fix paired-end reads in name sorted BAM file to prepare for RSEM (PR #148).

* `falco`: A C++ drop-in replacement of FastQC to assess the quality of sequence read data (PR #43).

* `bedtools`:
    - `bedtools_getfasta`: extract sequences from a FASTA file for each of the
                           intervals defined in a BED/GFF/VCF file (PR #59).

* `bbmap`:
    - `bbmap_bbsplit`: Split sequencing reads by mapping them to multiple references simultaneously (PR #138).


## MINOR CHANGES

* Uniformize component metadata (PR #23).

* Update to Viash 0.8.5 (PR #25).

* Update to Viash 0.9.0-RC3 (PR #51).

* Update to Viash 0.9.0-RC6 (PR #63).

* Switch to viash-hub/toolbox actions (PR #64).

## DOCUMENTATION

* Update README (PR #64).

## BUG FIXES

* Add escaping character before leading hashtag in the description field of the config file (PR #50).

* Format URL in biobase/bcl_convert description (PR #55).
