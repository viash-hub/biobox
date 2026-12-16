#!/bin/bash

## VIASH START
## VIASH END

set -eo pipefail

source "$meta_resources_dir/test_helpers.sh"
setup_test_env

log "Starting tests for $meta_name"

test_dir="$meta_temp_dir/test_data"
mkdir -p "$test_dir"

#############################################
# Build a minimal Kraken2 database
#############################################

# Taxonomy: root (1) with Bacteria (2) and Viruses (3)
db_dir="$test_dir/db"
mkdir -p "$db_dir/taxonomy"

printf '1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tsuperkingdom\t|\n3\t|\t1\t|\tsuperkingdom\t|\n' \
  > "$db_dir/taxonomy/nodes.dmp"
printf '1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tBacteria\t|\t\t|\tscientific name\t|\n3\t|\tViruses\t|\t\t|\tscientific name\t|\n' \
  > "$db_dir/taxonomy/names.dmp"

# Random, non-repetitive sequences: kraken2-build masks low-complexity regions,
# so repeats such as ATCGATCG... would leave every read unclassified.
seq1="TGCGTCCATCAACACGTCGGATAACGGACTACCCTATCCGGCTACCGCGAATTCTCAGGCGGTTAGAAACTGTTTCACTTGTTGCTACCGTACGTCCAGCCCACATGCCCAACTGGGTAACTAGCAATAGAGACACAGGGATGGGCCCACGCATAGTACATGTATTCAGTGTGCCCGTTGCGACCAACCGGCCCCACGATGTGCAATGATCCGCTTCTCGGAATGCTTAAGTACAAGATGTAACCTCGTTCCTCACTAATCTGCCTGATCTTCTCGGTCCGTTGAAAACCTTAGAGCTGC"
seq2="TGGAGTCCACGGCACGCTAGAATATCGGTTTTCGTTCACGGAATACCGAGAAGTAGCTCCGCATTTTCAATTAAGACATGGTGCTTAAGGGATGATGTATTTGATCCCCATAAGGTCGAAAGAACCTAATAATTCTAGCGTAGTGAGATTATCCTTGTATGAAGTCCATTGTTCGGGCGCATCGACCTACGTGGGCAAGTTATGGCAAGTGTGACTCTGGCCGTTAAAAGATTTGGATGTGCTCCAATAGGCTAATCCTCATCATTGTGCTCTGGATGATCTCCTGCCTCTACAAATTAG"
seq3="CGCGCCTGACCCAAGATACCCCGGAGCTCTGTCACGCACGCGTGTGTTGAAAGGGGCACTTAGACTTTAACGTACGGAGCAGCTCACGATGTACACCTCCAGAATCTGGCTGTCGACTTGTCCTGGCTCTCGCCGCTCTCGTACCGGTGCCCTTCGCTCGGTCACTCCCCGTCTCGCACACTCAGTTTGAGCATCGTTTAACAGAGCGGTGAGACAAAATCGACGCTGAGTCAATCGCACAGGGTTTTTAGCTGGGAGAACAGGACTTTTATGTGGGGGGGATCTGTAAACGATAACAAA"

# The kraken:taxid header tag assigns each sequence to a taxon without an
# accession map.
cat > "$test_dir/library.fna" <<FASTA
>seq1|kraken:taxid|2
$seq1
>seq2|kraken:taxid|2
$seq2
>seq3|kraken:taxid|3
$seq3
FASTA

log "Building test database"
kraken2-build --add-to-library "$test_dir/library.fna" --db "$db_dir"
kraken2-build --build --db "$db_dir" --threads 1
check_file_exists "$db_dir/hash.k2d" "database hash table"
check_file_exists "$db_dir/opts.k2d" "database options"
check_file_exists "$db_dir/taxo.k2d" "database taxonomy"

#############################################
# Test reads
#############################################

qual=$(printf '%*s' 100 "" | tr ' ' 'I')
n_read=$(printf '%*s' 100 "" | tr ' ' 'N')

# read1 comes from Bacteria, read3 from Viruses, read_n has no information
cat > "$test_dir/reads.fastq" <<FASTQ
@read1
${seq1:0:100}
+
$qual
@read3
${seq3:100:100}
+
$qual
@read_n
$n_read
+
$qual
FASTQ

cat > "$test_dir/reads_1.fastq" <<FASTQ
@pair1/1
${seq2:0:100}
+
$qual
FASTQ

cat > "$test_dir/reads_2.fastq" <<FASTQ
@pair1/2
${seq2:200:100}
+
$qual
FASTQ

#############################################
# TEST 1: single-end classification with report
#############################################
log "TEST 1: single-end classification with --report"
"$meta_executable" \
  --db "$db_dir" \
  --reads "$test_dir/reads.fastq" \
  --output "$meta_temp_dir/test1.kraken" \
  --report "$meta_temp_dir/test1_report.txt"

check_file_matches_regex "$meta_temp_dir/test1.kraken" $'^C\tread1\t2\t' "read1 classified as Bacteria"
check_file_matches_regex "$meta_temp_dir/test1.kraken" $'^C\tread3\t3\t' "read3 classified as Viruses"
check_file_matches_regex "$meta_temp_dir/test1.kraken" $'^U\tread_n\t0\t' "read_n unclassified"
check_file_line_count "$meta_temp_dir/test1.kraken" 3 "per-read output"
check_file_matches_regex "$meta_temp_dir/test1_report.txt" $'\tD\t2\t +Bacteria$' "report Bacteria line"
check_file_matches_regex "$meta_temp_dir/test1_report.txt" $'\tD\t3\t +Viruses$' "report Viruses line"
check_file_matches_regex "$meta_temp_dir/test1_report.txt" $'\tU\t0\tunclassified$' "report unclassified line"

#############################################
# TEST 2: --use_names
#############################################
log "TEST 2: scientific names with --use_names"
"$meta_executable" \
  --db "$db_dir" \
  --reads "$test_dir/reads.fastq" \
  --output "$meta_temp_dir/test2.kraken" \
  --use_names

check_file_contains "$meta_temp_dir/test2.kraken" "Bacteria (taxid 2)" "per-read output"
check_file_contains "$meta_temp_dir/test2.kraken" "Viruses (taxid 3)" "per-read output"

#############################################
# TEST 3: classified and unclassified reads written to files
#############################################
log "TEST 3: --classified_out and --unclassified_out"
"$meta_executable" \
  --db "$db_dir" \
  --reads "$test_dir/reads.fastq" \
  --output "$meta_temp_dir/test3.kraken" \
  --classified_out "$meta_temp_dir/test3_classified*.fastq" \
  --unclassified_out "$meta_temp_dir/test3_unclassified*.fastq"

check_file_contains "$meta_temp_dir/test3_classified.fastq" "@read1" "classified reads"
check_file_contains "$meta_temp_dir/test3_classified.fastq" "@read3" "classified reads"
check_file_not_contains "$meta_temp_dir/test3_classified.fastq" "@read_n" "classified reads"
check_file_contains "$meta_temp_dir/test3_unclassified.fastq" "@read_n" "unclassified reads"
check_file_line_count "$meta_temp_dir/test3_unclassified.fastq" 4 "unclassified reads"

#############################################
# TEST 4: paired-end reads
#############################################
log "TEST 4: paired-end classification with --paired"
"$meta_executable" \
  --db "$db_dir" \
  --reads "$test_dir/reads_1.fastq;$test_dir/reads_2.fastq" \
  --paired \
  --output "$meta_temp_dir/test4.kraken" \
  --classified_out "$meta_temp_dir/test4_classified*.fastq"

check_file_matches_regex "$meta_temp_dir/test4.kraken" $'^C\tpair1\t2\t100\\|100\t' "pair1 classified as Bacteria"
check_file_line_count "$meta_temp_dir/test4.kraken" 1 "paired output"
check_file_contains "$meta_temp_dir/test4_classified_1.fastq" "@pair1" "classified mate 1"
check_file_contains "$meta_temp_dir/test4_classified_2.fastq" "@pair1" "classified mate 2"

#############################################
# TEST 5: gzipped input with classification options
#############################################
log "TEST 5: gzipped input with --gzip_compressed, --confidence and --quick"
gzip -c "$test_dir/reads.fastq" > "$test_dir/reads.fastq.gz"
"$meta_executable" \
  --db "$db_dir" \
  --reads "$test_dir/reads.fastq.gz" \
  --gzip_compressed \
  --confidence 0.5 \
  --quick \
  --minimum_hit_groups 1 \
  --output "$meta_temp_dir/test5.kraken"

check_file_matches_regex "$meta_temp_dir/test5.kraken" $'^C\tread1\t2\t' "read1 classified as Bacteria"
check_file_matches_regex "$meta_temp_dir/test5.kraken" $'^U\tread_n\t0\t' "read_n unclassified"

print_test_summary "All kraken2 tests"
