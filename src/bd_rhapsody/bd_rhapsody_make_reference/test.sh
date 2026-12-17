#!/bin/bash

set -e

#############################################
# helper functions
assert_file_exists() {
  [ -f "$1" ] || { echo "File '$1' does not exist" && exit 1; }
}
assert_file_doesnt_exist() {
  [ ! -f "$1" ] || { echo "File '$1' exists but shouldn't" && exit 1; }
}
assert_file_empty() {
  [ ! -s "$1" ] || { echo "File '$1' is not empty but should be" && exit 1; }
}
assert_file_not_empty() {
  [ -s "$1" ] || { echo "File '$1' is empty but shouldn't be" && exit 1; }
}
assert_file_contains() {
  grep -q "$2" "$1" || { echo "File '$1' does not contain '$2'" && exit 1; }
}
assert_file_not_contains() {
  ! grep -q "$2" "$1" || { echo "File '$1' contains '$2' but shouldn't" && exit 1; }
}
assert_dir_doesnt_exist() {
  [ ! -d "$1" ] || { echo "Directory '$1' exists but shouldn't" && exit 1; }
}
#############################################

in_fa="$meta_resources_dir/test_data/reference_small.fa"
in_gtf="$meta_resources_dir/test_data/reference_small.gtf"

echo "#############################################"
echo "> Simple run"

mkdir simple_run
cd simple_run

out_tar="myreference.tar.gz"

echo "> Running $meta_name."
$meta_executable \
  --genome_fasta "$in_fa" \
  --gtf "$in_gtf" \
  --reference_archive "$out_tar" \
  --extra_star_params "--genomeSAindexNbases 6" \
  ---cpus 2

exit_code=$?
[[ $exit_code != 0 ]] && echo "Non zero exit code: $exit_code" && exit 1

assert_file_exists "$out_tar"
assert_file_not_empty "$out_tar"

echo ">> Checking whether output contains the expected files"
tar -xvf "$out_tar" > /dev/null
assert_file_exists "BD_Rhapsody_Reference_Files/star_index/genomeParameters.txt"
assert_file_exists "BD_Rhapsody_Reference_Files/bwa-mem2_index/reference_small.ann"
assert_file_exists "BD_Rhapsody_Reference_Files/reference_small-processed.gtf"
assert_file_exists "BD_Rhapsody_Reference_Files/mitochondrial_contigs.txt"
assert_file_contains "BD_Rhapsody_Reference_Files/reference_small-processed.gtf" "chr1.*HAVANA.*ENSG00000243485"
assert_file_contains "BD_Rhapsody_Reference_Files/mitochondrial_contigs.txt" 'chrMT'

cd ..

echo "#############################################"
echo "> Run with compressed files without extension, extra sequences and motifs"

mkdir all_inputs
cd all_inputs

gzip -c "$in_fa" > genome
gzip -c "$in_gtf" > annotation
cat > transgene.fa <<EOF
>my_transgene
ACGTTGCAAGCTTGGATCCTAGCATCGATTACGGCATGCATCGGATATCGCGTTAACCGGTACCTGAGT
EOF
cat > motif.txt <<EOF
>MA0004.1	Arnt
A  [     4     19      0      0      0      0 ]
C  [    16      0     20      0      0      0 ]
G  [     0      1      0     20      0     20 ]
T  [     0      0      0      0     20      0 ]
EOF

echo "> Running $meta_name."
$meta_executable \
  --genome_fasta genome \
  --gtf annotation \
  --extra_sequences transgene.fa \
  --transcription_factor_motif_pfm motif.txt \
  --mitochondrial_contigs "my_mito;other_mito" \
  --reference_archive "output/myreference.tar.gz" \
  --extra_star_params "--genomeSAindexNbases 6" \
  ---cpus 2

assert_file_not_empty "output/myreference.tar.gz"

echo ">> Checking whether output contains the expected files"
tar -xvf "output/myreference.tar.gz" > /dev/null
ref_dir="BD_Rhapsody_Reference_Files"
assert_file_exists "$ref_dir/star_index/genomeParameters.txt"
assert_file_contains "$ref_dir/star_index/chrName.txt" "my_transgene"
assert_file_contains "$ref_dir/annotation-transgene-processed.gtf" "my_transgene"
assert_file_contains "$ref_dir/motif.pfm" "MA0004.1"
assert_file_contains "$ref_dir/mitochondrial_contigs.txt" "my_mito"
assert_file_contains "$ref_dir/mitochondrial_contigs.txt" "other_mito"
assert_file_not_contains "$ref_dir/mitochondrial_contigs.txt" "chrMT"

cd ..

echo "#############################################"
echo "> Run with --wta_only_index"

mkdir wta_only
cd wta_only

echo "> Running $meta_name."
$meta_executable \
  --genome_fasta "$in_fa" \
  --gtf "$in_gtf" \
  --reference_archive "myreference.tar.gz" \
  --extra_star_params "--genomeSAindexNbases 6" \
  --wta_only_index \
  ---cpus 2

assert_file_not_empty "myreference.tar.gz"

echo ">> Checking whether output only contains the WTA index"
tar -xvf "myreference.tar.gz" > /dev/null
assert_file_exists "$ref_dir/star_index/genomeParameters.txt"
assert_file_exists "$ref_dir/reference_small-processed.gtf"
assert_dir_doesnt_exist "$ref_dir/bwa-mem2_index"
assert_file_doesnt_exist "$ref_dir/mitochondrial_contigs.txt"

cd ..

echo "#############################################"

echo "> Tests succeeded!"
