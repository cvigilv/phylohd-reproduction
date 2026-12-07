#!/usr/bin/env bash

# Create directory for SILVA data
ROOT=$(git rev-parse --show-toplevel)
mkdir -p "$ROOT/data/raw/"
mkdir -p "$ROOT/data/processed/"

cd "$ROOT/data/raw/" || exit

# Download SSU files
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/taxonomy/ncbi/tax_ncbi-species_ssu_ref_nr99_138.2.txt.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/taxonomy/ncbi/taxmap_ncbi_ssu_ref_nr99_138.2.txt.gz

# Download LSU files
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/taxonomy/ncbi/tax_ncbi-species_lsu_ref_nr99_138.2.txt.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/taxonomy/ncbi/taxmap_ncbi_lsu_ref_nr99_138.2.txt.gz

# Decompress all files
gunzip ./*.gz

ls -lh
