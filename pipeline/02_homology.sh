#!/bin/bash
# Homology searches of all v5 proteins (DIAMOND, --more-sensitive).
# Usage: 02_homology.sh <src_dir> <work_dir> [threads]
set -euo pipefail
SRC=$1; WORK=$2; T=${3:-4}
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen stitle"
cd "$WORK"
mkdir -p dmnd

mk() {  # mk <name> <fasta>
  [ -s "dmnd/$1.dmnd" ] || diamond makedb --in "$2" -d "dmnd/$1" --threads "$T" --quiet
}
run() {  # run <name> <max_targets>
  [ -s "hits_$1.tsv" ] || diamond blastp -q proteins.faa -d "dmnd/$1" -o "hits_$1.tsv" --more-sensitive \
      -e 1e-5 -k "$2" --threads "$T" --outfmt $FMT --quiet
}

# UniProtKB/Swiss-Prot (reviewed, literature-curated)
mk sprot "$SRC/uniprot/uniprot_sprot.fasta.gz";               run sprot 10
# Arabidopsis thaliana reference proteome (UniProt UP000006548; TAIR gene symbols)
mk ath "$SRC/uniprot/ath.fasta.gz";                           run ath 5
# NCBI RefSeq Gnomon models on the same assembly (GCF_003473485.1-RS_2025_04)
mk ncbi "$SRC/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz"; run ncbi 3
# PlantTFDB v5 transcription factors (165 species)
mk planttfdb "$SRC/planttfdb/PlantTFDB-all_TF_pep.fas.gz";    run planttfdb 10
