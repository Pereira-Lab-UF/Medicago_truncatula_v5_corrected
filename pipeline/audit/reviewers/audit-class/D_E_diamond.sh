#!/bin/bash
# Test D (legume conservation) and E(i) (Arabidopsis coverage): DIAMOND searches, run under the heavy lock.
set -euo pipefail
S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
A=$S/audit/audit-class; DM=$A/data/dmnd; mkdir -p $DM
R19P=$S/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/fasta/MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta
V5CP=$S/v5c/bundle/MtrunA17r5.0c_bundle/sequences/MtrunA17r5.0c.proteins.primary.faa.gz
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
for sp in gmax carietinum pvulgaris; do
  [ -s $DM/$sp.dmnd ] || diamond makedb --in $A/dl/$sp/$sp.fasta.gz -d $DM/$sp --threads 2 --quiet
  [ -s $A/data/r19_vs_$sp.tsv ] || diamond blastp -q $R19P -d $DM/$sp -o $A/data/r19_vs_$sp.tsv --more-sensitive -e 1e-5 -k 5 --threads 2 --quiet --outfmt $FMT
  echo "$sp done $(date)"
done
[ -s $DM/r19.dmnd ] || diamond makedb --in $R19P -d $DM/r19 --threads 2 --quiet
[ -s $DM/v5c.dmnd ] || diamond makedb --in $V5CP -d $DM/v5c --threads 2 --quiet
[ -s $A/data/ath_vs_r19.tsv ] || diamond blastp -q $S/src/uniprot/ath.fasta.gz -d $DM/r19 -o $A/data/ath_vs_r19.tsv --more-sensitive -e 1e-5 -k 5 --threads 2 --quiet --outfmt $FMT
[ -s $A/data/ath_vs_v5c.tsv ] || diamond blastp -q $S/src/uniprot/ath.fasta.gz -d $DM/v5c -o $A/data/ath_vs_v5c.tsv --more-sensitive -e 1e-5 -k 5 --threads 2 --quiet --outfmt $FMT
echo "all done $(date)"
