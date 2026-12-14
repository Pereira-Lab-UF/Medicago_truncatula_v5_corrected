#!/bin/bash
# E(ii): BUSCO-style completeness (embryophyta_odb10 HMMs) for r1.9 proteins and v5c primary proteins; run under the lock.
set -euo pipefail
S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
A=$S/audit/audit-class; L=$A/dl/busco/embryophyta_odb10
( sed 's/^>/>r19|/' $S/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/fasta/MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta | cut -d' ' -f1 | tr -d '*'
  zcat $S/v5c/bundle/MtrunA17r5.0c_bundle/sequences/MtrunA17r5.0c.proteins.primary.faa.gz | sed 's/^>[^ ]* gene=\(.*\)$/>v5c|\1/' | tr -d '*' ) > $A/data/busco_query.faa
cat $L/hmms/*.hmm | hmmsearch --cpu 2 -E 1e-3 --domE 1e-3 --noali -o /dev/null --tblout $A/data/busco.tbl --domtblout $A/data/busco.domtbl - $A/data/busco_query.faa
echo "busco hmmsearch done $(date)"
