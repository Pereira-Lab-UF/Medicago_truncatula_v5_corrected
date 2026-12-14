#!/bin/bash
# light version (247 queries, 1 thread, small blocks, < 2 GB RAM): run outside the heavy lock
set -euo pipefail
A=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/audit-merge; S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"
for db in ath sprot; do
  diamond blastp -q $A/dmnd/e_query.faa -d $S/work/dmnd/$db.dmnd --more-sensitive -e 1e-5 -k 10 --max-hsps 0 --threads 1 -b 0.4 -c 4 --outfmt $F -o $A/dmnd/e_$db.tsv 2> $A/dmnd/e_$db.log
done
diamond blastp -q $A/dmnd/e_query.faa -d $A/dmnd/refseq --more-sensitive -e 1e-10 -k 10 --max-hsps 1 --threads 1 -b 0.4 -c 4 --outfmt $F -o $A/dmnd/e_refseq.tsv 2> $A/dmnd/e_refseq.log
echo E_DONE
