#!/bin/bash
# DIAMOND searches for the audit (run under the shared heavy-job lock, 2 threads)
set -euo pipefail
A=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/audit-merge; S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"
# piece vs piece (small)
diamond blastp -q $A/out/piece_prot.faa -d $A/dmnd/pieces --more-sensitive -e 1e-5 -k 200 --max-hsps 1 --threads 2 --outfmt $F -o $A/dmnd/pieces_self.tsv 2> $A/dmnd/pieces_self.log
# Mt4.0 and RefSeq (near-identical searches)
diamond blastp -q $A/dmnd/query.faa -d $A/dmnd/mt4 --more-sensitive -e 1e-10 -k 10 --max-hsps 1 --threads 2 --outfmt $F -o $A/dmnd/q_mt4.tsv 2> $A/dmnd/q_mt4.log
diamond blastp -q $A/dmnd/query.faa -d $A/dmnd/refseq --more-sensitive -e 1e-10 -k 10 --max-hsps 1 --threads 2 --outfmt $F -o $A/dmnd/q_refseq.tsv 2> $A/dmnd/q_refseq.log
# homologs: Swiss-Prot and Arabidopsis, all HSPs per target
diamond blastp -q $A/dmnd/query.faa -d $S/work/dmnd/ath.dmnd --more-sensitive -e 1e-5 -k 25 --max-hsps 0 --threads 2 --outfmt $F -o $A/dmnd/q_ath.tsv 2> $A/dmnd/q_ath.log
diamond blastp -q $A/dmnd/query.faa -d $S/work/dmnd/sprot.dmnd --more-sensitive -e 1e-5 -k 25 --max-hsps 0 --threads 2 --outfmt $F -o $A/dmnd/q_sprot.tsv 2> $A/dmnd/q_sprot.log
echo DMND_DONE
