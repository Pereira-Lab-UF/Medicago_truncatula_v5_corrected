#!/bin/bash
# audit-tf: reproduce every number in REPORT.md (run from any directory; Python with -I as required).
# S = scratchpad data directory, R = repository (read-only), A = this audit directory.
set -euo pipefail
S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
R=/home/user/Medicago_truncatula_v5_fix_gene_description
A=$S/audit/audit-tf
F=$S/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation
P="python3 -I"
cd /tmp

# 0. Compact copy of the raw INRAE InterProScan 5 r87 output (Pfam/SMART/PROSITE/CDD/PANTHER/...; MobiDB, PRINTS,
#    Coils, TM and signal peptides dropped). Per-database counts equal INRAE's own stats file.
cut -f1,3,4,5,6,7,8,9,12,13 $F/sources/iprscan/MtrunA17r5.0-ANR-EGN-r1.9.iprscan.87.0.tsv \
  | grep -v -P '\t(MobiDBLite|PRINTS|Coils|TMHMM|Phobius|SignalP_EUK|SignalP_GRAM_NEGATIVE|SignalP_GRAM_POSITIVE)\t' \
  | gzip -4 > $A/out/ipr87_compact.tsv.gz

# A. Precedence and provenance of PRODUCT (raw INRAE release only)
$P $A/scripts/a2_provenance.py $F              # REGULATOR/REGULATOR_TYPE come from PlantTFcat (iTAK if no PlantTFcat call); PRODUCT template
$P $A/scripts/a6_precedence_final.py $F $A/out # label vs curated / UniProt / E2P2 / kinase / InterPro (3,268/3,268 etc.)
$P $A/scripts/a4_counts.py $F $R/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz $A/out   # 3,458 and 1,383; wording / tool classes
#    two worked examples: rows from every source
for g in MtrunA17_Chr4g0030951 MtrunA17_Chr5g0424971; do
  grep -P "^$g\t" $F/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv
  grep -P "\t$g\t" $F/sources/PlantTFcat/*.txt || true; grep -P "^$g\t" $F/sources/iTAK/*.txt || true
  grep -P "^$g\t" $F/sources/uniprot/*.besthit || true; grep -P "^$g\t" $F/sources/blast2go/*.b2g.tsv | cut -c1-200 || true
  $P $A/scripts/b3_show.py $A/scripts $A/out $g Pfam,SMART,ProSiteProfiles,ProSitePatterns,PANTHER,CDD,SUPERFAMILY
done

# B. Composition of the 1,383 from raw domains; PlantTFDB Mtr membership
$P $A/scripts/a5_ptfc_fams.py $F $A/out        # PlantTFcat class per family; triggering IPR accessions
$P $A/scripts/b1_arch.py $A/scripts $A/out     # Pfam architectures per family
$P $A/scripts/b2_classify.py $A/scripts $A/out $S   # sub-group buckets; 23 in PlantTFDB Mtr list
$P $A/scripts/b5_biocat.py $A/scripts $A/out   # broad categories (transcription-related vs unrelated) -> out/the_1383_biocat.tsv
$P $A/scripts/b4_otherfams.py $A/out           # families outside the five headline groups

# C. Blind samples (seed 20261111), own BLAST (NCBI blastp, Swiss-Prot 2026_03 BLAST DB + Arabidopsis UP000006548), cards, comparison
$P $A/scripts/c0_samples.py $R/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz $F $A/out
# (query.faa / query2.faa built with c1_extract_fasta.py; BLAST: blast/run_blast.sh (Arabidopsis part), blast/run_sprot_1t.sh, blast/run2.sh)
for s in S1_notTF_1383 S2_TFlabel_confirmed S3_projectTF_not_published S4_E2P2_unsupported S5_curated_contradicted; do
  $P $A/scripts/c3_compact.py $A/scripts $A $s > $A/out/cards_${s}_compact.txt
done
$P $A/scripts/c3_compact.py $A/scripts $A S6_placeholder_assigned $A/blast/sprot2.tsv $A/blast/ath2.tsv > $A/out/cards_S6_compact.txt
# judgements were written by hand from the cards into judgements/S1..S6_my_calls.tsv BEFORE reading project rationales
$P $A/scripts/c4_compare.py $A $R              # agreement + Wilson CIs + disagreements (rationales read only here)

# D. Curated names
$P $A/scripts/d2_legoo.py $S/src/inrae/Mt_gene_Acronyms_IDs_latest.xlsx $A/out $F   # LeGOO rows for the 42, all MtFIE rows
$P $A/scripts/d3_mt4check.py $A/scripts $S $A  # v5 protein vs UniProt protein of the LeGOO Mt4 ID; INRAE v5<->Mt4 mapping

# E. Benchmarks
$P $A/scripts/e1_tf_benchmark.py $A/scripts $S $R   # TF precision/recall, pre/post review, strict comparators
$P $A/scripts/e2_refseq_benchmark.py $S $R          # RefSeq agreement splits

# F. False negatives / positives, NF-Y
$P $A/scripts/f1_fn_fp.py $A/scripts $S $R
$P $A/scripts/f2_nfy.py $A/scripts $S $R

# Claim 6
$P $A/scripts/g1_placeholders.py $R $A
