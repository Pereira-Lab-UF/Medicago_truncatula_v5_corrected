#!/bin/bash
# Gene models and descriptions for M. truncatula A17 T2T v6.0 (EviAnn models + v5 labels).
# Usage: run_t2t.sh <data_dir> <results_dir> [threads]
#   <data_dir> is the directory used by ../run_all.sh (src/, work/ with the v5 evidence, review/);
#   tools: diamond, minimap2, miniprot, gffread, liftoff on PATH.
set -euo pipefail
D=$1; RES=$2; T=${3:-4}
P=$(cd "$(dirname "$0")/.." && pwd); Q=$P/t2t
SRC=$D/src; W5=$D/work; X=$D/t2t; W=$X/work; MP=$X/mp
mkdir -p "$SRC/t2t" "$X" "$W" "$MP" "$RES"

# --- figshare 29665022 v3 (A17 files only)
( cd "$SRC/t2t"
  while read -r id name; do [ -s "$name" ] || curl -sSL --retry 5 -o "$name" "https://ndownloader.figshare.com/files/$id"; done <<LIST
57580315 A17_T2T.v6.0.fa.gff.zip
57580531 A17_T2T.v6.0.gff3.zip
56630870 A17_T2T.v6.0.fa
LIST
  mkdir -p x && for z in A17_T2T.v6.0.fa.gff.zip A17_T2T.v6.0.gff3.zip; do unzip -oq "$z" -d x; done )
G=$SRC/t2t/A17_T2T.v6.0.fa; EV=$SRC/t2t/x/A17_T2T.v6.0.fa.gff; BR=$SRC/t2t/x/A17_T2T.v6.0.gff3
V5G=$SRC/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta
[ -s "$V5G" ] || unzip -oq -j "$SRC/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip" '*/fasta/MtrunA17r5.0-20161119-ANR.genome.fasta' -d "$SRC/inrae/"

# --- v5 gene models onto v6 (input: the v5 GFF3 with corrected descriptions)
zcat "$RES/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz" > "$X/v5_r19.gff3"
[ -s "$X/liftoff/v5_on_v6.gff3_polished" ] || liftoff -g "$X/v5_r19.gff3" -o "$X/liftoff/v5_on_v6.gff3" -u "$X/liftoff/unmapped.txt" \
    -p "$T" -dir "$X/liftoff/intermediate" -polish "$G" "$V5G"

# --- EviAnn transcripts, proteins, relation to v5
gffread -S -y "$X/eviann_prot.faa" -g "$G" "$EV"
python3 -I "$Q/T1_prepare.py" "$EV" "$X/eviann_prot.faa" "$W5/proteins.faa" "$W"
python3 -I "$Q/T2_relate.py" "$W/eviann_tx.tsv" "$W/v5_identical.tsv" "$X/liftoff/v5_on_v6.gff3_polished" "$BR" "$W"

# --- evidence for proteins that differ from v5
mkdir -p "$W/dmnd"; for d in sprot ath ncbi planttfdb; do ln -sf "$W5/dmnd/$d.dmnd" "$W/dmnd/$d.dmnd"; done
[ -s "$W/dmnd/v5.dmnd" ] || diamond makedb --in "$W5/proteins.faa" -d "$W/dmnd/v5" --quiet
[ -s "$W/hits_v5.tsv" ] || diamond blastp -q "$W/proteins.faa" -d "$W/dmnd/v5" -o "$W/hits_v5.tsv" --more-sensitive -e 1e-5 -k 5 \
    --threads "$T" --quiet --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen stitle
bash "$P/02_homology.sh" "$SRC" "$W" "$T"
[ -s "$W/pfam_domains.tsv" ] || python3 -I "$P/03_pfam_scan.py" "$SRC/pfam/Pfam-A.hmm.gz" "$W/proteins.faa" "$W/pfam_domains.tsv" "$T"

# --- genes, miniprot pseudogene test and rebuilt models
python3 -I "$Q/T4_gene_evidence.py" "$W" "$W5" "$W/gene_evidence.tsv"
python3 -I "$Q/T5_miniprot_prep.py" "$W/gene_evidence.tsv" "$W5/final.tsv" "$G" "$SRC" "$W5" "$MP"
[ -s "$MP/mp.gff" ] || miniprot -t "$T" --gff -p 0.01 --outs 0.01 -N 50 --outn 50 "$MP/regions.fa" "$MP/templates.faa" > "$MP/mp.gff"
python3 -I "$Q/T6_miniprot_parse.py" "$MP/mp.gff" "$MP/pairs.tsv" "$W/gene_evidence.tsv" "$MP/mp_results.tsv"
# the same pseudogene test for v5 genes that EviAnn does not represent (lifted v5 models)
python3 -I "$Q/T5c_v5_disable_prep.py" "$W/gene_evidence.tsv" "$W/v5_lift.tsv" "$W5/final.tsv" "$G" "$SRC" "$W5" "$X/mp_v5"
[ -s "$X/mp_v5/mp.gff" ] || miniprot -t "$T" --gff -p 0.01 --outs 0.01 -N 50 --outn 50 "$X/mp_v5/regions.fa" "$X/mp_v5/templates.faa" > "$X/mp_v5/mp.gff"
python3 -I "$Q/T6_miniprot_parse.py" "$X/mp_v5/mp.gff" "$X/mp_v5/pairs.tsv" "$X/mp_v5/v5_rep.tsv" "$X/mp_v5/mp_results.tsv"
( cat "$MP/mp_results.tsv"; tail -n +2 "$X/mp_v5/mp_results.tsv" ) > "$MP/mp_results_all.tsv"
python3 -I "$Q/T6b_repair_inputs.py" prepare "$MP/mp_results.tsv" "$G" "$X/repair"
mkdir -p "$X/repair/dmnd"; for d in sprot ath ncbi planttfdb; do ln -sf "$W5/dmnd/$d.dmnd" "$X/repair/dmnd/$d.dmnd"; done
bash "$P/02_homology.sh" "$SRC" "$X/repair" "$T"
python3 -I "$P/03_pfam_scan.py" "$SRC/pfam/Pfam-A.hmm.gz" "$X/repair/proteins.faa" "$X/repair/pfam_domains.tsv" "$T"

# --- names for changed/new/rebuilt proteins (same rules as v5)
python3 -I "$Q/T3_make_v6_work.py" "$W" "$W5" "$W5/final.tsv" "$SRC/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_feature_table.txt.gz"
python3 -I "$Q/T6b_repair_inputs.py" merge "$MP/mp_results.tsv" "$X/repair" "$W" "$W5" "$W5/final.tsv" "$W/gene_evidence.tsv"
python3 -I "$P/06_tf_classify.py" "$W" "$SRC/planttfdb"
python3 -I "$P/07_integrate.py" "$SRC" "$W" "$W/integrated_v6.tsv"

# --- assemble, review, export
python3 -I "$Q/T7_assemble.py" "$W" "$W5/final.tsv" "$MP/mp_results_all.tsv" "$X/liftoff/v5_on_v6.gff3_polished" "$X/out"
python3 -I "$Q/T8_review_cards.py" "$X/out/v6_genes.tsv" "$W/gene_evidence.tsv" "$W" "$W5/final.tsv" "$X/review" 40
cp "$X/out/v6_genes.tsv" "$X/review/cards_genes.tsv"   # card IDs -> stable keys, in case the gene set is renumbered later
# expert review (docs/review/T2T_GUIDELINES.md): reviewer -> skeptic -> judge write $X/review/<set>_{decisions,skeptic,judge}/
# The rules were then tuned on the QA review (docs/T2T_METHODS.md section 7) and a validation sample of genes whose
# class changed was drawn from the tuned table (<earlier table> = the table the QA cards were written from):
#   python3 -I "$Q/T8_review_cards.py" "$X/out/v6_genes.tsv" "$W/gene_evidence.tsv" "$W" "$W5/final.tsv" "$X/review" 40 val "$X/review/cards_genes.tsv"
#   cp "$X/out/v6_genes.tsv" "$X/review/val_cards_genes.tsv"
# and the TF-relevant genes the tuned rules moved out of protein_coding without review (tfx2): their IDs were
# listed from a preview run of T10 (genes with no review_verification, gene_class not protein_coding/lncRNA/ncRNA,
# and a v5 TF or a DAP-seq "exclude: <class>" recommendation) into $X/review/tfx2_ids.txt, then
#   python3 -I "$Q/T8_review_cards.py" "$X/out/v6_genes.tsv" "$W/gene_evidence.tsv" "$W" "$W5/final.tsv" "$X/review" 40 tfx2="$X/review/tfx2_ids.txt"
#   cp "$X/out/v6_genes.tsv" "$X/review/tfx2_cards_genes.tsv"
# After the val review, two rule defects were fixed in T7 (docs/T2T_METHODS.md section 7); T7 was re-run (same gene IDs),
# and the 5 TF-relevant genes it newly moved out of protein_coding were reviewed as set tfx3 (same commands, tfx3=<ids>).
# To rebuild without re-running the review, restore review_data/t2t_review.tar.gz into $X (review_data/README.md).
python3 -I "$Q/T10_apply_review.py" "$X/out/v6_genes.tsv" "$X/review" "$X/out/v6_genes_reviewed.tsv"
mkdir -p "$RES/t2t" && cp "$X/review/final_decisions.tsv" "$RES/t2t/review_decisions.tsv"
python3 -I "$Q/T9_write_gff.py" "$X/out/v6_genes_reviewed.tsv" "$X/out/v6_transcripts.tsv" "$G" "$RES/t2t/MtA17_T2T_v6.0"
python3 -I "$Q/T11_export.py" "$X/out/v6_genes_reviewed.tsv" "$X/review" "$W5/final.tsv" "$X/liftoff/unmapped.txt" "$RES/t2t"
python3 -I "$Q/T12_qa_report.py" "$X/review" "$X/out/v6_genes_reviewed.tsv" "$RES/t2t/quality_control.md"
