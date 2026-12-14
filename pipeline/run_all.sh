#!/bin/bash
# End-to-end re-annotation of MtrunA17r5.0-ANR genes.
# Usage: run_all.sh <data_dir> <results_dir> [threads]
#   <data_dir>/src     downloaded inputs           <data_dir>/work    intermediate files
#   <data_dir>/review  evidence cards and expert-review decisions (see docs/METHODS.md, section 5)
set -euo pipefail
D=$1; RES=$2; T=${3:-4}
P=$(cd "$(dirname "$0")" && pwd)
SRC=$D/src; W=$D/work; R=$D/review
mkdir -p "$SRC" "$W" "$R" "$RES"

bash "$P/00_download.sh" "$SRC"
python3 -I "$P/01_prepare_inputs.py" "$SRC" "$W"
bash "$P/02_homology.sh" "$SRC" "$W" "$T"
python3 -I "$P/03_pfam_scan.py" "$SRC/pfam/Pfam-A.hmm.gz" "$W/proteins.faa" "$W/pfam_domains.tsv" "$T"
python3 -I "$P/04_condense_iprscan.py" \
    "$SRC/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/sources/iprscan/MtrunA17r5.0-ANR-EGN-r1.9.iprscan.87.0.tsv" \
    "$SRC/panther/PANTHER19.0_HMM_classifications" "$SRC/interpro/entry.list" "$W/iprscan_condensed.tsv" \
    "$SRC/interpro/r87/entry.list"
python3 -I "$P/05_literature_epmc.py" "$W/genes.tsv" "$W/epmc_mentions.tsv" 4
python3 -I "$P/06_tf_classify.py" "$W" "$SRC/planttfdb"
python3 -I "$P/07_integrate.py" "$SRC" "$W" "$W/integrated.tsv"

# Expert review (reviewer -> skeptic -> judge) runs on the cards written here; the decisions are
# stored under $R (see docs/METHODS.md). Without them, step 10 leaves every gene "automatic".
python3 -I "$P/08_make_review_cards.py" "$W" "$W/integrated.tsv" "$R/cards" 160
for set in "" qa_ cur_ left_; do
    [ -d "$R/${set}cards" ] && [ -d "$R/${set}decisions" ] && python3 -I "$P/review_tools.py" finalize \
        "$R/${set}cards" "$R/${set}decisions" "$R/${set}skeptic" "$R/${set}judge" "$R/${set}final"
done
DEC=$(ls -d "$R"/final "$R"/qa_final "$R"/cur_final "$R"/left_final 2>/dev/null | paste -sd, -)
python3 -I "$P/10_apply_review.py" "$W/integrated.tsv" "${DEC:-$R/final}" "$W" "$W/final.tsv"
python3 -I "$P/11_export.py" "$W/final.tsv" "$RES"
python3 -I "$P/13_export_gff.py" "$SRC/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3" \
    "$W/final.tsv" "$RES/transcription_factors.tsv" "$RES/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"
python3 -I "$P/review_tools.py" export "$RES/review_decisions.tsv" flagged="$R/" qa_sample="$R/qa_" curated_conflict="$R/cur_" leftover="$R/left_"
python3 -I "$P/09_evaluate.py" "$W/final.tsv" "$W/genes.tsv" "$RES/benchmarks.md"
[ -d "$R/qa_final" ] && python3 -I "$P/12_qa_report.py" "$W/integrated.tsv" "$R/qa_sample.tsv" "$R/qa_final" "$R/qa_cards" \
    "$R/qa_frame.tsv" "$RES/quality_control.md"
