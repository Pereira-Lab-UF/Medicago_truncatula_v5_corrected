#!/usr/bin/env bash
# Level 1 of REPRODUCE.md: rebuild the corrected genome MtrunA17r5.0c2 from the published v5 genome, the corrections
# VCF and the BED of masked contigs, and check that the result is identical to the released genome.
#
# Usage:  bash reproduce/01_check_genome_rebuild.sh [work_dir]          (default work_dir: ./rebuild_check)
#
# Needs bash, curl, unzip, gzip and python3 >= 3.9 (standard library only). About 2.5 GB of free disk at the peak
# (0.6 GB is left in work_dir afterwards), 2 GB of RAM, and under a minute once the downloads are done.
# Downloads (skipped when the file is already in work_dir):
#   - the INRAE MtrunA17r5.0-ANR r1.9 annotation zip (1.4 GB), which holds the published v5 genome FASTA; the zip is
#     deleted once the FASTA is extracted (set KEEP_ZIP=1 to keep it)
#   - MtrunA17r5.0c2.genome.fa.gz (128 MB) from the Zenodo record (doi:10.5281/zenodo.25168249)
# Tested on macOS with Python 3.9.6: about 3 minutes in all, most of it downloads.
# To use copies you already have, set V5_FASTA=<MtrunA17r5.0-20161119-ANR.genome.fasta> and/or
# C2_FASTA_GZ=<MtrunA17r5.0c2.genome.fa.gz>. Both files are checked against their published MD5 before use.
set -euo pipefail

R=$(cd "$(dirname "$0")/.." && pwd)
W=${1:-$PWD/rebuild_check}
mkdir -p "$W"
W=$(cd "$W" && pwd)

INRAE_ZIP_URL=https://medicago.toulouse.inra.fr/MtrunA17r5.0-ANR/downloads/1.9/20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip
ZENODO_URL="https://zenodo.org/records/25168249/files/MtrunA17r5.0c2.genome.fa.gz?download=1"
V5_MD5=${V5_MD5:-7c9ab10b153919cf5cd769f781cc6eb5}      # uncompressed INRAE MtrunA17r5.0-20161119-ANR.genome.fasta
C2_MD5=${C2_MD5:-4dba82c23274447adfd095607918c695}      # MtrunA17r5.0c2.genome.fa.gz as deposited on Zenodo
VCF=$R/evidence/corrections_v5_coordinates.vcf.gz
BED=$R/genome/masked_redundant_contigs.bed

md5_of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
check_md5() {  # file expected label
  local got; got=$(md5_of "$1")
  if [ "$got" != "$2" ]; then echo "ERROR: MD5 of $3 is $got, expected $2 ($1)" >&2; exit 1; fi
  echo "  MD5 OK: $3"
}
fetch() {  # url output
  [ -s "$2" ] && return 0
  echo "  downloading $(basename "$2") ..."
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

echo "1/3 Published v5 genome (INRAE MtrunA17r5.0-ANR)"
if [ -n "${V5_FASTA:-}" ]; then
  V5=$V5_FASTA
else
  V5=$W/MtrunA17r5.0-20161119-ANR.genome.fasta
  if [ ! -s "$V5" ]; then
    ZIP=$W/20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip
    fetch "$INRAE_ZIP_URL" "$ZIP"
    unzip -oq -j "$ZIP" '*/fasta/MtrunA17r5.0-20161119-ANR.genome.fasta' -d "$W"
    [ -n "${KEEP_ZIP:-}" ] || rm -f "$ZIP"
  fi
fi
check_md5 "$V5" "$V5_MD5" "v5 genome"

echo "2/3 Released corrected genome (Zenodo)"
GZ=${C2_FASTA_GZ:-$W/MtrunA17r5.0c2.genome.fa.gz}
[ -n "${C2_FASTA_GZ:-}" ] || fetch "$ZENODO_URL" "$GZ"
check_md5 "$GZ" "$C2_MD5" "MtrunA17r5.0c2.genome.fa.gz"
C2=$W/MtrunA17r5.0c2.genome.fa
gzip -dc "$GZ" > "$C2"

echo "3/3 Rebuild from v5 + $(basename "$VCF") + $(basename "$BED"), compare sequence by sequence"
python3 "$R/pipeline/v5c/C9_validate.py" rebuild "$V5" "$VCF" "$BED" "$C2" "$W/validation_rebuild.tsv" > /dev/null
cat "$W/validation_rebuild.tsv"
n=$(awk -F'\t' '$1=="sequences"{print $2}' "$W/validation_rebuild.tsv")
same=$(awk -F'\t' '$1=="identical_to_corrected_genome"{print $2}' "$W/validation_rebuild.tsv")
n_c2=$(grep -c '^>' "$C2")      # the comparison goes over the v5 sequences; the released genome must have no others
rm -f "$C2"
if [ -n "$n" ] && [ "$n" = "$same" ] && [ "$n" = "$n_c2" ]; then
  echo "PASS: all $n sequences of the rebuilt genome are identical to MtrunA17r5.0c2."
else
  echo "FAIL: ${same:-0} of ${n:-?} rebuilt sequences are identical; the released genome has $n_c2 sequences." >&2
  exit 1
fi
