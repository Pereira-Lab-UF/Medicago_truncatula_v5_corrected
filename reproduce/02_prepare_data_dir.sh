#!/usr/bin/env bash
# Level 2 of REPRODUCE.md: prepare a data directory for pipeline/v5c/run_v5c.sh (stages A-D: decisions and genome).
#
# Usage (inside the activated conda environment of envs/medicago-v5c2.yml):
#   bash reproduce/02_prepare_data_dir.sh <data_dir> [threads]
#
# 1. downloads the public inputs (about 2 GB): the INRAE v5 genome, the T2T v6 genome and its EviAnn annotation
#    (figshare 29665022 v3), the Mt4.0 assembly and the NCBI RefSeq annotation of v5
# 2. makes the tools/ layout that run_v5c.sh expects, from the active conda environment, and installs Liftoff 1.6.3.2
#    in <data_dir>/tools/venv (Liftoff is only needed from stage E on)
# 3. runs the two whole-genome alignments of v5 and v6 (minimap2 -cx asm5, 1-Mb chunks; about 1 h on 4 CPUs)
# 4. restores the stored read counts and long-read results (reproduce/restore_stored_results.sh)
# Every step is skipped when its output exists, so the script can be restarted.
set -euo pipefail
[ $# -ge 1 ] || { echo "usage: bash reproduce/02_prepare_data_dir.sh <data_dir> [threads]" >&2; exit 1; }
R=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"
D=$(cd "$1" && pwd)
T=${2:-4}
: "${CONDA_PREFIX:?activate the environment of envs/medicago-v5c2.yml first}"
for t in minimap2 gffread miniprot python3 gcc unzip curl git; do
  command -v $t >/dev/null || { echo "missing tool: $t (activate envs/medicago-v5c2.yml)" >&2; exit 1; }
done
get() {  # url output
  [ -s "$2" ] && return 0
  echo "  downloading $(basename "$2")"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

echo "1/4 public inputs"
mkdir -p "$D"/src/{inrae,t2t,ncbi,mt4}
INRAE=https://medicago.toulouse.inra.fr/MtrunA17r5.0-ANR/downloads/1.9
ZIP=$D/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip
V5=$D/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta
if [ ! -s "$V5" ]; then
  get "$INRAE/20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip" "$ZIP"
  unzip -oq -j "$ZIP" '*/fasta/MtrunA17r5.0-20161119-ANR.genome.fasta' -d "$D/src/inrae/"
fi
( cd "$D/src/t2t"
  while read -r id name; do get "https://ndownloader.figshare.com/files/$id" "$PWD/$name"; done <<LIST
57580315 A17_T2T.v6.0.fa.gff.zip
57580531 A17_T2T.v6.0.gff3.zip
56630870 A17_T2T.v6.0.fa
LIST
  mkdir -p x
  [ -s x/A17_T2T.v6.0.fa.gff ] || unzip -oq A17_T2T.v6.0.fa.gff.zip -d x
  [ -s x/A17_T2T.v6.0.gff3 ] || unzip -oq A17_T2T.v6.0.gff3.zip -d x )
N=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/473/485/GCF_003473485.1_MtrunA17r5.0-ANR
for f in protein.faa.gz genomic.gff.gz assembly_report.txt; do
  get "$N/GCF_003473485.1_MtrunA17r5.0-ANR_$f" "$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_$f"
done
get "$N/README_GCF_003473485.1-RS_2025_04" "$D/src/ncbi/README_GCF_003473485.1-RS_2025_04" \
  || echo "  WARNING: NCBI no longer serves annotation release RS_2025_04; the build used that release" >&2
get https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/219/495/GCF_000219495.3_MedtrA17_4.0/GCF_000219495.3_MedtrA17_4.0_genomic.fna.gz \
  "$D/src/mt4/GCF_000219495.3_MedtrA17_4.0_genomic.fna.gz"
V6=$D/src/t2t/A17_T2T.v6.0.fa

echo "2/4 tools"
mkdir -p "$D/tools/bin"
for t in minimap2 gffread miniprot; do ln -sf "$(command -v $t)" "$D/tools/bin/$t"; done
[ -e "$D/tools/venv_de" ] || ln -s "$CONDA_PREFIX" "$D/tools/venv_de"       # run_v5c.sh calls tools/venv_de/bin/python
if [ ! -x "$D/tools/venv/bin/liftoff" ]; then
  python3 -m venv "$D/tools/venv"
  # Liftoff's PyPI release pins numpy 1.21 and other old versions that do not build on current Python; this is how the
  # release build installed it. pip then warns that the pins are not met: that is expected.
  "$D/tools/venv/bin/pip" install -q --no-deps liftoff==1.6.3.2
  "$D/tools/venv/bin/pip" install -q numpy biopython gffutils interlap networkx pyfaidx ujson parasail pysam setuptools
fi
ln -sf "$D/tools/venv/bin/liftoff" "$D/tools/bin/liftoff"      # pipeline/t2t/run_t2t.sh wants liftoff on PATH

echo "3/4 whole-genome alignments of v5 and v6"
mkdir -p "$D/cmp"
if [ ! -s "$D/cmp/v6_to_v5.paf" ]; then
  python3 "$R/pipeline/compare_v5_v6/chunk.py" "$V6" "$D/cmp/v6_chunks.fa" 1000000
  minimap2 -cx asm5 --cs -t "$T" --secondary=no -I 8g "$V5" "$D/cmp/v6_chunks.fa" > "$D/cmp/v6_to_v5.paf.tmp" 2> "$D/cmp/v6_to_v5.log"
  mv "$D/cmp/v6_to_v5.paf.tmp" "$D/cmp/v6_to_v5.paf"; rm -f "$D/cmp/v6_chunks.fa"
fi
if [ ! -s "$D/cmp/v5_to_v6.paf" ]; then
  python3 "$R/pipeline/compare_v5_v6/chunk.py" "$V5" "$D/cmp/v5_chunks.fa" 1000000
  minimap2 -cx asm5 --cs -t "$T" --secondary=no -I 8g "$V6" "$D/cmp/v5_chunks.fa" > "$D/cmp/v5_to_v6.paf.tmp" 2> "$D/cmp/v5_to_v6.log"
  mv "$D/cmp/v5_to_v6.paf.tmp" "$D/cmp/v5_to_v6.paf"; rm -f "$D/cmp/v5_chunks.fa"
fi

echo "4/4 stored read counts and long-read results"
bash "$R/reproduce/restore_stored_results.sh" "$D"
echo "Done. Next: UNTIL=D bash pipeline/v5c/run_v5c.sh $D $T"
