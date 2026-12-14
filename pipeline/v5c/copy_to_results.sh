#!/bin/bash
# Copy the repository-sized part of a finished build (run_v5c.sh) into results/v5c2/, and the generated issue report
# and audit section into docs/.
# The genome FASTA, the GTFs, the sequence files and the xlsx stay in the bundle zip only.
# Usage: bash pipeline/v5c/copy_to_results.sh <data_dir>
set -euo pipefail
D=$(cd "$1" && pwd)
R=$(cd "$(dirname "$0")/../.." && pwd)
NAME=MtrunA17r5.0c2
O=$D/v5c2; B=$O/bundle/${NAME}_bundle; T=$R/results/v5c2
rm -rf $T/annotation $T/tables $T/genome $T/evidence $T/read_test $T/long_read_test $T/ncbi_records
mkdir -p $T/annotation $T/tables $T/genome $T/evidence $T/read_test/counts $T/long_read_test
cp $B/annotation/$NAME.gff3.gz $T/annotation/
cp $B/annotation/original_v5_coordinates/${NAME}_on_MtrunA17r5.0.gff3.gz $T/annotation/
cp $B/annotation/counting_gtf_excluded.tsv $T/annotation/
cp $B/tables/${NAME}_gene_table.tsv.gz $B/tables/transcription_factors.tsv $T/tables/
gzip -9 -n -c $B/tables/id_map_r1.9_to_$NAME.tsv > $T/tables/id_map_r1.9_to_$NAME.tsv.gz
gzip -9 -n -c $B/tables/id_map_release1_to_$NAME.tsv > $T/tables/id_map_release1_to_$NAME.tsv.gz
cp $B/genome/*.chain.gz $B/genome/masked_redundant_contigs.bed $B/genome/per_sequence_lengths.tsv $B/genome/$NAME.genome.chrom.sizes $T/genome/
for f in $B/evidence/*; do
  case $(basename $f) in
    r1.9_independent_evidence_per_gene.tsv.gz) ;;                      # same file as pipeline/v5c/data/r19_independent_evidence.tsv.gz
    *.gz|*.tbi) cp $f $T/evidence/ ;;
    *) if [ $(stat -c %s $f) -gt 400000 ]; then gzip -9 -n -c $f > $T/evidence/$(basename $f).gz; else cp $f $T/evidence/; fi ;;
  esac
done
# the read test: probe sequences, cluster definitions and the counts in the three assemblies and in every read file
RD=$O/reads
gzip -9 -n -c $RD/all.patterns.tsv > $T/read_test/all.patterns.tsv.gz
gzip -9 -n -c $RD/probes.clusters.tsv > $T/read_test/probes.clusters.tsv.gz
for g in v5 v6 mt4; do gzip -9 -n -c $RD/genome_$g.counts.tsv > $T/read_test/genome_$g.counts.tsv.gz; done
grep -v '^#' $R/pipeline/v5c/reads/read_files.tsv | cut -f 2 | grep -v '^label$' | while read -r label; do
  for x in counts tandem.counts counts_with_duplicates tandem.counts_with_duplicates; do   # the last two: Hi-C library only
    [ -s $RD/counts/$label.$x.tsv ] && gzip -9 -n -c $RD/counts/$label.$x.tsv > $T/read_test/counts/$label.$x.tsv.gz
  done
  [ -s $T/read_test/counts/$label.counts.tsv.gz ] && [ -s $T/read_test/counts/$label.tandem.counts.tsv.gz ]
done
# the control tandem repeats (slippage of the reads): probes and their counts in v5 and v6
gzip -9 -n -c $RD/controls_tandem.patterns.tsv > $T/read_test/controls_tandem.patterns.tsv.gz
for g in v5 v6; do gzip -9 -n -c $RD/controls_tandem.genome_$g.counts.tsv > $T/read_test/controls_tandem.genome_$g.counts.tsv.gz; done
# the long-read test: the per-cluster result (with it, run_v5c.sh skips the download of the reads), the alleles, the
# control repeats, the targets, and the junction probe counts
HF=$O/hifi
cp $HF/hifi.clusters.tsv $HF/hifi.controls.tsv $HF/hifi.summary.txt $HF/hifi.alleles.tsv.gz $T/long_read_test/
gzip -9 -n $T/long_read_test/hifi.clusters.tsv
gzip -9 -n -c $HF/mt4_alleles.tsv > $T/long_read_test/mt4_alleles.tsv.gz
gzip -9 -n -c $HF/targets/targets.tsv > $T/long_read_test/targets.tsv.gz
cp $HF/targets/targets.log $T/long_read_test/targets.log
if [ -s $HF/junctions/part1.counts.tsv ]; then
  grep -E '^junc|^#' $HF/junctions/part1.counts.tsv > $T/long_read_test/chr4_chr8_junction_probe_counts.tsv
fi
# the control of which plant the reads come from (A17, not R108): hifi/H4_genotype_check.py and its inputs
if [ -d $HF/genotype ]; then
  mkdir -p $T/long_read_test/genotype_check
  cp $HF/genotype/genotype_check.*.tsv $HF/genotype/*.obs.gz $HF/genotype/*.counts.tsv $T/long_read_test/genotype_check/
  cp $HF/junctions/part1.counts.tsv $T/long_read_test/genotype_check/CRR1954560_first_7GB.junction_probes.counts.tsv
  cp $HF/junctions/junction_and_control.patterns.tsv $T/long_read_test/genotype_check/
fi
# the generated documents: issue report, section 9 of the audit report, the README of this folder, and the section
# of the top-level README (filled again here, when the zip exists, for its size)
P=$R/pipeline/v5c
python3 $P/C8b_readme.py $B $O $O/numbers.tsv v5c2 $P/ISSUES_REPORT_template.md $O/ISSUES_REPORT.md \
  $P/AUDIT_section9_template.md $O/AUDIT_section9.md $P/results_README_template.md $T/README.md \
  $P/README_section_template.md $O/README_section.md $P/ncbi/NCBI_COMPARISON_template.md $O/NCBI_COMPARISON.md > /dev/null
cmp -s $O/ISSUES_REPORT.md $B/ISSUES_REPORT.md || { echo "the issue report in the bundle differs from the one generated now"; exit 1; }
cmp -s $O/NCBI_COMPARISON.md $B/NCBI_COMPARISON.md || { echo "the NCBI comparison in the bundle differs from the one generated now"; exit 1; }
cp $O/ISSUES_REPORT.md $R/docs/V5_ISSUES_REPORT.md
cp $O/NCBI_COMPARISON.md $R/docs/NCBI_COMPARISON.md
# NCBI's own records of the assembly, as read for the comparison (assembly reports, annotation report, assembly list)
if [ -d $D/src/ncbi_meta ]; then
  mkdir -p $T/ncbi_records
  cp $D/src/ncbi_meta/*assembly_report.txt $D/src/ncbi_meta/*annotation_report.xml $D/src/ncbi_meta/*assembly_status.txt \
     $D/src/ncbi_meta/datasets_taxon3880_all.json $T/ncbi_records/
fi
sed -i '/<!-- section 9 is generated/q' $R/docs/AUDIT_REPORT.md
cat $O/AUDIT_section9.md >> $R/docs/AUDIT_REPORT.md
python3 - $R/README.md $O/README_section.md <<'PY'
import sys
p, sec = sys.argv[1:3]
s = open(p).read()
a, b = "<!-- v5c2 section: generated", "<!-- v5c2 section end -->"
i, j = s.index(a), s.index(b)
i = s.index("\n", i) + 1
open(p, "w").write(s[:i] + open(sec).read().rstrip("\n") + "\n" + s[j:])
PY
cp $B/README.md $T/bundle_README.md
cp $O/assembly/summary.txt $T/assembly_summary.txt
cp $O/numbers.tsv $T/numbers.tsv
( cd $B && md5sum -c md5sums.txt > /dev/null ) && cp $B/md5sums.txt $T/bundle_md5sums.txt
du -sh $T
