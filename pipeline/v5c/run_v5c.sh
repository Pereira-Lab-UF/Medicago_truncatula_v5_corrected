#!/bin/bash
# Build MtrunA17r5.0c2 (release 2 of the corrected v5 genome and annotation) and its download bundle.
#
# Usage: bash pipeline/v5c/run_v5c.sh <data_dir> [threads]
#
# <data_dir> is the data directory used by pipeline/run_all.sh and pipeline/t2t/run_t2t.sh (layout in
# docs/PROJECT_NOTES.md). This script needs, inside it:
#   src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta      published v5 genome (INRAE r1.9 annotation zip)
#   src/t2t/A17_T2T.v6.0.fa                                T2T v6 genome (figshare 29665022 v3, file 56630870)
#   src/t2t/x/A17_T2T.v6.0.fa.gff                          EviAnn annotation of v6 (transcript evidence tags)
#   src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_{genomic.gff.gz,protein.faa.gz,assembly_report.txt}   RefSeq annotation of v5
#   src/ncbi_genome/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.fna.gz   the NCBI copy of the v5 sequence (stage G downloads it
#                                                          from the NCBI FTP site when it is missing; only for the comparison)
#   src/mt4/GCF_000219495.3_MedtrA17_4.0_genomic.fna.gz    the Mt4.0 assembly (NCBI)
#   t2t/out/v6_genes_reviewed.tsv, t2t/out/v6_transcripts.tsv   this project's v6 gene set (pipeline/t2t)
#   tools/bin/{minimap2,gffread,miniprot}, tools/venv/bin/liftoff, tools/venv_de (pandas, scipy, pydeseq2, pysam)
#   cmp/v6_to_v5.paf, cmp/v5_to_v6.paf                     whole-genome alignments (pipeline/compare_v5_v6/run_aln.sh)
#   cmp/rnaseq/                                            RNA-seq test set (pipeline/compare_v5_v6/rnaseq; validation only)
# Inputs taken from this repository: results/ (r1.9 GFF3 with corrected descriptions, v5 table, v5 -> v6 map, v6 proteins
# and GFF3), pipeline/v5c/data/ (see data/README.md), pipeline/audit/read_test/ (probe builder, probe counter).
#
# Stages (each is skipped when its output exists, so the script can be restarted):
#   A  the release-1 genome, which release 2 starts from (frozen release-1 rules in release1/)
#   B  extended candidates, allele probes, control probes, probe counts in the three assemblies
#   C  the read test: public Illumina reads of five A17 read sets streamed through the probe counter (about 40 GB of
#      downloads). The probe counts of this build are in results/v5c2/read_test/counts/; unpack them into
#      <data_dir>/v5c2/reads/counts/<label>.counts.tsv to skip the downloads.
#   H  the long-read test (hifi/): the PacBio HiFi reads of the plant that was sequenced for v6 (GSA CRA027262, 21 GB,
#      never stored) are scanned for the two haplotypes of every cluster of differences. The result of this build is in
#      results/v5c2/long_read_test/; copy hifi.clusters.tsv, hifi.controls.tsv, hifi.summary.txt, hifi.alleles.tsv.gz
#      and mt4_alleles.tsv into <data_dir>/v5c2/hifi/ to skip the download. The same scanner also reads the Mt4.0
#      assembly: the Mt4.0 allele of every cluster in the copy that unique sequence places at the locus (rule M2).
#   D  evidence per site; first-pass decisions and genome, v6 aligned to it, corrections the alignment does not confirm;
#      final decisions, corrected genome, VCF, coordinate map and its checks
#   E  annotation (r1.9 lift, v6 projection, assembly, original-coordinate GFF3)
#   F  validation (re-alignment of v6, coordinate back-mapping, RNA-seq)
#   G  bundle; comparison with the NCBI release of the assembly (ncbi/); the README, the issue report, the NCBI
#      comparison and section 9 of the audit report are filled in from the build
#      (pipeline/v5c/copy_to_results.sh then copies the repository-sized part and the two documents into the repository)
# UNTIL=<stage letter> stops after that stage (for example UNTIL=D builds the genome only).
# FROM=G makes only the bundle, from a build whose stages A-F are complete.
# The outputs that are slow to make (Liftoff projection, re-alignment of v6, RNA-seq counts) are kept between runs and
# are deleted automatically when the genome or the counting GTF they were made with has changed.
set -euo pipefail
D=$(cd "$1" && pwd); T=${2:-4}
R=$(cd "$(dirname "$0")/../.." && pwd)
P=$R/pipeline/v5c
AU=$R/pipeline/audit/read_test
NAME=MtrunA17r5.0c2; SHORT=v5c2
O1=$D/v5c                      # release-1 build (inputs of release 2)
O=$D/v5c2                      # release-2 build
RD=$O/reads
G=$O/$NAME.genome.fa         # the corrected genome (made in stage D)
mkdir -p $O1/check $O/liftoff $O/assembly $O/check $RD/counts $RD/logs
V5=$D/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta
V6=$D/src/t2t/A17_T2T.v6.0.fa
MT4=$D/src/mt4/GCF_000219495.3_MedtrA17_4.0_genomic.fna.gz
MM2=$D/tools/bin/minimap2
PY=$D/tools/venv_de/bin/python
R19=$R/results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz
[ -s $V5.fai ] || python3 -c "import pyfaidx,sys; pyfaidx.Faidx(sys.argv[1])" $V5
[ -s $V6.fai ] || python3 -c "import pyfaidx,sys; pyfaidx.Faidx(sys.argv[1])" $V6

if [ "${FROM:-A}" != "G" ]; then
# ---- A: release-1 genome and the alignment of v6 to it
if [ ! -s $O1/check/v6_to_v5c.paf ]; then
  python3 $P/C0_redundant_contigs.py $D/cmp/v5_to_v6.paf $V5.fai $O1/redundant_contigs.tsv
  python3 $P/C1_events.py $D/cmp/v6_to_v5.paf $V5 $MM2 $O1
  python3 $P/release1/C2_select.py $O1/events.tsv $P/data/rna_votes_nm0.tsv $P/data/rna_votes_unique_probes.tsv $O1
  python3 $P/release1/C3_genome.py $V5 $O1/corrections.tsv $O1/redundant_contigs.tsv $O1
  python3 $R/pipeline/compare_v5_v6/chunk.py $V6 $O1/check/v6_chunks.fa 1000000
  $MM2 -cx asm5 --cs -t $T --secondary=no -I 8g $O1/MtrunA17r5.0c.genome.fa $O1/check/v6_chunks.fa > $O1/check/v6_to_v5c.paf 2> $O1/check/v6_to_v5c.log
  rm -f $O1/check/v6_chunks.fa
fi

# ---- B: extended candidates and probes
if [ ! -s $RD/all.patterns.tsv ]; then
  python3 $P/C1b_extended_candidates.py $O1/check/v6_to_v5c.paf $O1/insertions.tsv $O1/events.tsv $V5 $O1/masked_regions.bed $O/events_extended.tsv
  python3 $P/reads/union_events.py $O1/events.tsv $O1/differences_decisions.tsv $O/events_extended.tsv $RD/events_all.tsv $RD/decisions_all.tsv
  python3 $AU/build_probes.py $RD/events_all.tsv $RD/decisions_all.tsv $V5 $RD/probes 20 130
  python3 $AU/build_controls.py $V5 $O1/events.tsv $RD/controls.patterns.tsv
  python3 $AU/junction_probes.py $V5 $V6 $RD/junction.patterns.tsv > $RD/junction.log
  cat $RD/probes.patterns.tsv $RD/controls.patterns.tsv $RD/junction.patterns.tsv > $RD/all.patterns.tsv
fi
[ $RD/probecount -nt $AU/probecount.c ] || gcc -O2 -o $RD/probecount $AU/probecount.c
[ -s $RD/genome_v5.counts.tsv ] || $RD/probecount -a $RD/all.patterns.tsv < $V5 > $RD/genome_v5.counts.tsv
[ -s $RD/genome_v6.counts.tsv ] || $RD/probecount -a $RD/all.patterns.tsv < $V6 > $RD/genome_v6.counts.tsv
[ -s $RD/genome_mt4.counts.tsv ] || gzip -dc $MT4 | $RD/probecount -a $RD/all.patterns.tsv > $RD/genome_mt4.counts.tsv
# control tandem repeats (slippage of the reads in repeats of 2-6-bp units); a pattern file of their own, so that the
# counts of the test probes stay as they are
TC=$RD/controls_tandem
[ -s $TC.patterns.tsv ] || $PY $P/reads/build_controls_tandem.py $V5 $RD/events_all.tsv $TC.patterns.tsv 2> $RD/controls_tandem.log
[ -s $TC.genome_v5.counts.tsv ] || $RD/probecount -a $TC.patterns.tsv < $V5 > $TC.genome_v5.counts.tsv
[ -s $TC.genome_v6.counts.tsv ] || $RD/probecount -a $TC.patterns.tsv < $V6 > $TC.genome_v6.counts.tsv

# ---- C: read test (reads/read_files.tsv: read set, label, URL, bytes to read, reads to count; 0 = no limit; kind;
#         bytes to read for the tandem-repeat controls, empty = the same bytes)
printf "read_set\tlabel\tcounts\tpatterns\tkind\ttandem_control_counts\n" > $RD/read_sets.tsv
grep -v '^#' $P/reads/read_files.tsv | while IFS=$'\t' read -r rset label url maxb maxr kind tcb; do
  [ "$rset" = "read_set" ] && continue
  kind=${kind:-wgs}; tcb=${tcb:-$maxb}
  if [ ! -s $RD/counts/$label.counts.tsv ]; then
    # a part of a file ends in the middle of the gzip stream, and the counter stops reading at its read limit: the
    # commands before it then end with an error, which is expected; the counts are complete when the two last lines are there.
    # kind hic: an interleaved paired file of a Hi-C library; duplicate read pairs are counted once (probecount -U)
    UOPT=""; [ "$kind" = hic ] && UOPT="-U -r $RD/counts/$label.counts_with_duplicates.tsv"
    ( python3 $P/hifi/fetch_range.py "$url" 0 $maxb 32 4 $RD/tmp_$label 2> $RD/logs/$label.fetch.log | gzip -dc 2> $RD/logs/$label.gzip.log \
      | $RD/probecount $UOPT -c $RD/counts/$label.partial.tsv -n ${maxr:-0} $RD/all.patterns.tsv > $RD/counts/$label.counts.tmp 2> $RD/logs/$label.count.log ) || true
    tail -n 1 $RD/counts/$label.counts.tmp | grep -q '^#bases'
    mv $RD/counts/$label.counts.tmp $RD/counts/$label.counts.tsv
    rm -rf $RD/tmp_$label
  fi
  if [ ! -s $RD/counts/$label.tandem.counts.tsv ]; then
    # the tandem-repeat control probes, in a pass of their own over the same reads (or over the first bytes of the file)
    UOPT=""; [ "$kind" = hic ] && UOPT="-U -r $RD/counts/$label.tandem.counts_with_duplicates.tsv"
    ( python3 $P/hifi/fetch_range.py "$url" 0 $tcb 32 4 $RD/tmp_t_$label 2> $RD/logs/$label.tandem.fetch.log | gzip -dc 2> $RD/logs/$label.tandem.gzip.log \
      | $RD/probecount $UOPT -n ${maxr:-0} $TC.patterns.tsv > $RD/counts/$label.tandem.counts.tmp 2> $RD/logs/$label.tandem.count.log ) || true
    tail -n 1 $RD/counts/$label.tandem.counts.tmp | grep -q '^#bases'
    mv $RD/counts/$label.tandem.counts.tmp $RD/counts/$label.tandem.counts.tsv
    rm -rf $RD/tmp_t_$label
  fi
  printf "$rset\t$label\t$RD/counts/$label.counts.tsv\t$RD/all.patterns.tsv\t$kind\t$RD/counts/$label.tandem.counts.tsv\n" >> $RD/read_sets.tsv
done

# ---- H: long-read test (hifi/hifi_files.tsv: label, URL, first byte, last byte + 1; 0 = end of the file)
HF=$O/hifi
mkdir -p $HF/scan
if [ ! -s $HF/hifi.clusters.tsv ]; then
  [ -s $HF/targets/targets.scan ] || $PY $P/hifi/H1_targets.py $RD/events_all.tsv $RD/probes.clusters.tsv $V5 $V6 $RD/probecount $HF/targets > $HF/H1.log
  [ -x $HF/scan/hifiscan ] || gcc -O2 -o $HF/scan/hifiscan $P/hifi/hifiscan.c
  grep -v '^#' $P/hifi/hifi_files.tsv | while IFS=$'\t' read -r label url start end; do
    [ "$label" = "label" ] && continue
    [ -s $HF/scan/$label.obs.gz ] || PY=$PY bash $P/hifi/run_part.sh "$url" $start $end $HF/targets $HF/scan $label 12 > $HF/scan/$label.log
  done
  $PY $P/hifi/H2_evidence.py $HF/targets/targets.tsv $RD/probes.clusters.tsv $HF/hifi $HF/scan/*.obs.gz > $HF/H2.log
fi
# the Mt4.0 allele of every cluster in the Mt4.0 copy that the tags place at the locus (the assembly is scanned like reads)
if [ ! -s $HF/mt4_alleles.tsv ]; then
  [ -s $HF/targets/targets.scan ] || $PY $P/hifi/H1_targets.py $RD/events_all.tsv $RD/probes.clusters.tsv $V5 $V6 $RD/probecount $HF/targets > $HF/H1.log
  [ -x $HF/scan/hifiscan ] || gcc -O2 -o $HF/scan/hifiscan $P/hifi/hifiscan.c
  $PY $P/hifi/H3_mt4_check.py $MT4 $HF/targets/targets.scan $HF/targets/tags.scan $HF/targets/targets.tsv $HF/scan/hifiscan $HF/mt4_alleles.tsv > $HF/H3.log
fi

# ---- D: evidence, decisions, genome
python3 $P/reads/read_evidence.py $RD/probes.clusters.tsv $RD/all.patterns.tsv $RD/genome_v5.counts.tsv $RD/genome_v6.counts.tsv \
  $RD/genome_mt4.counts.tsv $RD/read_sets.tsv $RD/evidence 4 $TC.patterns.tsv $TC.genome_v5.counts.tsv $TC.genome_v6.counts.tsv > $RD/evidence.log
python3 $P/reads/junction_table.py $RD/all.patterns.tsv $RD/genome_v5.counts.tsv $RD/genome_v6.counts.tsv $RD/read_sets.tsv $O/read_test_junctions.tsv
# first pass: decisions and genome without the re-alignment check; v6 aligned to that genome
mkdir -p $O/pass1
python3 $P/C2_select.py $RD/events_all.tsv $RD/decisions_all.tsv $RD/evidence.clusters.tsv $O/pass1 - $HF/hifi.clusters.tsv $HF/mt4_alleles.tsv > $O/pass1/C2.log
if ! cmp -s $O/pass1/corrections.tsv $O/pass1/corrections.aligned.tsv; then
  python3 $P/C3_genome.py $V5 $O/pass1/corrections.tsv $O1/redundant_contigs.tsv $O/pass1 $NAME $SHORT > $O/pass1/C3.log
  python3 $R/pipeline/compare_v5_v6/chunk.py $V6 $O/pass1/v6_chunks.fa 1000000
  $MM2 -cx asm5 --cs -t $T --secondary=no -I 8g $O/pass1/$NAME.genome.fa $O/pass1/v6_chunks.fa > $O/pass1/v6_to_pass1.paf 2> $O/pass1/v6_to_pass1.log
  rm -f $O/pass1/v6_chunks.fa $O/pass1/$NAME.genome.fa
  cp $O/pass1/corrections.tsv $O/pass1/corrections.aligned.tsv
fi
# corrections without a direct comparison of the two haplotypes that the re-alignment does not confirm
python3 $P/C3e_realignment_veto.py $O/pass1/v6_to_pass1.paf $O/pass1/edits.tsv $O/pass1/differences_decisions.tsv \
  $O/pass1/masked_regions.bed $O/realignment_veto.tsv > $O/C3e.log
# second pass: the final decisions and genome
python3 $P/C2_select.py $RD/events_all.tsv $RD/decisions_all.tsv $RD/evidence.clusters.tsv $O $O/realignment_veto.tsv $HF/hifi.clusters.tsv $HF/mt4_alleles.tsv > $O/C2.log
python3 $P/C3_genome.py $V5 $O/corrections.tsv $O1/redundant_contigs.tsv $O $NAME $SHORT > $O/C3.log
md5sum < $G > $O/genome.md5.new
if ! cmp -s $O/genome.md5.new $O/genome.md5; then      # new genome: what was computed on the previous one is stale
  rm -rf $O/liftoff/v6_on_$SHORT.gff3* $O/liftoff/intermediate $O/liftoff/v6_subset.gff3_db $O/check/v6_to_$SHORT.paf $O/check/events.tsv
  rm -f $O/counting_gtf.md5
  mv $O/genome.md5.new $O/genome.md5
fi
$PY $P/C3b_vcf_index.py $O/corrections.vcf
python3 $P/C3d_not_applied_vcf.py $O/differences_decisions.tsv $V5 $O/class_rule_support.tsv $O/differences_not_applied.vcf
$PY $P/C3b_vcf_index.py $O/differences_not_applied.vcf
python3 $P/C3c_release1_chain.py $O1/insertions.tsv $O/edits.tsv $O1/MtrunA17r5.0c.genome.fa $G $O/v5c_release1_to_$SHORT.chain > $O/C3c.log
python3 $P/C9_validate.py rebuild $V5 $O/corrections.vcf.gz $O/masked_regions.bed $G $O/validation_rebuild.tsv
python3 $P/C9_validate.py mapcheck $V5 $G $O/edits.tsv $O/snvs.tsv $O/v5_to_$SHORT.chain $O/validation_coordinate_map.tsv
$RD/probecount -a $RD/probes.patterns.tsv < $G > $RD/genome_new.counts.tsv
python3 $P/C9_validate.py probes $RD/probes.clusters.tsv $O/differences_decisions.tsv $RD/genome_new.counts.tsv $RD/probes.patterns.tsv \
  $O/validation_corrected_haplotypes.tsv

[ "${UNTIL:-}" = "D" ] && exit 0

# ---- E: annotation. 4: r1.9 models on the corrected genome, CDS and splice-site check
python3 $P/C4_lift_r19.py $R19 $V5 $G $O/edits.tsv $O/snvs.tsv $O $SHORT
# 5: v6 protein-coding / lncRNA / lncRNA-candidate models projected onto the corrected genome
python3 $P/C5_v6_subset.py $R/results/t2t/MtA17_T2T_v6.0.all.gff3.gz $O/liftoff/v6_subset.gff3
printf "gene\nncRNA_gene\n" > $O/liftoff/types.txt
if [ ! -s $O/liftoff/v6_on_$SHORT.gff3_polished ]; then
  # Liftoff caches a minimap2 index of the target as <genome>.mmi and reuses it on later runs even if the genome changed,
  # which silently shifts every projected coordinate: always remove it first.
  rm -rf $G.mmi $G.fai $O/liftoff/intermediate $O/liftoff/v6_subset.gff3_db
  ( cd $O/liftoff && PATH=$D/tools/bin:$PATH $D/tools/venv/bin/liftoff -g v6_subset.gff3 -f types.txt -o v6_on_$SHORT.gff3 \
      -u unmapped.txt -p $T -dir intermediate -polish $G $V6 > liftoff.log 2>&1 )
fi
# 5b: CDS of the r1.9 models that a correction disrupts, re-fitted on the corrected sequence (miniprot)
python3 $P/C5b_refit.py $O/r19_cds_check.tsv $O/r19_on_$SHORT.gff3 $G $P/data/r19_independent_evidence.tsv.gz \
  $D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz $R/results/t2t/v5_to_v6.tsv $R/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz \
  $D/tools/bin/miniprot $O/refit $T > $O/C5b.log
# 6-7: final annotation (corrected coordinates, then published v5 coordinates)
cat > $O/config.tsv <<CFG
out_dir	$O/assembly
name	$NAME
v5c_genome	$G
v5_table	$R/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz
v6_table	$D/t2t/out/v6_genes_reviewed.tsv
v5_to_v6	$R/results/t2t/v5_to_v6.tsv
r19_cds_check	$O/r19_cds_check.tsv
new_pc_buckets	$P/data/new_pc_buckets.tsv
redundant_contigs	$O1/redundant_contigs.tsv
v6_proteins	$R/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz
eviann_gff	$D/src/t2t/x/A17_T2T.v6.0.fa.gff
v6_transcripts	$D/t2t/out/v6_transcripts.tsv
r19_on_v5c	$O/r19_on_$SHORT.gff3
v6_on_v5c	$O/liftoff/v6_on_$SHORT.gff3_polished
v6_to_v5_paf	$D/cmp/v6_to_v5.paf
r19_gff	$R19
independent_evidence	$P/data/r19_independent_evidence.tsv.gz
merge_review	$P/data/merge_review.tsv
curator_models	$P/data/inrae_curator_models.tsv
release1_new_gene_ids	$P/data/release1_new_gene_ids.tsv
refseq_split_candidates	$P/data/refseq_split_candidates.tsv
label_fixes	$P/data/label_fixes.tsv
manual_models	$P/data/manual_models.tsv
refit_models	$O/refit/refit_models.tsv
edits	$O/edits.tsv
refseq_gff	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz
refseq_proteins	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz
refseq_assembly_report	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt
merge_exclusions	$P/data/merge_exclusions_release2.tsv
CFG
python3 $P/C6_assemble.py $O/config.tsv > $O/C6.log
python3 $P/C7_backlift.py $O/assembly/$NAME.gff3 $R19 $O/edits.tsv $O/assembly/${NAME}_on_original_v5.gff3 $V5.fai > $O/C7.log

[ "${UNTIL:-}" = "E" ] && exit 0

# ---- F: validation. (a) re-align v6 to the corrected genome and count the remaining differences
if [ ! -s $O/check/v6_to_$SHORT.paf ]; then
  python3 $R/pipeline/compare_v5_v6/chunk.py $V6 $O/check/v6_chunks.fa 1000000
  $MM2 -cx asm5 --cs -t $T --secondary=no -I 8g $G $O/check/v6_chunks.fa > $O/check/v6_to_$SHORT.paf 2> $O/check/v6_to_$SHORT.log
  rm -f $O/check/v6_chunks.fa
fi
[ $O/check/events.tsv -nt $O/check/v6_to_$SHORT.paf ] || python3 $P/C1_events.py $O/check/v6_to_$SHORT.paf $G $MM2 $O/check
python3 $P/C9_validate.py realign $O1/events.tsv $O/check/events.tsv $O/validation_realignment.tsv $O/edits.tsv $D/cmp/v6_to_v5.paf $RD/events_all.tsv
python3 $P/C9_validate.py loose $D/cmp/v6_to_v5.paf $O/check/v6_to_$SHORT.paf $O1/redundant_contigs.tsv $O/validation_realignment_all_blocks.tsv
python3 $P/C9_validate.py backmap $O/edits.tsv $R19 $O/assembly/$NAME.gff3 $O/validation_backmap.tsv

[ "${UNTIL:-}" = "F" ] && exit 0
fi

# ---- G: bundle (README and reports from the repository)
cat > $O/bundle_config.tsv <<CFG
out_dir	$O/bundle
name	$NAME
genome	$G
gff	$O/assembly/$NAME.gff3
gff_orig	$O/assembly/${NAME}_on_original_v5.gff3
genes	$O/assembly/genes.tsv
id_map	$O/assembly/id_map.tsv
assembly_log	$O/assembly/assembly_log.tsv
corrections_vcf_gz	$O/corrections.vcf.gz
not_applied_vcf_gz	$O/differences_not_applied.vcf.gz
realignment_veto	$O/realignment_veto.tsv
realignment_by_rule	$O/realignment_veto_by_rule.tsv
corrections_summary	$O/corrections_summary.tsv
differences	$O/differences_decisions.tsv
edits	$O/edits.tsv
class_rule_support	$O/class_rule_support.tsv
direction_by_copy	$O/direction_by_probe_copy_number.tsv
long_read_rule_support	$O/long_read_rule_support.tsv
hifi_clusters	$O/hifi/hifi.clusters.tsv
hifi_controls	$O/hifi/hifi.controls.tsv
hifi_summary	$O/hifi/hifi.summary.txt
hifi_alleles	$O/hifi/hifi.alleles.tsv.gz
hifi_targets	$O/hifi/targets/targets.tsv
hifi_files	$P/hifi/hifi_files.tsv
hifi_genotype	$O/hifi/genotype/genotype_check.control_windows.tsv
hifi_genotype_junctions	$O/hifi/genotype/genotype_check.junction_probes.tsv
mt4_alleles	$O/hifi/mt4_alleles.tsv
merge_exclusions	$P/data/merge_exclusions_release2.tsv
ncbi_identity	$O/ncbi/ncbi_sequence_identity.tsv
ncbi_repairs	$O/ncbi/ncbi_model_repairs.tsv
ncbi_models	$O/ncbi/ncbi_models_on_corrected_genome.tsv
ncbi_split	$O/ncbi/ncbi_split_genes.tsv
ncbi_new	$O/ncbi/ncbi_new_genes.tsv
ncbi_classes	$O/ncbi/ncbi_classes.tsv
ncbi_report	$O/NCBI_COMPARISON.md
review_seq	$R/results/v5c2/review/review-seq.md
review_annot	$R/results/v5c2/review/review-annot.md
review_readme	$R/results/v5c2/review/README.md
context_like_for_like	$O/context_like_for_like.tsv
read_evidence_summary	$RD/evidence.summary.txt
read_evidence_clusters	$RD/evidence.clusters.tsv
read_sets	$P/reads/read_files.tsv
junction_counts	$O/read_test_junctions.tsv
splice_check	$O/r19_splice_check.tsv
redundant_contigs	$O1/redundant_contigs.tsv
masked_bed	$O/masked_regions.bed
genome_summary	$O/genome_summary.tsv
chain_fw	$O/v5_to_$SHORT.chain
chain_bw	$O/${SHORT}_to_v5.chain
chain_r1	$O/v5c_release1_to_$SHORT.chain
cds_check	$O/r19_cds_check.tsv
refit_candidates	$O/refit/refit_candidates.tsv
v5_to_v6	$R/results/t2t/v5_to_v6.tsv
release1_genes	$R/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz
merge_review	$P/data/merge_review.tsv
curator_models	$P/data/inrae_curator_models.tsv
label_fixes	$P/data/label_fixes.tsv
independent_evidence	$P/data/r19_independent_evidence.tsv.gz
gffread	$D/tools/bin/gffread
readme	$O/README_bundle.md
issues_report	$O/ISSUES_REPORT.md
audit_report	$O/AUDIT_REPORT.md
validation_realignment	$O/validation_realignment.tsv
validation_realignment_all_blocks	$O/validation_realignment_all_blocks.tsv
validation_rnaseq	$O/validation_rnaseq.tsv
validation_rnaseq_genes	$O/validation_rnaseq_genes.tsv
validation_backmap	$O/validation_backmap.tsv
validation_rebuild	$O/validation_rebuild.tsv
validation_mapcheck	$O/validation_coordinate_map.tsv
validation_probes	$O/validation_corrected_haplotypes.tsv
validation_structure	$O/validation_structure.tsv
rna_votes_nm0	$P/data/rna_votes_nm0.tsv
rna_votes_unique_probes	$P/data/rna_votes_unique_probes.tsv
CFG
# first pass: GTFs, sequences and tables (the README is filled from them afterwards)
rm -rf $O/bundle; mkdir -p $O/bundle; rm -f $O/README_bundle.md $O/ISSUES_REPORT.md $O/AUDIT_REPORT.md $O/NCBI_COMPARISON.md
python3 $P/C8_bundle.py $O/bundle_config.tsv > $O/C8.log
# structural checks of the annotation, sequence and table files (independent parsers)
$PY $P/C9b_check_bundle.py $O/bundle/${NAME}_bundle $V5 $R19 $R/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz \
  $O/validation_structure.tsv > $O/C9b.log

# RNA-seq validation on the corrected genome (needs the bundle's counting GTF)
if [ -d $D/cmp/rnaseq/fq ]; then
  RS=$D/cmp/rnaseq
  ln -sf $G $RS/ref/$SHORT.fa
  zcat $O/bundle/${NAME}_bundle/annotation/$NAME.counting.gtf.gz | grep -v '^#' > $RS/ref/$SHORT.counting.gtf
  md5sum < $RS/ref/$SHORT.counting.gtf > $O/counting_gtf.md5.new
  if ! cmp -s $O/counting_gtf.md5.new $O/counting_gtf.md5; then      # new genome or annotation: count again
    rm -f $RS/counts/*_$SHORT.txt* $RS/counts/*_$SHORT.assign.gz $RS/stats/*_$SHORT.contigs.tsv
    mv $O/counting_gtf.md5.new $O/counting_gtf.md5
  fi
  for smp in root_0h_r1 root_0h_r2 root_0h_r3 root_48h_r1 root_48h_r2 root_48h_r3 shoot_48h_r1; do
    [ -s $RS/counts/${smp}_$SHORT.txt.summary ] || bash $RS/map_count.sh $smp $SHORT 2
  done
  $PY $P/C9_validate.py rnaseq $RS $O/assembly/id_map.tsv $O/assembly/genes.tsv $O/validation_rnaseq $SHORT > $O/C9_rnaseq.log
fi
# comparison with the NCBI release of the same assembly: is NCBI's sequence the published one, and what does the RefSeq
# annotation already have of the changes made here?
NF=$D/src/ncbi_genome/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.fna.gz
mkdir -p $O/ncbi $D/src/ncbi_genome
[ -s $NF ] || curl -sS --retry 3 -o $NF \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/473/485/GCF_003473485.1_MtrunA17r5.0-ANR/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.fna.gz
python3 $P/ncbi/N1_sequence_identity.py $NF $D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt $V5 \
  $O/corrections.vcf.gz $O/ncbi/ncbi_sequence_identity.tsv > $O/ncbi/N1.log
cat > $O/ncbi/config.tsv <<CFG
refseq_gff	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz
refseq_assembly_report	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt
refseq_proteins	$D/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz
v5_genome	$V5
corrected_genome	$G
edits	$O/edits.tsv
differences	$O/differences_decisions.tsv
gff	$O/assembly/$NAME.gff3
gff_orig	$O/assembly/${NAME}_on_original_v5.gff3
genes	$O/assembly/genes.tsv
r19_gff	$R19
independent_evidence	$P/data/r19_independent_evidence.tsv.gz
masked_bed	$O/masked_regions.bed
out_dir	$O/ncbi
CFG
python3 $P/ncbi/N2_annotation_overlap.py $O/ncbi/config.tsv > $O/ncbi/N2.log
# README, issue report, NCBI comparison and the audit's closing section with the numbers of this build, then the final bundle
date -u +%F > $O/build_date.txt
python3 $P/C8b_readme.py $O/bundle/${NAME}_bundle $O $O/numbers.tsv $SHORT $P/bundle_README_v5c.md $O/README_bundle.md \
  $P/ISSUES_REPORT_template.md $O/ISSUES_REPORT.md $P/AUDIT_section9_template.md $O/AUDIT_section9.md \
  $P/ncbi/NCBI_COMPARISON_template.md $O/NCBI_COMPARISON.md > $O/C8b.log
sed '/<!-- section 9 is generated/q' $R/docs/AUDIT_REPORT.md > $O/AUDIT_REPORT.md      # sections 1-8: the audit of release 1, as written
cat $O/AUDIT_section9.md >> $O/AUDIT_REPORT.md
rm -rf $O/bundle; mkdir -p $O/bundle
python3 $P/C8_bundle.py $O/bundle_config.tsv > $O/C8.log
$PY $P/C9b_check_bundle.py $O/bundle/${NAME}_bundle $V5 $R19 $R/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz \
  $O/validation_structure_final.tsv > $O/C9b_final.log
( cd $O/bundle && rm -f ${NAME}_bundle.zip && zip -q -r -n .gz:.xlsx:.tbi ${NAME}_bundle.zip ${NAME}_bundle )
echo "bundle: $O/bundle/${NAME}_bundle.zip"
