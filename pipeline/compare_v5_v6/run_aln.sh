set -e
cd $S/cmp
$S/tools/bin/minimap2 -cx asm5 --cs -t 4 --secondary=no -I 8g $S/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta v6_chunks.fa > v6_to_v5.paf 2> v6_to_v5.log
$S/tools/bin/minimap2 -cx asm5 --cs -t 4 --secondary=no -I 8g $S/src/t2t/A17_T2T.v6.0.fa v5_chunks.fa > v5_to_v6.paf 2> v5_to_v6.log
echo done > aln.done
