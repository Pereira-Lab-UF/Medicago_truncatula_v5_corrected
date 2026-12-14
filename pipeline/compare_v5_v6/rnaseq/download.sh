#!/bin/bash
# First 3M read pairs of each run (ENA), PRJNA554677 (A17 root nodulation zone 0h/48h inoculated, shoot 48h)
cd "$(dirname "$0")/fq"
N=12000000   # lines = 3M reads
for r in SRR9687437:root_0h_r1 SRR9687440:root_0h_r2 SRR9687511:root_0h_r3 SRR9687438:root_48h_r1 SRR9687445:root_48h_r2 SRR9687508:root_48h_r3 SRR9687487:shoot_48h_r1; do
  id=${r%%:*}; name=${r##*:}; d=${id:0:6}; sub=00${id: -1}
  for m in 1 2; do
    out=${name}_R$m.fq.gz
    [ -s "$out" ] && continue
    for try in 1 2 3 4; do
      curl -sS --retry 3 "https://ftp.sra.ebi.ac.uk/vol1/fastq/$d/$sub/$id/${id}_$m.fastq.gz" 2>/dev/null | gzip -dc 2>/dev/null | head -n $N | gzip -1 > $out.tmp
      [ "$(gzip -dc $out.tmp | wc -l)" -eq $N ] && mv $out.tmp $out && break
      sleep $((2**try))
    done
  done
  echo "$name $id done"
done
echo ALL_DONE
