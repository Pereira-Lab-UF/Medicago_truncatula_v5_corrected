# pipeline/v5c/hifi: the long-read test

The second evidence source of release 2 for a v5/v6 difference is what the plant that was sequenced for v6 carries
there. Its PacBio HiFi reads (Revio; GSA CRA027262, run CRR1954560, BioProject PRJCA042220; 2,074,971 reads, 39.9 Gb)
are public as one unaligned BAM file of 21 GB. The file is read once as a stream and is never stored.

| Step | Script | Does |
|---|---|---|
| 1 | `H1_targets.py` | For every cluster of differences of the read test: the v6 haplotype is located in v6, and the target is written in v6 coordinates: the variable stretch, the 31 bp before and after it (anchors), the v6 allele and the v5 allele. Controls: random windows, and homopolymers and dinucleotide repeats that occur once in v5 and once in v6 (the assemblies agree on their length). Tags: 31-mers at every 100th position of v6 that occur once in v6 and not in the organelle genomes |
| 2 | `run_part.sh` | One byte range of the BAM file (`hifi_files.tsv`): `fetch_range.py` (parallel range requests, written in order) → `bam2seq.py` (BGZF blocks and BAM records from any byte offset; one sequence per line) → `hifiscan` |
| 3 | `hifiscan.c` | Per read: every target whose two anchors it holds within the allowed distance, the sequence between them (v6 allele, v5 allele or the sequence itself), the tags of the read that lie where a read of that locus must have them, the tags that do not, and the tags such a read should hold |
| 4 | `H2_evidence.py` | A read is placed at the locus with 2 or more consistent tags that are at least 70 % of the expected ones and at most a quarter as many inconsistent ones. Per cluster: placed reads by allele, and the verdict: `v6`, `v5`, `both`, `neither` (a third allele is the most frequent), `undecided`, `too few reads` |
| 5 | `H3_mt4_check.py` | The same scan on the Mt4.0 assembly (each sequence read like one long read): the Mt4.0 allele of every cluster in the one copy that the tags place at the locus. Used by `C2_select.py` where the exact probes of the read test give no Mt4.0 allele (rule M2) |

The verdict (details in the docstring of `H2_evidence.py`):
- length differences of a homopolymer or of a dinucleotide repeat: a log-likelihood ratio of "the v6 length is true"
  against "the v5 length is true", with the chance of each length error measured on the control repeats of the same
  kind and length (`hifi.controls.tsv`). A verdict needs a ratio of 10 and 8 reads with the allele, and the allele
  in at least half the share of placed reads that shows the exact length at the control repeats;
- other clusters: reads with exactly the v6 allele against reads with exactly the v5 allele; the allele must be in
  more than half of the placed reads.

A cluster with more than twice as many placed reads as the median random control window is flagged (`hifi_flag`: "too
many reads"): the reads of copies that the v6 assembly holds once carry the same tags, and their alleles are a mixture.

`C2_select.py` uses the verdict in three ways: as a bar (no presence test and no rule where the long reads do not carry
the v6 haplotype), as evidence for v5 (the long reads carry the v5 haplotype: an error of v6), and in the long-read
rule (they carry the v6 haplotype with a log-likelihood ratio of 20 or more, the locus is not flagged, and the class of
the difference is one of v5 errors).

Why reads are placed with tags. The chloroplast and mitochondrial genomes are covered hundreds of times more deeply
than the nuclear genome, and nuclear copies of organelle DNA share their sequence, as do the copies of any repeat. A
read that holds the two anchors of a target can therefore come from elsewhere. Tags are unique in the nuclear assembly
and absent from the organelle genomes, so only a read of the locus holds them at the right distances.

The result of this build is in `results/v5c2/long_read_test/`. With `hifi.clusters.tsv`, `hifi.controls.tsv`,
`hifi.summary.txt` and `hifi.alleles.tsv.gz` in `<data_dir>/v5c2/hifi/`, `run_v5c.sh` skips the download.

**Which plant the reads come from** (`H4_genotype_check.py`). The v6 project sequenced A17 and R108 and deposited
both under GSA CRA027262: runs CRR1954560–67 (HiFi, two ONT runs, Hi-C, cDNA, RNA-seq, ChIP, input) and CRR1954568–74
(HiFi, one ONT run, Hi-C, cDNA, RNA-seq, ChIP, input). The project page lists eight samples for A17 and seven for R108,
which is how the first set was taken to be A17; the run pages that would say so could not be read. The control proves
it with the sequence. The random control windows are 82 bp of the A17 assembly; an R108 assembly that is independent
of the v6 project (R108 v1.0, GCA_002024945.1) differs from A17 in four of five of them. The reads of CRR1954560 hold
the A17 sequence at every window; the reads of CRR1954568 hold it only where R108 is identical. How it was run:

```bash
# the R108 assembly, read like reads (one sequence per line)
python3 -c 'import sys,gzip
b=[]
for l in gzip.open(sys.argv[1],"rt"):
    if l[0]==">":
        if b: print("".join(b).upper())
        b=[]
    else: b.append(l.strip())
print("".join(b).upper())' GCA_002024945.1_R108_v._1.0_genomic.fna.gz \
  | scan/hifiscan targets/targets.scan targets/tags.scan | gzip > genotype/R108_v1.0_assembly.obs.gz
# the first 2 GB of the other HiFi run of the project: scanned like the run that was used, and its junction probes counted.
# Write to genotype/, never to scan/: H2_evidence.py reads every *.obs.gz of scan/ as reads of the A17 plant.
python3 fetch_range.py https://download.cncb.ac.cn/gsa4/CRA027262/CRR1954568/CRR1954568.bam 0 2000131072 24 4 genotype/tmp \
  | python3 bam2seq.py 0 2000000000 \
  | tee >(awk '{print ">r" NR "\n" $0}' | probecount -a junctions/junction_and_control.patterns.tsv \
          > genotype/CRR1954568_first_2GB.junction_probes.counts.tsv) \
  | scan/hifiscan targets/targets.scan targets/tags.scan | gzip > genotype/CRR1954568_first_2GB.obs.gz
# the same probes in the R108 assembly
zcat GCA_002024945.1_R108_v._1.0_genomic.fna.gz | probecount -a junctions/junction_and_control.patterns.tsv \
  > genotype/R108_v1.0_assembly.junction_probes.counts.tsv
python3 H4_genotype_check.py targets/targets.tsv genotype/R108_v1.0_assembly.obs.gz genotype/genotype_check \
  "CRR1954560 (the run used; all reads)=93=scan/part1.obs.gz,scan/part2.obs.gz,scan/part3.obs.gz" \
  "CRR1954568 (the other HiFi run; first 2 GB)=8.5=genotype/CRR1954568_first_2GB.obs.gz" \
  --junctions genotype/R108_v1.0_assembly.junction_probes.counts.tsv \
  "CRR1954560_first_7GB_31fold=junctions/part1.counts.tsv" \
  "CRR1954568_first_2GB_8.5fold=genotype/CRR1954568_first_2GB.junction_probes.counts.tsv" \
  "SRR20307482_HiC_library_first_905M_reads_316fold=genotype/SRR20307482_first_905M_reads.junction_probes.counts.tsv"
```

The last column is the same control for the sixth read set of the read test (the reads of a Hi-C library of A17,
`../reads/read_files.tsv`). The junction and control probes are among the probes of the read test, so their counts
are the rows of `<data_dir>/v5c2/reads/counts/LZU_HiC.counts.tsv` with the probe names of
`junctions/junction_and_control.patterns.tsv`. That plant matches the probes that R108 lacks and crosses both
junctions of the v5 arrangement: it is A17 with the translocation, like v5.

The outputs and their inputs are in `results/v5c2/long_read_test/genotype_check/`; `C8b_readme.py` reads
`<data_dir>/v5c2/hifi/genotype/genotype_check.*.tsv` when they exist.

`junctions/` of a build holds the counts of the chr4/chr8 junction probes of the read test in the first third of the
HiFi reads (`fetch_range.py | bam2seq.py | probecount -a`): which arrangement of the two chromosome arms the v6 plant
has (issue report, section 4.5).
