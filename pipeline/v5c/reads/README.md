# pipeline/v5c/reads: the read test of release 2

Release 2 decides every v5/v6 difference on evidence. The first source is public Illumina sequencing of genomic DNA
of *Medicago truncatula* A17 from five laboratories (six read sets). Five are whole-genome sets; two of them are from
the laboratory that built v5: an EMS line, and the input DNA of ChIP-seq experiments deposited in the BioProject of
the v5 assembly. The sixth is the read set of a Hi-C library (Lanzhou University), about 390-fold; a Hi-C library is
genomic DNA that was cut, re-ligated and amplified, so its reads are used with two precautions (below). The second
source, the long reads of the v6 plant, is in `../hifi/`. Nothing is aligned: each read is searched for exact
probes of the v5 haplotype and of the v6 haplotype of every cluster of nearby differences. The method is the one of the
audit (`pipeline/audit/README.md`, `docs/AUDIT_REPORT.md` section 2), extended to more sites and more reads.

| Step | Script | Does |
|---|---|---|
| 1 | `../C1b_extended_candidates.py` | Differences outside the strict blocks of the first alignment (6,391), from the alignment of v6 to release 1 |
| 2 | `union_events.py` | First-round differences (46,103) and extended candidates in one table |
| 3 | `../../audit/read_test/build_probes.py` | Clusters of differences closer than the probe flank (44,951); v5 and v6 haplotype of each with 20-bp flanks (probes over 130 bp are not used) |
| 4 | `../../audit/read_test/build_controls.py`, `junction_probes.py` | Control windows of 41–121 bp (expected depth), control homopolymers of 4–24 bp with their n − 1 and n + 1 versions (error profile of the reads), and probes across the chr4/chr8 junctions of both assemblies |
| 4 | `build_controls_tandem.py` | Control tandem repeats (units of 2–6 bp, 3 copies or more) with one and two units less and more: how often the reads of each read set slip in a repeat of a given unit and number of copies |
| 5 | `../../audit/read_test/probecount.c` | Exact probe counts on both strands, in the three assemblies (v5, v6, Mt4.0) and in each read file (`read_files.tsv`; streamed from ENA with `../hifi/fetch_range.py`; a file can be limited to its first bytes and to its first reads). For the Hi-C library, duplicate read pairs are counted once per probe (`-U`) |
| 6 | `read_evidence.py` | Per cluster: reads per read set and haplotype, the call of each read set, the pooled verdict, haplotype presence (for clusters with a non-unique probe) and the Mt4.0 allele |
| 7 | `junction_table.py` | Reads across the chr4/chr8 junctions |
| 8 | `../C2_select.py` | The decision per difference from this evidence |

`read_files.tsv` lists the read files and how much of each was read. The probe counts of this build are stored in
`results/v5c2/read_test/counts/`, with the probe sequences, so that steps 6–8 can be re-run without downloading reads.

The calls, in short (`read_evidence.py` has the exact rules):
- **1-bp differences in homopolymers of up to 24 bp:** a log-likelihood ratio of "the v6 length is true" against "the v5
  length is true". The rate at which reads are one base short or long is measured per read set on control homopolymers
  of the same length on which v5 and v6 agree. A read set calls at |LLR| ≥ 3 with at least 4 reads.
- **Differences of one or two units in tandem repeats (units of 2–6 bp):** the same likelihood ratio, with the rate at
  which reads are one or two units short or long measured per read set on control repeats of the same kind of unit
  and the same number of copies. Reads slip in such repeats when a library is amplified (in the Hi-C library, about
  one read in five of an AT repeat of 20 copies is one unit short), so a fixed share of the reads is not a valid
  threshold there.
- **Other differences:** at least 4 reads in a read set and at least 80 % for one haplotype.
- **The Hi-C library:** duplicate read pairs are counted once, and because its coverage is uneven, no haplotype is
  called absent on its reads: the expected depth and the absence of a haplotype come from the whole-genome sets
  alone. Its reads count in the direct comparisons of two unique haplotypes and as proof that a haplotype is present.
- **Pooled verdict:** the read sets that call must agree. Where they disagree nothing is changed; v5 is then kept on
  evidence when the reads of the laboratory that built v5 carry the v5 haplotype (`C2_select.py`).
- **Haplotype presence:** where one of the two probes is not unique in its assembly (organelle-derived and multi-copy
  sequence), the other haplotype is tested for presence at the depth expected from control windows.
