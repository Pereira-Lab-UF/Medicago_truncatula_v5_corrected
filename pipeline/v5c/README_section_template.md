## Corrected v5 genome and annotation (MtrunA17r5.0c2)

{{name}} (release 2, third build, {{build_date}}) is the published v5 assembly with its base errors corrected wherever
the evidence shows them, and with its annotation revised. It keeps the same chromosomes, contigs and r1.9 gene
IDs, and coordinates differ by at most {{chr_max_kb}} kb per chromosome (chain files provided). Release 1
(MtrunA17r5.0c, 2026-10-22) is superseded; `docs/AUDIT_REPORT.md` says why, and its section 9 lists what release 2
did about each finding.

| Change | Scale | Evidence |
|---|---|---|
| Bases missing from homopolymers and short tandem repeats, restored | {{n_ins}} sites, {{ins_bp}} bp | {{n_ins_c_reads}} on genomic reads of {{n_read_sets}} other A17 read sets, {{n_ins_c_mt4}} on the Mt4.0 assembly, {{n_ins_c_rule}} by class rules that the reads validate, {{n_ins_c_hifi}} on the long reads of the v6 plant (long-read rule) |
| Extra bases removed | {{n_del}} sites, {{del_bp}} bp | {{n_del_c_reads}} on reads, {{n_del_c_mt4}} on Mt4.0, {{n_del_c_rule}} + {{n_del_c_hifi}} as part of clusters corrected by a rule |
| Single-base errors corrected | {{n_snv}} ({{n_org_corr}} of them in organelle-derived nuclear copies) | {{n_snv_c_reads}} on reads, {{n_snv_c_mt4}} on Mt4.0, {{n_snv_c_rule}} by the class rule for organelle-derived copies, {{n_snv_c_hifi}} in clusters corrected by the long-read rule |
| Unplaced contigs that duplicate chromosome sequence, hard-masked | 10 contigs, 276 kb | Each is a second copy of one chromosome locus |
| Split genes merged | {{n_merged_pieces}} r1.9 genes → {{n_merged_genes}} genes | Each merge carries its evidence tier; the {{n_rej_false}} false merges that the audit found in release 1 are not made |
| Models that the corrected sequence breaks | {{n_disrupted}} | {{n_dis_v6}} replaced by the v6 model, {{n_dis_refseq}} by the RefSeq model, {{n_dis_refit}} re-fitted, {{n_dis_merged}} merged with a neighbour, {{n_dis_pseudo}} pseudogenes with a flag |
| Genes absent from r1.9, added from v6 | {{n_new}} | {{n_new_pc}} protein-coding, {{n_new_lnc}} lncRNA, {{n_new_lncc}} lncRNA candidates |
| Coding status: `gene_class` on every gene | {{n_r19_noncoding}} of the {{n_r19_pc}} r1.9 protein-coding models reclassified | Disablement, fragment, transposon and support tests, overruled by independent evidence of coding ({{n_rule_cev}} genes kept) |
| Transcript-supported isoforms added | {{n_iso_added}} on {{n_iso_r19_genes}} genes | EviAnn transcript evidence; protein identical to v6 |

Not changed:
- the centromeric gaps, collapsed repeats and the rDNA array;
- {{n_unresolved}} differences from v6 that the evidence does not decide (single-base differences and clusters in
  multi-copy sequence, deletions in repeats, length differences of the longest homopolymers and of dinucleotide
  repeats). They are listed, also as a VCF, with what is known about each; the long reads of the v6 plant carry the
  v6 sequence at {{ur_lr_v6}} of them, and {{n_lrc}} length differences of repeats are flagged as candidates (`LRC`):
  about {{lrc_expected_pct}} % are expected to be v5 errors, which is not enough for this release to apply them;
- {{n_structural}} differences of 50 bp or more;
- the arrangement of the chr4/chr8 arms. v5 carries the reciprocal translocation known in A17, and so do all
  {{n_read_sets}} A17 read sets; v6 does not.

The long-read rule in one paragraph: the PacBio HiFi reads from which v6 was assembled ({{lr_cov}}-fold) show what the
v6 plant carries at each difference. That is an error of v5 or a real difference between the two plants, so the rule
corrects only classes of differences in which at least 90 % of the members that independent reads decide are v5
errors. Dinucleotide repeats do not reach that (the longer the repeat, the more often the v6 plant really differs),
so none is corrected by a rule. About {{lr_expected_wrong}} of the rule's {{lr_corr_sites}} sites are expected to be
real differences; they are marked `EVID=long_reads` in the VCF and can be left out.

The third build added a sixth read set (the reads of a Hi-C library of A17, {{cov_LZU_r}}-fold) to decide at the
site what the second build had left to rules: {{n_corr_reads}} of the {{n_corr}} corrections now rest on reads at
the site. Of the sites that the second build had corrected by the long-read rule and that the reads now decide,
{{sb_c_hifi_sites_readpct}} % carry the v5 sequence and are v5 again (`docs/V5_ISSUES_REPORT.md`, section 10).

How it was checked:
- **The genome is the published v5 plus the corrections VCF plus the masked contigs:** an independent rebuild gives
  all {{n_rebuild}} sequences identical, and all {{n_probe_corr}} corrected clusters carry the intended haplotype.
- **Re-alignment:** in uniquely aligned sequence v6 differs from the published v5 at {{re_all_mb_before}} places per Mb
  and from {{name}} at {{re_all_mb_after}}.
- **RNA-seq:** on the same reads, {{rna_assigned_new}} % of read pairs are assigned to genes, against
  {{rna_assigned_v5}} % on v5 + r1.9. Differential-expression calls match (Jaccard {{rna_jaccard}}).
- **Structure:** {{n_struct_checks}} structural checks of the genome, GFF3, GTFs, sequences, tables and VCFs pass.

Where things are:
- **Bundle:** `MtrunA17r5.0c2_bundle.zip` ({{zip_mb}} MB; not in git) holds the genome FASTA, GFF3, counting and scRNA
  GTFs, the same annotation on the *published* v5 coordinates (to re-count existing BAMs), sequences, tables, ID maps
  from r1.9 and from release 1, and the evidence record. Its README is `results/v5c2/bundle_README.md`.
- **The issues, with the evidence for each:** [`docs/V5_ISSUES_REPORT.md`](docs/V5_ISSUES_REPORT.md).
- **Did NCBI's release of the same assembly already fix them?** [`docs/NCBI_COMPARISON.md`](docs/NCBI_COMPARISON.md).
  The sequence: no. NCBI's sequence is identical to the published one, and its gene models work around
  {{corr_ncbi_cds_repaired}} of the {{n_corr}} errors. The annotation: mostly yes. One NCBI model spans all pieces of
  {{s_all}} of the {{s_total}} split genes merged here, and {{new_pc_same}} of the {{new_pc}} added protein-coding
  genes are NCBI genes.
- **Independent review of release 2:** two AI reviewers checked the first build; their reports are in
  `results/v5c2/review/`, and `docs/AUDIT_REPORT.md` section 9.5 lists each finding and what was done. What the
  second and third builds add (long-read test, long-read rule, placed Mt4.0 copies, fifth and sixth read sets,
  slippage model for tandem repeats) was not reviewed independently.
- **Rebuild:** `bash pipeline/v5c/run_v5c.sh <data_dir> 4` ([`pipeline/v5c/README.md`](pipeline/v5c/README.md)).
- **Repository copy:** the annotation, tables, evidence, read-test counts and the result of the long-read test are in
  `results/v5c2/`. The genome FASTA is
  the published v5 plus `results/v5c2/evidence/corrections_v5_coordinates.vcf.gz` plus the masked contigs;
  `pipeline/v5c/C9_validate.py rebuild` rebuilds it.
