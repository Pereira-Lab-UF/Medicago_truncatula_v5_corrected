# Project notes: status, how to resume, and what to check

Working notes for whoever picks this project up, including me in a later session. Last updated
**2026-11-12**. Branch: `claude/inspiring-allen-u9oq8f`.

**Read sections 8 and 9 first.** All conclusions were audited on 2026-11-11 (section 8). Release 2 of the
corrected genome, MtrunA17r5.0c2, was built on 2026-11-12 in response (section 9) and replaces release 1.

## 1. Status

| Part | Status | Deliverables |
|---|---|---|
| v5 (MtrunA17r5.0-ANR) gene descriptions | **Done**, reviewed and pushed | `results/MtrunA17r5.0-ANR_gene_descriptions.{xlsx,tsv.gz}`, `results/transcription_factors.tsv`, `results/review_decisions.tsv`, `results/{summary,benchmarks,quality_control}.md` |
| v5 GFF3 with the corrected labels | **Done**, pushed | `results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz` |
| A17 T2T v6.0 gene set (EviAnn models + v5 labels) | **Done**, reviewed and pushed (2026-10-22) | `results/t2t/`: filtered + full GFF3, proteins, table (tsv.gz + xlsx), TF table, v5→v6 map, summary, QA, review decisions |
| v5 vs v6 comparison and reprocessing advice | **Done** (2026-10-22) | `docs/V5_VS_V6.md`, `results/v5_vs_v6/` (evidence dossier with skeptic verdicts, RNA-seq test tables, v5 genes with CDS errors), scripts `pipeline/compare_v5_v6/`, workflow scripts `review_data/v5_v6_comparison_workflow.tar.gz`; see §6 |
| Analysis bundles (v5 and v6) for RNA-seq / single-cell | **Done** (2026-10-22); zips sent to the user from the session, not in git (230 and 275 MB) | `pipeline/make_bundle.py` builds them; READMEs `pipeline/bundle_README_{v5,v6}.md`; see §5 |
| Corrected v5, release 1 (MtrunA17r5.0c) | Done (2026-10-22), **superseded** by release 2 | `results/v5c/`; pipeline at commit `29bd5e1`; see §7 |
| Audit of all conclusions | **Done** (2026-11-11) | `docs/AUDIT_REPORT.md`, `results/audit/`, `pipeline/audit/`; see §8 |
| **Corrected v5, release 2 (MtrunA17r5.0c2) + bundle + issue report for the v5 authors** | **Done** (2026-11-12). This is the bundle to use. Zip sent from the session, not in git | `pipeline/v5c/` (run with `run_v5c.sh`), `docs/V5_ISSUES_REPORT.md` (generated), `results/v5c2/` (annotation, tables, evidence, read-test counts); see §9 |

### Remaining T2T steps

None. All review sets (`tf`, `qa`, `tfx`, `tfx2`, `tfx3`, `val`) are complete and archived in
`review_data/t2t_review.tar.gz`, and the final export is in `results/t2t/`. The GFFs passed
`gffread -E` and the ID/parent/bounds check. The 61,582 proteins have no internal stops.

If the rules in `T7_assemble.py` are changed again:
1. Re-run T7 → T10 → T9/T11/T12, as in the last lines of `run_t2t.sh`.
2. List any TF-relevant genes that become non-coding without a review: the check is in §1 of the
   QA logic (genes with no `review_verification`, a non-coding class, and a v5 TF or an
   `exclude: <class>` DAP-seq call).
3. Review them as a new set, `tfx4`.

### Validation results (the `val` set, unbiased: the calls as reviewed)

| Change made by the tuned rules | Coding status confirmed |
|---|---|
| protein_coding → transposable_element | 25/25 |
| protein_coding → pseudogene | 24/25 |
| protein_coding → gene_fragment | 38/40 |
| protein_coding → unsupported_orf | 19/25 |
| non-coding → protein_coding | 17/30 |

- About 359 of 4,318 changed genes are expected to have the wrong coding status.
- Most errors were among promotions to protein_coding, and the post-validation fixes correct 7 of
  those 13.
- PANTHER-only support for protein-only genes was right 6 times and wrong 5 times; it is kept.

### Final numbers

The full counts are in `results/t2t/summary.md`.

| Class | Genes |
|---|---:|
| protein_coding | 33,156 |
| unsupported_orf | 10,560 |
| ncRNA | 7,844 |
| gene_fragment | 6,494 |
| pseudogene | 2,695 |
| transposable_element | 2,501 |
| lncRNA_candidate | 685 |
| lncRNA | 598 |
| partial_model | 329 |
| readthrough | 178 |

- **Totals:** 65,040 genes; the filtered GFF keeps 41,598.
- **v5 split genes:** 1,360 v6 genes join 2,881 split v5 genes; 113 models were rebuilt from RefSeq,
  replacing 232 v5 genes.
- **v5 protein-coding genes:** 33,630 of 44,750 are protein-coding on v6.
- **TFs:** 2,104 DNA-binding TFs.
- **Review:** 1,438 genes reviewed.
- **QA** (coding status, weighted): about 11.6 % wrong before tuning, about 8.5 % after (optimistic).
- **Validation:** the tuned rules' changes were confirmed for 95–100 % of pseudogenes, fragments
  and transposons, 76 % of unsupported ORFs, and 57 % of promotions back to protein-coding (80 %
  after the two post-validation fixes). This sample holds only genes whose class changed during
  tuning; it is not the accuracy of the classes (see section 8).

## 2. How the results are produced

| Step | Command | Notes |
|---|---|---|
| v5 table | `bash pipeline/run_all.sh <data_dir> results 4` | Downloads every input and runs evidence → TF rules → naming. Then applies the review decisions, exports, evaluates and writes the QA report. The review itself is not re-run: restore `review_data/v5_review.tar.gz` first. |
| v5 GFF3 | Included in `run_all.sh` (`13_export_gff.py`) | — |
| T2T gene set | `bash pipeline/t2t/run_t2t.sh <data_dir> results 4` | Needs `run_all.sh` to have run, since it uses `<data_dir>/work`. Before the post-review steps, restore `review_data/t2t_review.tar.gz` into `<data_dir>/t2t/`. The val and tfx2 card-generation steps are documented as comments in the script. |

The authoritative methods are `docs/METHODS.md` (v5) and `docs/T2T_METHODS.md` (T2T). Review
guidelines are in `docs/review/`. Review agents were run by the Workflow scripts in
`pipeline/review_workflows/`; their hard-coded paths point to this session's scratchpad.

### Data directory used in this session

The scratchpad is ephemeral, but it shows the expected layout:
`/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad`

```
src/        downloads (INRAE r1.9 zip + iprscan TSV, GenBank, RefSeq, Ensembl, UniProt, Pfam, InterPro, PANTHER, PlantTFDB;
            src/t2t/ = figshare A17 files)                                     ~7 GB
work/       v5 evidence (proteins.faa, hits_*.tsv, pfam_domains.tsv, iprscan_condensed.tsv, tf_calls.tsv, final.tsv)
review/     v5 review (archived in review_data/v5_review.tar.gz)
t2t/        liftoff/ (v5_on_v6.gff3_polished), work/ (v6 evidence, gene_evidence.tsv, integrated_v6.tsv),
            mp/ + mp_v5/ (miniprot; mp.gff is 1.1 GB, regenerable), repair/ (rebuilt RefSeq models),
            out/ (v6_genes.tsv, v6_transcripts.tsv), review/ (archived in review_data/t2t_review.tar.gz)
tools/      bin/{minimap2,miniprot,gffread} and venv/ (liftoff)
```

### Tools and versions

| Tool | Version | Installed from |
|---|---|---|
| DIAMOND | 2.1.9 | system |
| HMMER | 3.4 | system |
| pyhmmer | 0.12.3 | — |
| pandas | 3.0.5 | — |
| openpyxl | 3.1.5 | — |
| minimap2 | 2.30 | bioconda tarball (`api.anaconda.org/download/bioconda/...`), unpacked into `tools/bin` |
| miniprot | 0.18 | bioconda tarball, as above |
| gffread | 0.12.7 | bioconda tarball, as above |
| Liftoff | 1.6.3.2 | pip, in a venv |

Environment quirks in this container:
- GitHub archive downloads are blocked unless the repository is attached to the session.
- Liftoff pins `numpy==1.21`, which does not build on Python 3.13. Install with
  `pip install --no-deps liftoff`, then install its dependencies separately (numpy, biopython,
  gffutils, interlap, networkx, pyfaidx, ujson, parasail, pysam). The venv also needs setuptools.
- Do not use `pkill -f`: it kills the calling shell.

Runtimes on 4 CPUs:

| Step | Time |
|---|---|
| Liftoff | ~4 min |
| DIAMOND per database (36 k proteins) | ~3 min |
| Pfam scan (36 k proteins) | ~35 min |
| miniprot, 22.6 k pairs | ~33 min |
| miniprot, v5 set | <1 min |

## 3. Decisions and their reasons

- **EviAnn, not BRAKER3, as the T2T base.** The BRAKER3 GFF3 that the paper describes has no gene
  features. 10,737 of its 50,232 genes carry only a 3-bp stop codon as CDS. The EviAnn file is
  well-formed.
- **Labels.** v5 labels are transferred when the protein is identical or near-identical (≥95 %
  identity, ≥90 % coverage both ways). They are recomputed with the same v5 rules (`06`/`07`) for
  changed, merged, rebuilt or new proteins. This follows the user's request to transfer rather than
  recompute where genes overlap, without carrying v5 labels onto models that changed.
- **Classes over deletions.** Nothing is removed. Every model gets a `gene_class`. The filtered
  GFF keeps protein_coding, lncRNA and ncRNA; the `.all` GFF keeps everything.
- **Rule tuning on the QA sample** (see `docs/T2T_METHODS.md` §7). The validation sample (`val`)
  is the unbiased check.
- **Dropped.** A RepeatMasker-coverage TE rule fixed nothing in QA and mis-hit real gene families.
  Restricting the pseudogene test to disablements inside the CDS made results worse.
- **Gene IDs.** New IDs are `MtA17v6_ChrNg000010`, in chromosome order and steps of 10.
  Cross-references are kept to EviAnn, BRAKER3 (the published protein IDs) and v5.
- **Organelle genes.** v5 chloroplast and mitochondrial genes are not carried over: v6 has no
  organelle sequences.

## 4. Open issues and ideas

- InterProScan was not run on new v6 proteins. Their names come from Swiss-Prot, Arabidopsis, Pfam
  and PANTHER copied from near-identical v5 proteins. Running InterProScan, locally or through the
  EBI service, would improve names and TF calls.
- WRKY3-like MtrunA17_Chr1g0188941 is, on v6, a disabled tandem copy (pseudogene). The intact
  WRKY gene next to it (MtA17v6_Chr1g055800) is a v5 split model that EviAnn joined.
- Rebuilt AIL7 (MtA17v6_Chr8g044520). The review corrected its family to AP2 and found the
  rebuilt model mis-spliced: miniprot missed two RefSeq introns. Rebuilt models under 97 % identity
  to their RefSeq protein (4 genes) now carry a "possible mis-splicing" flag and the DAP-seq advice
  "include, but check the gene model". Fixing their exon structure, e.g. from RefSeq's own
  exon coordinates, would be a good next step.
- Small TFs are often matched by their homologs only over the DNA-binding domain, so the fragment
  rule over-calls them as fragments: only 53 % of the TF exclusions it caused were confirmed. All
  of these genes were reviewed individually, so the TF table is right, but the rule itself could
  exempt genes with a complete DBD.
- The residual QA error is concentrated in v5-identical models that are pieces of broken genes, and
  in protein-only "new" models. Gene-family–level pseudogene detection would help: align the full
  family member across neighbouring pieces.
- Possible extension: re-run current EviAnn with the authors' long-read cDNA data (NGDC
  PRJCA042220). This was not done; it would require downloading the raw reads.
- The v5 table's QA and benchmarks are in `results/quality_control.md` and
  `results/benchmarks.md`. Neither changed in the T2T work.

## 5. Analysis bundles

`pipeline/make_bundle.py` assembles, per version, a folder with:
- the genome and chromosome sizes;
- the GFF3 and three GTFs (`all`, `counting`, `scRNA`);
- gffread transcript, CDS and protein FASTA;
- `tx2gene.tsv`, `gene_annotation.tsv.gz`, `gene2go` (two formats), the TF table, the description
  table and `v5_to_v6.tsv`;
- the README (`pipeline/bundle_README_<v>.md`) and `md5sums.txt`.

The scripts it calls:

| Script | Role |
|---|---|
| `gff_to_gtf.py` | GFF3 → GTF. It adds `gene_name`, `gene_biotype` (v6: `gene_class`), `transcript_biotype` and, for v6, `gene_source` (EviAnn / rebuilt / v5_liftoff). |
| `gtf_resolve_overlaps.py` | Makes the counting GTF: greedy by priority (biotype rank → source → CDS length → exon length). A gene is dropped when its exons share ≥ 20 % with a kept gene on the same strand, or ≥ 50 % when both are protein-coding. For v6 it also drops `partial_model` and `readthrough`. The dropped genes are listed in `counting_gtf_excluded.tsv`. |
| `check_gtf.py` | Structural checks. All GTFs pass. |
| `simulate_counting_test.py` | Simulated reads with minimap2 and featureCounts 2.0.8. For the 544 genes that had overlapped a dropped model, correct assignment rose from 68 % (all GTF) to 94 % (counting GTF); random genes were at 96 %. |

What the bundles contain:
- **v6 organelle add-on.** v5 `MtrunA17CP` and `MtrunA17MT`, with their 326 r1.9 gene models
  (`organelles_A17_v5_CP_MT.*`). The user concatenates them with the nuclear files, and the
  README gives the commands. Without them, organelle reads land on NUPTs and NUMTs.
- **v6 GO.** Copied from the v5 gene(s) of each protein-coding v6 gene, following `v5_gene_ids`
  or the "identical protein at another locus" label source. 29,365 of the 32,976 protein-coding
  genes in the counting GTF have GO terms.
- **v5 GO.** The INRAE `Ontology_term`.
- **v5 transcript bounds.** One r1.9 mRNA (`MtrunA17_Chr0c30g0494111`) extends past its only exon.
  The GTF takes transcript bounds from the exons.

Tools: gffread 0.12.7. For the test only: minimap2 2.30 and subread 2.0.8 (bioconda tarball
`subread-2.0.8-h577a1d6_0`).

**Getting files out of the cloud session.** Files are sent with the session's file-sharing tool,
which gives a download card in the Claude app. Everything in `results/` can also be downloaded from
the GitHub branch.

## 6. v5 versus v6 comparison

The comparison is in `docs/V5_VS_V6.md`. It rests on three parts:

**Whole-genome alignment.** minimap2 asm5, both directions. Whole-chromosome queries ran out of memory on the 15 GB machine,
so the queries were split into 1-Mb chunks.

**RNA-seq test.** The first 3 M read pairs of 7 PRJNA554677 runs, mapped to both genomes with the same pipeline.

**Two Workflows.**
- The first workflow analysed four dimensions, each recomputed independently by a skeptic: novel sequence, v5 base errors,
  gene content and model changes. The skeptics corrected several values, and the dossier uses the corrected ones.
- The second workflow was a decision panel of four use-case judges plus a devil's advocate. Its final critic agent hit a
  usage limit, so the critique was done by hand.

Things worth knowing when coming back:
- **cs strand.** The minimap2 cs tag is on the target + strand for '-' alignments. My brief to the agents said otherwise; the
  agents found and verified this.
- **chr4/chr8 arms.** The distal arms of chr4 and chr8 are swapped between v5 and v6. Resolved by the audit: v5 has the
  known A17 translocation and so do four independent A17 read sets; v6 does not (section 8).
- **Organelle reads.** Even with the add-on, organelle reads multi-map because of the 99.9 %-identical NUMT on chr5 and the
  near-identical NUPTs. Mitochondrial MAPQ ≥ 10 reads collapse on v6. The bundle README in the repository now says so, but
  the zip already delivered (2026-10-22) does not.
- **Gene map at tandem duplicates.** At tandem duplicates (e.g. chr6 47.7 Mb), `v5_to_v6.tsv` attaches the v5 IDs to the
  inserted copy, not the syntenic one: 43 v5-labelled genes lie in unaligned sequence. A possible fix is to prefer syntenic
  copies when transferring IDs.
- **Policy-driven pseudogene calls.** 29 curated genes with an identical protein are called pseudogenes (e.g. MtLb9, MtMAPK14,
  MtDML1); this is classifier policy. A possible refinement is to exempt curated genes with an intact, identical ORF.
- **rDNA array.** The rDNA array models (chr5:35.83–37.38 Mb) should be flagged in a future bundle revision.

## 7. Corrected v5 (MtrunA17r5.0c)

The user chose to keep working on v5 and asked for:
- the best possible v5, with v6-only genes projected, split genes fixed and sequence errors fixed (the chr4/chr8 arm swap
  is ignored: no QTL/GWAS planned);
- a README of the differences from the published v5;
- a report for the v5 authors with a full trail of how each issue was detected and fixed.

How to rebuild and where things are:
- **Build:** `pipeline/v5c/run_v5c.sh` runs C0–C9 plus Liftoff. Its README lists every step and output.
- **Outputs:** the data-dir outputs are in `<data_dir>/v5c/`; the bundle is `<data_dir>/v5c/bundle/MtrunA17r5.0c_bundle.zip`.
- **Repository copies:** the annotation, tables and evidence are in `results/v5c/`. The FASTA is not committed: it
  exceeds GitHub's file limit and is fully defined by the published v5 + the corrections VCF + the masked BED
  (`C9_validate.py rebuild` checks this).

Things worth knowing when coming back:
- **Policy.** Only directional error classes are corrected: v6 insertions < 50 bp in one-sided contexts, and SNVs in
  organelle-derived copies. RNA-seq votes for v5 veto a correction, except at organelle sites. An insertion within 30 bp
  of an uncorrected difference is not applied (iterative), which avoids hybrid sequence at compensating indel pairs.
  `C2_select.py` is the single place to change any of this.
- **Liftoff cache.** Liftoff reuses `<target>.mmi` silently. A stale index from an earlier genome shifted all projected
  coordinates once (merges fell from 1,414 to 296). `run_v5c.sh` deletes the `.mmi` and `.fai` first.
- **Partial merges.** A v6 model that covers only some of its listed v5 pieces merges the covered ones. If it covers just
  one piece, it replaces it only when ≥ 10 % longer or when the v5 model is broken. Single-piece RefSeq rebuilds go through
  the normal merge path.
  - MtCMT2 (`MtrunA17_Chr8g0369351`) is a 181-aa piece that the corrections disrupt. The real CMT2 protein (826 aa,
    identical to RefSeq) is the neighbour `MtrunA17_Chr8g0369361`.
- **Determinism.** C6 output does not depend on the hash seed. Set iteration only affected log messages, now sorted.
- **Validation results:**
  - re-alignment: 46,103 → 8,352 differences;
  - back-mapping: 99.97 % of r1.9 boundaries map back exactly;
  - RNA-seq: assigned reads +0.5 points, DE Jaccard 0.97;
  - rebuild from the VCF: identical.
- **Counting runs.** The RNA-seq counts on v5c are in `<data_dir>/cmp/rnaseq/counts/*_v5c.*`. `map_count.sh` deletes the
  SAM files, so changing the annotation means re-mapping (about 5 min per sample).
- **Possible next steps:**
  - fix the 6 disrupted models whose v6 counterpart is coding (listed in the report, section 4.6);
  - use syntenic copies for the masked-contig pieces of 3 merges;
  - give new genes GO terms (e.g. from InterProScan).

## 8. Audit of the conclusions (2026-11-11)

The user asked for a detailed review before making the results public. Report: `docs/AUDIT_REPORT.md`. Evidence:
`results/audit/`. Code: `pipeline/audit/`.

**How it was done.**
- Six independent reviewers (fresh agents, one claim group each, told to recompute from raw data with their own code):
  `audit-seq`, `audit-merge`, `audit-class`, `audit-tf`, `audit-facts`, `audit-code`. Briefs in `pipeline/audit/briefs/`.
- My own read test: exact allele probes counted in public A17 Illumina WGS reads of four stocks (`pipeline/audit/read_test/`).
- I re-checked the reviewers' main findings against raw data before accepting them.

**What it found** (details and numbers in the audit report).
- Sequence corrections: confirmed (99.5 % of 13,403 decided sites; Mt4.0 94.9 %). Unverifiable in homopolymers over
  about 22 bp. 64 corrections are wrong. The asymmetry table that justified the policy was not like for like.
- Differences left as in v5 (deletions, other SNVs, complex differences): mostly v5 errors too.
- Organelle-derived SNVs: confirmed (234 of 235 testable). Mechanism unknown.
- chr4/chr8: v5 is right for A17; v6 lacks the translocation.
- Merges: 718 solid, at least 79 false (tandem copies fused), 8 not splits. Cause: the RefSeq-identity acceptance rule in
  `pipeline/t2t/T4_gene_evidence.py` does not check that the RefSeq protein spans the pieces.
- Classes: about 90 % agree with NCBI; about 1,080 reclassified genes have independent coding evidence; "unsupported ORF"
  ignores INRAE's transcript evidence; the transposon rule has false positives; 20 INRAE hand-made models overridden.
- TF labels: biology holds; 1,094 of 1,383 names say "transcription factor"; NF-YC1–4 are false negatives.
- v6 annotation: EviAnn is not the published annotation; the BRAKER3 GFF3 is an export loss, not a wrong gene set.
- Files: genome and chains correct; VCF unsorted and not BGZF; 4 splice sites broken; original-coordinate GFF3 incomplete.

**What was changed in the repository.** Documents only: the issue report was rewritten, and `README.md`,
`docs/V5_VS_V6.md`, the bundle README source and `results/v5c/README.md` were corrected. Release 1 (annotation, tables,
bundle zip) was **not** rebuilt, and the zip delivered on 2026-10-22 still contains the old `ISSUES_REPORT.md`.

**Open decisions (asked of the user on 2026-11-12).**
1. Change the genome again in a second release (revert 65 sites, add about 650–1,400 read-supported corrections, fix
   the contig-12 copy)? Users of release 1 would have to re-align.
2. Label transcribed short ORFs as lncRNA candidates?
3. What to send to the genome authors, and when.
4. Carry the 107 label corrections of the v6 review back to the label-only v5 files? (Asked earlier, not answered.)

**If a second release is built**, the changes are listed in `docs/AUDIT_REPORT.md` section 6. Inputs that exist already:
- `results/audit/tables/site_evidence.tsv.gz`: the per-site read verdicts to drive `C2_select.py` (column `audit_call`);
- `results/audit/tables/merges_false_or_not_a_split.tsv` and the guards proposed by `audit-merge` (reject pieces that
  are ≥ 70 % identical over ≥ 70 % of the shorter one, require the RefSeq protein to be at the locus and to overlap every
  piece, reject a merged protein no longer than its longest piece);
- `results/audit/tables/v5c_release1_gene_flags.tsv.gz`: every gene to revisit.

**Things worth knowing when coming back.**
- **Read data.** ENA FASTQ over HTTPS runs at 1–2 MB/s and resets; `fetch_ordered.py` fetches ordered chunks with
  retries. Only 26 % of SRR8468999 (the deepest set) was used. The SRA toolkit could not be installed in the session.
  The probe counts per read set are committed (`results/audit/read_test/counts/`), so the analysis re-runs without
  downloading.
- **Two bugs I made and fixed during the audit:** a probe builder that applied an insertion and an SNV at the same position
  in the wrong order, and an organelle-site filter that also matched the reason "SNV outside organelle-derived copies".
- **Subagents cannot write report files**; their reports were saved from the hand-back messages.
- **Mt4.0 gene IDs** are a quick check of chromosome arms (`Medtr4g…` on v5 Chr4).

## 9. Release 2: MtrunA17r5.0c2 (2026-11-12)

After the audit the user wrote: "I want to perform all fixes to make this genome as correct as we can. Then, give me a
new bundle, with the assembly (FASTA), the annotation (both GFF3 and GTF), and any evidence that I would need to support
the fixes made." The user plans to contact the genome authors and may meet them at a conference in December 2026.

**What release 2 is.** The published v5 with every base change decided on reads or on a second assembly (and, since
the second build, on the long reads of the v6 plant with a rule validated by independent reads), and the annotation
rebuilt with the rules the audit asked for. Report: `docs/V5_ISSUES_REPORT.md`; what was done about each
audit finding: `docs/AUDIT_REPORT.md` section 9. All numbers of those two documents and of the bundle README are
filled in from the build (`pipeline/v5c/C8b_readme.py`; `results/v5c2/numbers.tsv`).

**Design decisions and their reasons.**
- **Evidence order per site:** reads of five other A17 read sets → Mt4.0 → class rule → long-read rule →
  re-alignment check. The exact
  rules are in the docstring of `C2_select.py`; they were tightened twice on 2026-11-12, first after my own
  cross-check against the re-alignment, then after the independent review (below).
- **A class rule** needs ≥ 90 % v5 errors among ≥ 20 read-decided members and a lower 95 % Wilson bound ≥ 80 %
  (`MIN_F`, `MIN_N`, `MIN_LB`). The bound was added because the dinucleotide class reached exactly 36 of 40 once the
  evidence was cleaned up, which would have added 2,400 corrections on a knife-edge. In the first build,
  dinucleotide repeats, homopolymers of 20 bp and more and multi-base changes stayed unresolved; the second build
  corrects the dinucleotide repeats of 3–19 copies with the long-read rule and leaves the long repeats unresolved
  (below).
- **Mt4.0 = v5 is not evidence in homopolymers of 8 bp or more** (measured: 84–94 % of such read-decided sites are v5
  errors).
- **Presence tests are the weakest evidence.** "v6 haplotype present" (R2) is applied only where v5 holds more copies
  of the v5 haplotype than v6: otherwise v5 may hold one copy of a duplication of which v6 holds two, and the
  "correction" swaps one real copy for the other. "v5 haplotype absent" (R3) needs the v6 haplotype to be seen
  (reads often miss low-complexity sequence entirely). Both, and the class rules, must be confirmed by the
  re-alignment (`C3e_realignment_veto.py`: no remaining difference within 3 bp, exactly one alignment over the site).
- **Nothing is changed where the reads carry both haplotypes or the read sets disagree.** Earlier the read set of the
  v5 lineage decided conflicts; the review showed real differences between seed stocks at such sites.
- **Disrupted models:** v6 model → lifted RefSeq model → CDS re-fitted with miniprot (`C5b_refit.py`) → read-through
  merge with the adjacent gene (a split that the correction heals; MtCMT2 is one) → pseudogene with a flag.
- **Merges:** the audit's verdicts are data (`data/merge_review.tsv`), and so are the reviewer's
  (`data/merge_exclusions_release2.tsv`). Guards: tandem copies (two tests), a protein shorter than a piece, shared
  pieces with a false merge.
- **IDs are stable between releases:** new genes keep their release-1 IDs (`data/release1_new_gene_ids.tsv`).

**Independent review of release 2 (2026-11-12).** Two Fable agents (xhigh) reviewed a complete build with their own
code: `results/v5c2/review/` (reports), `pipeline/v5c/review/` (briefs, their scripts), `docs/AUDIT_REPORT.md` section
9.5 (each finding and what was done). They reproduced the genome, all decisions and the tables, and found about
1,000 corrections resting on weak evidence and about 30 wrong annotation outcomes; the build was redone with their
recommendations (36,216 → about 33,300 corrections; 1,343 → about 1,320 merged genes). The agents hit the user's
usage limit once and were resumed with SendMessage; a third review (documents and bundle, `BRIEF_docs.md`) was
prepared and not run, to save usage.

**NCBI comparison (2026-11-12, the user's last request).** `docs/NCBI_COMPARISON.md`, generated from
`pipeline/v5c/ncbi/` (N1: sequence identity; N2: annotation). Result: NCBI's sequence (GCA_003473485.2 /
GCF_003473485.1) is identical to the INRAE FASTA, so no sequence error is fixed there; NCBI's RefSeq annotation
(RS_2025_04) repairs a few dozen of them at the model level only, and already has most split genes as one gene and
most of the added protein-coding genes. NCBI's records as read on that day are in `results/v5c2/ncbi_records/`.

**Second build of release 2 (2026-11-12, later the same day).** I had told the user that relaxing the class rules
would correct a few thousand more sites at the price of some wrong changes. The user answered: "Yes, I want that. The
goal is to have the best genome possible. If you have enough evidence, fix those issues as well.", then "Take
advantage of the data available from v5 and v6 to make those corrections, if that improves the results." and "The v6
is long reads. Do not use the compromised v5 PacBio since we know there are issues".
- **What was added.** (1) A long-read test, `pipeline/v5c/hifi/`: the PacBio HiFi reads of the v6 plant (GSA
  CRA027262 / CRR1954560, 21 GB BAM at download.cncb.ac.cn, 93-fold) are streamed (never stored; 12 MB/s with 36
  connections) and searched for both haplotypes of every cluster; reads are placed at the locus with unique 31-mers
  ("tags"), which keeps out organelle reads and other copies. (2) A fifth Illumina read set, EPISYM: ChIP-seq input
  DNA of A17 from the BioProject of the v5 assembly (the v5 laboratory's own stock; 76-bp reads). (3) Rule H, the
  long-read rule, in `C2_select.py`.
- **What the long reads showed.** They agree with the independent reads wherever those carry the v6 haplotype, so v6
  is right about its plant. But where the independent reads carry the v5 haplotype, the long reads mostly carry the
  v6 haplotype: the v6 plant really differs from the other A17 plants (about 220 clusters; single-base differences
  and repeat lengths). The v6 plant also lacks the chr4/chr8 translocation: its reads cross both v6 junctions at
  normal depth and no v5 junction. So "the long reads carry the v6 haplotype" is not proof of a v5 error.
- **Rule H** therefore corrects only classes in which ≥ 90 % of ≥ 20 read-decided members with the v6 haplotype in the
  long reads are v5 errors (support in `long_read_rule_support.tsv`). Single-base differences do not pass (about a
  third are real differences) and are never corrected by H on their own; clusters are classes of their own and pass.
  H has the bars of the class rules, plus "independent reads carry v5 and none carries v6", and is subject to the
  re-alignment check. About one in twelve of the dinucleotide corrections is expected to be a real difference between
  the plants; this is stated in the documents, and the corrections carry `EVID=long_reads`.
- **Rule H was tightened before delivery, after my own cross-check of its corrections** (same day; nothing of the
  wider version was delivered). The first version let a class without 20 tested members take the numbers of wider
  classes, up to "all insertions in repeats" (2,449 of 2,459, dominated by 1-bp insertions in short homopolymers).
  That had corrected 565 single differences in homopolymers of 20 bp and more, 353 multi-base additions to
  homopolymers and 1,280 dinucleotide repeats of 20 copies and more, none of which independent reads test. What can
  be measured there is unlike the short repeats: Mt4.0, where it carries one of the two alleles, agrees with v6 at
  91–92 % for 2-bp units of 10–19 copies but 89 % at 20–24, 82 % at 25–29 and 77 % at 30–39; in homopolymers the
  direction of the differences fades (95 : 1 at 12–19 bp, 3 : 1 at 22–29 bp, 1.3 : 1 from 30 bp) and Mt4.0 has the v5
  length at 14–42 % of them; the multi-base class has 8 of 10 tested members. Now: a class is decided by its own
  tested members or by its family only (same kind of repeat, lengths the reads test: runs of 0–3 bp, homopolymers of
  4–19 bp, fewer than 3 copies of one unit size); repeats of 2-bp units are split at 20 copies; homopolymers of 20 bp
  and more have no family (`family()`, `LONG_RUN`, `LONG_COPIES` in `C2_select.py`). Rule H now corrects 1,733
  differences at 675 sites (1,308 in 250 clusters, 363 dinucleotide repeats of 3–19 copies, 62 others; about 35
  sites expected wrong). The long repeats stay unresolved; 1,950 of them are marked as candidates (`LRC` flag in the
  VCF of the differences that were not applied, column `long_read_candidate`: clear long-read verdict, Mt4.0 not v5,
  no bar, only the class untested; about 82 % expected to be v5 errors by the Mt4.0 shares), and do not overlap the
  corrections (checked by `C9b_check_bundle.py`), so the user can still apply them. Three smaller guards came from
  the same check:
  (1) rule H needs a long-read log-likelihood ratio of 20 (`MIN_LLR_H`; among verdicts of 10–20, Mt4.0 carries the
  v5 allele twice as often); (2) a repeat verdict needs the allele in at least half the share of placed reads that
  control repeats show at the exact length (`MINFIT` in `H2_evidence.py`); (3) loci with more than twice the control
  number of placed long reads are flagged (`hifi_flag`: copies that v6 holds once, e.g. 585 placed reads with 22
  carrying the v6 allele) and get no rule C, H, M2 or R2. The lesson is the audit's own: a class may only borrow
  support from classes that are like it.
- **Verdict of the long reads** (`H2_evidence.py`): for length differences of homopolymers and dinucleotide repeats a
  likelihood ratio with control repeats (HiFi reads show the exact length of a 20-bp homopolymer in only 60 % of
  reads); for other clusters the exact v6 allele against the exact v5 allele, and the allele must be in more than half
  of the placed reads (clusters with two long repeats scatter over many lengths).
- **Rule M2 (Mt4.0 in multi-copy sequence).** `hifi/H3_mt4_check.py` runs the same scanner on the Mt4.0 assembly and
  gives the Mt4.0 allele in the one copy that the tags place at the locus. Where the exact probes of the read test
  give no Mt4.0 allele (a probe is not unique, or too long), C2 uses that allele: v6 → corrected (not where the long
  reads speak against it or a ≥ 50-bp difference is close; subject to the re-alignment check), v5 → kept (not in
  homopolymers). It agrees with independent reads at 99.6–99.9 % of the clusters where it shows the v6 allele. The
  support tables of the class rules and of rule H keep the probe-based Mt4.0 groups (`mtgroup_probe`): with the placed
  copies in the grouping, the dinucleotide class crossed the class-rule threshold on 31 of 33 sites, which would have
  corrected repeats without any long-read verdict.
- **Annotation.** Three genes of the masked contig 12 (EF-1-gamma, a prolycopene isomerase, a DExH-box helicase) had
  only broken pieces as chromosome copy in release 1 and in the first build. C6 now merges pieces that all lose their
  reading frame on the corrected sequence and share one intact v6 model (`merge_support` "the pieces share one v6
  model ...").
- **A17 or R108? (asked by the user after delivery: "the V6 sequenced two genotypes, the R108 and the jemalong A17.
  V5 is Jemalong A17. Did you account for that?")** The v6 project (PRJCA042220, "Two complete telomere-to-telomere
  Medicago genomes") deposited both accessions under GSA CRA027262: runs CRR1954560–67 and CRR1954568–74. I had taken
  CRR1954560 as the A17 HiFi run from the order of the deposit and the sample list of the project page (eight A17
  samples, seven R108 samples; the run pages sit behind a browser check), and had not proven it. Now proven with the
  sequence (`hifi/H4_genotype_check.py`; `results/v5c2/long_read_test/genotype_check/`): an independent R108 assembly
  (R108 v1.0, GCA_002024945.1) differs from A17 in 2,373 of the 2,963 control windows; the reads of CRR1954560 hold
  the A17 sequence at all of them (70 reads on average), the first 2 GB of CRR1954568 at 7 of them (and at 8 reads per
  window where R108 is identical). So CRR1954560 is A17 and CRR1954568 is R108, and no R108 data entered the work
  (assembly and annotation files are the `A17_T2T.v6.0` ones; the five Illumina sets all cross the A17 junctions).
  This mattered most for the chr4/chr8 result, because R108 has the arrangement without the translocation: none of the
  19 probes across the v6 chr4 junction exists in R108 (assembly or reads), the A17 run matches all of them, and v5 and
  v6 are as similar next to the junctions as elsewhere. The plant sequenced as "A17" for v6 really has A17 sequence in
  the arrangement without the translocation. Careful when adding data to `<data_dir>/v5c2/hifi/scan/`: H2 reads every
  `*.obs.gz` there as A17 reads; the R108 slice is kept in `hifi/genotype/`.
- **Not done.** The v5 PacBio RS II reads were not used (user's instruction; they are the source of the errors).
  The ONT reads of v6 were not used (HiFi suffices). The second build was not reviewed independently.
- **Practical.** ENA was unstable that day (two of three connections reset), so EPISYM was limited to the first reads
  of each file (`max_reads` in `reads/read_files.tsv`; `probecount -n`). The GSA "browse" pages need a browser check,
  but `https://download.cncb.ac.cn/gsa4/CRA027262/` lists the files.

**Third build of release 2 (2026-11-13).** The second build said that about 35 of the 675 sites of its long-read rule
were expected to be real differences between the plants. The user asked whether those could be fixed ("Can we fix
those or are they expected statistically and we do not known which ones?"); I answered that it takes independent
reads at the sites, named the unused public reads of a Hi-C library labelled A17 (SRR20307482, Lanzhou University,
PRJNA771923) as the way to get them, and the user said "Yes, run option 2 if possible."
- **The read set.** One interleaved gzip file of 61 GB at ENA (registered as PacBio "subreads"; it holds 2×150-bp
  Illumina pairs). It cannot be resumed. The first stream ran 2 h 20 min at 5–6 MB/s and was killed at 81 % by a
  restart of the container; the counter's checkpoint at 905,000,000 reads was used, and the read set is defined as
  "the first 905 M reads" (`-n` gives the same counts). Later streams ran at 8–10 MB/s; parallel streams do not slow
  each other.
- **Which plant.** A17 with the chr4/chr8 translocation: it matches the control probes that R108 lacks, all 38
  probes across the two v5 junctions and none across the v6 junctions (`hifi/genotype/`).
- **What a deep, amplified library needs** (all in `reads/read_evidence.py` and `probecount.c`): duplicate read
  pairs counted once (`-U`); no absence concluded from it; and a slippage model for tandem repeats
  (`reads/build_controls_tandem.py`: 9,884 control repeats with one and two units less and more, counted in every
  read file in a second pass). With the old threshold of 80 %, 1,498 clusters looked like "both haplotypes"; with
  the model 306. The five whole-genome sets slip as well (their profiles are in `evidence.summary.txt`).
- **Two mistakes of my first run**, found by comparing every decision with the second build
  (`data/second_build_decisions.tsv.gz`; a comparison like that is worth doing after any change of evidence):
  1–3 error reads among several hundred counted as "haplotype present" (took rule R3 from about 530 corrections);
  and the expected depth of a probe across a tandem repeat was that of ordinary sequence, so "0 reads where 9 are
  expected" barred about 250 corrections. Both fixed before the build.
- **Result.** 36,398 corrections (35,729 before): 29,257 on reads at the site (22,017 before), 3,997 on Mt4.0,
  2,177 by class rules, 967 by the long-read rule. Of the 675 sites of the second build's long-read rule the reads
  now decide 289: 266 are v5 errors, 23 are real differences (8 %) and are v5 again; 218 are still corrected by a
  rule and 168 are unresolved again. Of the 1,950 candidates the reads decide 301 (38 real, 13 %); 136 long
  homopolymers are corrected by the class rule.
- **What the test did to the rules.** Homopolymers of 20–29 bp now pass the class rule (98 of 99 and 55 of 57
  read-decided sites are v5 errors). Repeats of 2-bp units fail everywhere: 85 % v5 errors at 3–19 copies (it was
  28 of 31 in the second build, just over the bar), 77 % at 20–29. So no dinucleotide repeat is corrected by a rule
  any more, and the classes are split by copy number. The clusters of single-base differences of the second
  alignment fail too (89 %).
- **A new exception in `C2_select.py`:** reads with both haplotypes, most of them v6, plus Mt4.0 v6 (exact probes)
  plus long reads v6 → corrected (level M, reason says so).
- **Not reviewed independently.** The remaining fifth of the read file was not counted.
- **Bundle of the third build:** `MtrunA17r5.0c2_bundle.zip`, 287 MB, md5 `1166e83d48015b2c140dc2e361dbeb13`
  (sent to the user in the session; not in the repository). 47 structural checks, 0 failed.

**How to rebuild.** `bash pipeline/v5c/run_v5c.sh <data_dir> 4`, then `bash pipeline/v5c/copy_to_results.sh <data_dir>`.
- `<data_dir>/v5c/` = the release-1 build (stage A makes it; release 2 needs its events, decisions and the alignment
  of v6 to it), `<data_dir>/v5c2/` = release 2 (`pass1/` = first-pass genome and its alignment).
- The read counts are in `results/v5c2/read_test/`; unpack them to skip 3 h of downloads.
- `UNTIL=D|E|F` stops after a stage; `FROM=G` makes only the bundle from a complete build. Liftoff output, the validation alignment and the RNA-seq counts are reused only
  while the genome (and counting GTF) checksum is unchanged.

**Things worth knowing when coming back.**
- **Never edit `run_v5c.sh` while it runs** (bash reads the file as it goes). I kept a `.next` copy and swapped it in.
- **Background commands stop after 2 hours** and the worker restarted twice in this session; the stages are
  restartable for that reason. Three ENA streams in parallel ran at about 3 MB/s each.
- **`pkill -f` / `pgrep -f` kill the calling shell** in this environment; kill by PID.
- **The SRA toolkit could not be installed** (denied); ENA FASTQ over HTTPS works.
- **`EditMap`** (in `v5c_lib.py`) is the coordinate map with deletions; `Mapper` is the insertion-only map of release 1
  and is still needed to read the release-1 alignment.
- **RefSeq writes a repaired frameshift as two CDS segments 1–2 bp apart**; `lift_segments()` joins them, so a RefSeq
  model is valid on the corrected genome only where the correction removed the need for the repair.
- **An independent structural check** (`C9b_check_bundle.py`, own parsers) runs on the bundle in every build.

**Open points for the user.**
1. The long-read rule makes v5 identical to the v6 plant at its sites (967 corrections at 223 sites in the third
   build; about 3 sites are expected to be real differences). A stricter genome is the published v5 plus the VCF without
   the records tagged `long_reads`. Still unresolved: single-base differences in multi-copy sequence, deletions in
   repeats, clusters with bars, and length differences of dinucleotide repeats and of the longest homopolymers.
   1,480 of these are flagged `LRC` (the long reads carry the v6 length and nothing speaks against it). The reads
   of the third build measured what was a guess before: about three in four are v5 errors (85 % in dinucleotide
   repeats of 3–19 copies, 77 % at 20–29, 67 % where several bases are added to a homopolymer). I recommended not
   applying them; the user has not decided. Applying them needs a rebuild.
5. The plant sequenced for v6 is not the plant of v5: it lacks the chr4/chr8 translocation and carries private
   variants. Worth raising with the authors of both genomes.
2. The label-only v5 files of the first deliverable were not changed; release 2 carries the 35 description backports
   and the TF-table fixes (`data/label_fixes.tsv`).
3. What to send to the authors. My suggestion: the issue report, the NCBI comparison, the two VCFs, the per-site
   evidence table and the read-test counts; the annotation changes as proposals with their evidence tiers. The
   sequence corrections and the organelle-derived copies are the new part; most annotation findings are already
   visible in NCBI's own annotation.
4. The documents and the bundle were proofread by the building session only, not by an independent reviewer.
