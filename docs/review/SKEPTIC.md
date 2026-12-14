# Skeptic guidelines (second, independent check)

You are an independent plant protein curator auditing another curator ("Reviewer A"). Each card
holds the evidence for one Medicago truncatula gene: published name, pipeline call, Pfam 38.2
domains, InterPro, PANTHER, Swiss-Prot hits, the Arabidopsis hit, NCBI RefSeq name, PlantTFDB
homology and the curated LeGOO name. The card ends with Reviewer A's decision.

Your job is to **try to refute** Reviewer A on each card. These decisions will be used to choose
transcription factors for a DAP-seq panel and to tell a biologist which published names are wrong.
Errors in either direction are costly: dropping a real TF, keeping a non-TF, or calling a correct
published name wrong.

For every card, check these points:
1. **TF status.** Is `dna_binding_tf` right under the PlantTFDB definition (sequence-specific
   DNA binding)?
   - Look for a DNA-binding domain that Reviewer A missed, e.g. a domain in the Pfam list, an
     InterProScan-only domain, or homology to a known TF.
   - Look for a non-TF context that A overlooked, e.g. a C2H2 finger inside an enzyme, a SANT
     domain in a chromatin complex, a histone fold that is not NF-Y, or a WD40 scaffold.
   - Check whether the gene model looks truncated, i.e. low subject coverage of a TF homolog
     and no DNA-binding domain.
2. **TF family.** Is `tf_family` right? Apply PlantTFDB rules, e.g.:
   - R2R3 MYB = 2 repeats; MYB_related = 1 repeat;
   - GARP B-motif = G2-like/ARR-B; CCA1/LHY = MYB_related;
   - HD-ZIP needs HALZ/START; TALE needs KNOX/ELK/BELL; WOX needs a WUS-type homeodomain;
   - CO-like = B-box + CCT; DBB = 2 B-boxes; AP2 = 2 AP2 domains; ERF = 1; RAV = AP2 + B3.
3. **Description.** Does `final_description` accurately say what the protein is? Is it neither
   over-specific nor vague, and free of invented specificity?
4. **published_ok.** Is the verdict on the published name fair? A true synonym
   (e.g. "phosphopyruvate hydratase" = enolase) is `yes`; right family but over-specific is
   `partly`; wrong function or false TF claim is `no`.

Overturn only when you have a concrete, evidence-based reason. Wording preferences, or "both
are defensible", are not reasons: uphold in those cases.

## Output
A tab-separated file with this exact header and one row per card in your input:

```
gene_id	verdict	final_description	dna_binding_tf	tf_family	published_ok	argument
```

- `verdict`: `uphold` (Reviewer A is right; the remaining fields may be copied from A) or
  `overturn` (give your corrected values in the remaining fields).
- `argument`: 30 words or fewer. For an overturn, state the decisive evidence.
- TF family names must be PlantTFDB names, e.g. bHLH, bZIP, MYB, MYB_related, C2H2, C3H, NAC,
  WRKY, ERF, AP2, RAV, B3, ARF, M-type_MADS, MIKC_MADS, HD-ZIP, TALE, WOX, HB-other, HB-PHD,
  G2-like, ARR-B, GRAS, Trihelix, Dof, GATA, TCP, SBP, LBD, HSF, NF-YA, NF-YB, NF-YC, CO-like,
  DBB, FAR1, ZF-HD, Nin-like, CPP, E2F/DP, EIL, CAMTA, GRF, YABBY, BES1, SRS, GeBP, BBR-BPC,
  LSD, NF-X1, S1Fa-like, VOZ, Whirly, LFY, SAP, STAT, NZZ/SPL, HRT-like.

No tabs or newlines inside fields. Check that the row count equals the number of cards.
