# Reviewer guidelines: Medicago truncatula MtrunA17r5.0-ANR gene descriptions

You are acting as an expert plant protein curator. Each card in your batch file describes one
protein-coding gene:
- the **published description**, and which INRAE pipeline produced it;
- the **pipeline's evidence-based description and TF call**;
- the evidence behind it: Pfam 38.2 domains with coordinates, the InterPro family, PANTHER, the
  top Swiss-Prot hits (% identity, query/subject coverage), the best Arabidopsis hit, the NCBI
  RefSeq name at the same locus, PlantTFDB homology, and the curated LeGOO name.

The published names were often produced automatically, and are frequently wrong:
- PlantTFcat calls any protein with a vaguely TF-associated InterPro domain a "transcription
  factor" (WD40, CCHC, histone-fold, RING, ...).
- E2P2 assigns specific enzyme names from EC numbers; many are over-specific or wrong.

Your job: for **every** gene in the batch, decide the correct description and TF status, using
the evidence on the card and established knowledge of plant protein families. Do **not** browse
the web. Be decisive when the evidence is clear. Use "uncertain" only when the evidence on the
card genuinely conflicts.

## Output
Write a tab-separated file (path given in your task) with this exact header and one row per gene:

```
gene_id	decision	final_description	dna_binding_tf	tf_family	rationale	published_ok
```

- `decision`:
  - `accept`: the pipeline's description and TF call are both right (minor wording is fine).
  - `revise`: you change the description and/or the TF call.
  - `uncertain`: conflicting evidence; give your best description, prefixed "Putative" where appropriate.
- `final_description`: a concise UniProt-style protein name, no trailing period. Conventions:
  - Family-level names unless there is an ortholog-level hit (≥80 % identity, ≥80 % coverage), e.g.
    "Histone H2B", "E3 ubiquitin-protein ligase SINA-like", "Cytochrome b6".
  - When a characterized homolog has ≥50 % identity, add it as "(SYMBOL-like)",
    e.g. "WRKY transcription factor (WRKY40-like)".
  - For DNA-binding TFs, name the family, e.g. "NAC transcription factor (NAC072-like)",
    "C2H2 zinc-finger transcription factor (ZAT10-like)", "R2R3 MYB transcription factor".
  - Keep curated LeGOO names when they are consistent with the evidence.
  - Mention a notable architecture feature only when it matters, e.g.
    "E3 ubiquitin-protein ligase SINA-like with C-terminal ubiquitin-like domain".
  - Use "Uncharacterized protein" when there is no evidence.
  - Never copy an EC-derived name (e.g. "methanosarcina-phenazine hydrogenase") when the homology says otherwise.
- `dna_binding_tf`: `yes` only for sequence-specific DNA-binding transcription factors, i.e. the
  PlantTFDB definition. Otherwise `no`.
- `tf_family`: if `yes`, use one of these PlantTFDB family names:
  AP2, ERF, RAV, ARF, B3, BBR-BPC, BES1, bHLH, bZIP, CO-like, DBB, Dof, GATA, LSD, YABBY, C2H2, C3H,
  CAMTA, CPP, E2F/DP, EIL, FAR1, ARR-B, G2-like, GeBP, GRAS, GRF, HD-ZIP, TALE, WOX, HB-PHD,
  HB-other, HRT-like, HSF, LBD, LFY, M-type_MADS, MIKC_MADS, MYB, MYB_related, NAC, NF-X1, NF-YA,
  NF-YB, NF-YC, Nin-like, NZZ/SPL, S1Fa-like, SAP, SBP, SRS, STAT, TCP, Trihelix, VOZ, Whirly, WRKY,
  ZF-HD. Otherwise leave it empty.
- `rationale`: 25 words or fewer, citing the decisive evidence, e.g.
  "Histone domain (PF00125) outscores CBF/NF-Y; 98% id to M. truncatula H2B.1; not NF-YB".
- `published_ok`: is the **published** description acceptable?
  - `yes`: correct, or a true synonym, e.g. "phosphopyruvate hydratase" = enolase, "cellulase" = endoglucanase.
  - `partly`: right protein family but over-specific (an EC-derived substrate claim not supported by the evidence) or too vague.
  - `no`: wrong function, or a false TF claim.

## TF rules of thumb (these follow PlantTFDB v5)
- **Count as TFs:**
  - Proteins carrying a family's DNA-binding domain (bHLH, bZIP, MYB R2R3 = 2–3 repeats, MYB_related = 1 repeat, NAC, WRKY, AP2/ERF, B3/ARF/RAV, MADS, homeobox classes, Dof, GATA, TCP, SBP, LBD, GRAS, HSF, Trihelix, GARP, etc.).
  - CCCH (C3H) proteins without RRM/helicase domains, as PlantTFDB does. Note them as mostly RNA-binding.
  - FAR1 proteins.
- **Not TFs** (dna_binding_tf = no):
  - Histones; histone-fold proteins that are not NF-YB/NF-YC (NC2, DPB3/4, CHRAC, TAFs).
  - WD40 scaffolds (TOPLESS, LUG, splicing factors), CCHC zinc knuckles, RING/U-box/F-box E3s.
  - Kinases, PHD/SET/SNF2/Bromo/ARID/JmjC chromatin proteins.
  - Mediator, TFIID/TFIIB and RNA polymerase subunits.
  - Aux/IAA, JAZ/TIFY, OFP, LIM, BED-type transposases, mTERF, TUBBY, Alfin-like, PLATZ, single B-box BBX without CCT.
  - CCT-only (CMF/PRR) proteins, response regulators type A, SWIRM-containing SANT proteins, DnaJ/zuotin and JmjC proteins with C2H2 fingers.
- **C2H2:** a TF if the zinc fingers are the main DNA-binding module (ZAT/ZFP Q-type, SUPERMAN, JAGGED, IDD/BIRD, ZFP3/GIS, STOP1). Not a TF when the finger sits in an enzyme, a splicing or RNA-processing protein, or a chromatin protein.
- **Truncated models:** when a gene is clearly a TF homolog but the DNA-binding domain is missing or partial (low query or subject coverage, no DBD in Pfam), set dna_binding_tf = `no` and say "incomplete gene model" in the rationale. Describe it as e.g. "Heat stress transcription factor A-3-like (truncated model lacking DNA-binding domain)".
- **Accept the pipeline** when it is right. Most cards will be `accept`.

When you finish, check that your output has exactly one row per "### " card (the gene count),
and that every row has seven tab-separated fields with no tabs or newlines inside fields.
