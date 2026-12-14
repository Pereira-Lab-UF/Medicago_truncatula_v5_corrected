# Addendum: curated-name conflicts

Every gene in this batch has an expert-curated LeGOO name (INRAE/P. Gamas, usually with a PubMed
ID), shown under "Curated (LeGOO)" and as the pipeline description. The homology and domain
evidence on the card does not share a single word with that name. Decide whether the curated name
is still right.

**Keep the curated name** (`decision` = `accept`, `published_ok` = `yes`) when it is a legitimate
literature or gene-family name for this kind of protein, even if the database names differ.
Examples:
- ROOT DETERMINED NODULATION (RDN) genes are hydroxyproline O-arabinosyltransferases.
- GASA proteins are snakin/gibberellin-regulated proteins.
- MtN6 is fluG-like.
- ENOD8 is a GDSL esterase.
- Leghemoglobins are globins.
- CML proteins are calcium-binding EF-hand proteins.
- NOOT is a BTB/ankyrin protein.
- Leginsulin is an albumin-1-type peptide.

You may enrich the name, e.g. "Early nodulin 8 (GDSL esterase/lipase; MtENOD8.1)", but keep the
acronym.

**Revise** only when the evidence clearly shows a different protein family. Typical cases:
- The curated name implies a P450 (CYP), but the protein is a VPS2/ESCRT-III protein with no P450
  domain.
- A "glycine-rich nodule peptide" carries DEAH-helicase domains.
- An "FIE" PcG protein is actually WDR5 or LEUNIG.

These usually reflect a gene-ID mapping error during curation. In that case:
- Give the evidence-based description and put "(curated name <ACRONYM> not supported)" at the end.
- Set `published_ok` to `no`.
- Say why in `rationale`.

Paralogous family members are not a conflict: e.g. a "CML5" whose best hit is CML44 is fine.
