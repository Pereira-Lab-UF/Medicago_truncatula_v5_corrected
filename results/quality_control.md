# Quality control of unflagged genes

A stratified random sample of genes that the pipeline did **not** flag was reviewed blind, then checked by an independent skeptic, with contested genes settled by a judge. An *error* is a verified revision that changes the TF call or materially changes the description (<50 % informative-term overlap).

| Evidence basis (stratum) | Sampled | Reviewed | Errors | Error rate (95 % CI) | Residual after rule tuning |
|---|---:|---:|---:|---:|---:|
| curated (n=3829 unflagged) | 60 | 60 | 1 | 1.7% (0.3%–8.9%) | 1.7% |
| domain (n=1344 unflagged) | 120 | 120 | 0 | 0.0% (0.0%–3.1%) | 0.0% |
| interpro_family (n=7164 unflagged) | 150 | 150 | 1 | 0.7% (0.1%–3.7%) | 0.7% |
| panther (n=6375 unflagged) | 150 | 150 | 20 | 13.3% (8.8%–19.7%) | 6.0% |
| sp_homolog (n=8341 unflagged) | 150 | 150 | 2 | 1.3% (0.4%–4.7%) | 1.3% |
| sp_ortholog (n=1844 unflagged) | 100 | 100 | 0 | 0.0% (0.0%–3.7%) | 0.0% |
| sp_same (n=37 unflagged) | 20 | 20 | 0 | 0.0% (0.0%–16.1%) | 0.0% |
| sp_weak (n=1843 unflagged) | 120 | 120 | 8 | 6.7% (3.4%–12.6%) | 2.5% |
| uncharacterized (n=9243 unflagged) | 80 | 80 | 3 | 3.8% (1.3%–10.5%) | 3.8% |

Estimated errors among the 40020 unflagged genes before rule tuning: ~1542 (3.9%); after tuning (residual, optimistic because the rules were tuned on this sample): ~998 (2.5%). QA-sampled genes themselves carry the verified review decision in the final table.

## Examples of errors found

| Stratum | Gene | Pipeline description | Verified description | Reason |
|---|---|---|---|---|
| curated | MtrunA17_Chr3g0132021 | Histone demethylase KDM1/LSD1-like (MtHDMA5) | SWI/SNF complex subunit SWI3A (SWI3A-like) (curated name MtHDMA5 not supported) | SWIRM + SANT/Myb + SWIRM-assoc, no amine oxidase domain; 50% id to AtSWI3A; not KDM1/LSD1; not a TF |
| interpro_family | MtrunA17_Chr2g0288901 | AmbAllergen | Pectate lyase (PLL16-like, partial) | Pectate_lyase_4 domain; 57% id to AtPLL16 over 38% of subject; 'AmbAllergen' is a ragweed allergen label, not a plant protein name |
| panther | MtrunA17_Chr7g0223061 | ATPASE expression protein | Pentatricopeptide repeat-containing protein | 22 PPR motifs; PPR Swiss-Prot and RefSeq hits; 'ATPase expression protein' is a misleading PANTHER label from yeast Aep3 |
| panther | MtrunA17_Chr7g0217791 | Xenotropic and polytropic retrovirus receptor | SPX domain-containing protein (PHO1-like, truncated model) | Only SPX domain (1-183); 46-49% id to AtPHO1 homologs at about 20% subject coverage; XPR1 is a mammalian PANTHER label |
| panther | MtrunA17_Chr1g0158331 | Leaf RUST 10 disease-resistance locus receptor-like protein kinase-like | Wall-associated receptor kinase galacturonan-binding domain-containing protein | Only GUB_WAK_bind (48-111), no kinase domain; kinase hit weak (30% id, 23% cov); receptor kinase name unsupported |
| panther | MtrunA17_Chr7g0241661 | At-rich interactive domain-containing protein 2-like | ARID2-related protein lacking ARID domain (C-terminal ELM2/SANT-like region) | No ARID domain; Swiss-Prot ARID2, GYRB3 and ELM2-protein hits all align query 176-357, an ELM2 (~186-213) plus SANT-like (~288-335) corepressor module; chromatin protein, not TF; placeholder too vague. |
| panther | MtrunA17_Chr4g0002741 | Bzip domain-containing protein | Uncharacterized protein | No bZIP or other Pfam domain; bZIP name is only a PANTHER subfamily label; best Arabidopsis hit uncharacterized (38%) |
| panther | MtrunA17_Chr1g0152471 | A-kinase anchor protein | RBD_AKAP-17A domain-containing protein (ZCW7-like) | AKAP17A-type RNA-binding domain; 61% id to Arabidopsis ZCW7; animal AKAP17 hits only 30%; plants lack PKA anchoring |
| panther | MtrunA17_Chr3g0118401 | Bzip transcription factor | DUF630 and DUF632 domain-containing protein | DUF630/DUF632 (REL2/NRG2/APSR1 family); no bZIP domain; 'bZIP transcription factor' is a TAIR/PANTHER misnomer |
| panther | MtrunA17_Chr8g0357141 | Elongation factor | Uncharacterized protein | No Pfam or homology hits; 'Elongation factor' is only the PANTHER PTHR34057 label; no translation-factor domains |
| panther | MtrunA17_Chr8g0355911 | LRR receptor-like serine/threonine-protein kinase | Leucine-rich repeat-containing protein (FLS2-related, no kinase domain) | Only LRRs in 309 aa; no Pkinase domain or Swiss-Prot hit; kinase name rests on PANTHER FLS2 label |
| panther | MtrunA17_Chr2g0310191 | Riken cdna 2310061I04 gene | DUF2358 domain-containing protein (NTF2-like) | DUF2358 NTF2-like domain; 66% id to uncharacterized At1g79510; 'Riken cDNA 2310061I04 gene' is a mouse clone label |
| panther | MtrunA17_Chr2g0326851 | Potassium channel, voltage-dependent, eag/Elk/ERG, rmlc-like jelly roll | Cyclic nucleotide-gated ion channel (CNGC15c-like), fragment | 94% id to M. truncatula CNGC15c over 19% of subject; PANTHER CNGC15; eag/ERG potassium channel label is animal-derived |
| panther | MtrunA17_Chr8g0357161 | Elongation factor | Uncharacterized protein | No Pfam domain; 'Elongation factor' is only the PANTHER PTHR34057 label; best Arabidopsis hit uncharacterized (29%) |
| panther | MtrunA17_Chr2g0278391 | Genome assembly, chromosome: A06 | Late embryogenesis abundant (LEA) hydroxyproline-rich glycoprotein family protein | LEA_2 domain (159-261); 76% id to At2g01080 LEA-HRGP; 'Genome assembly, chromosome: A06' is a meaningless PANTHER label |
| panther | MtrunA17_Chr3g0097601 | NB-arc domain-containing protein | Disease resistance protein RPS2-like, leucine-rich repeat-containing protein | Only LRR_RPS2 repeats in 264 aa; no NB-ARC domain detected, so 'NB-arc domain-containing' is unsupported |
| panther | MtrunA17_Chr8g0348201 | NB-arc domain-containing protein | Disease resistance protein RPS2-like, leucine-rich repeat-containing protein | Seven LRR_RPS2 blocks; no NB-ARC domain detected; RefSeq uncharacterized; 'NB-arc domain-containing' unsupported |
| panther | MtrunA17_Chr7g0226361 | Steroid nuclear receptor, ligand-binding | Uncharacterized membrane protein At3g27390-like | At3g27390_N/C domains; 57% id to At3g27390; 'Steroid nuclear receptor' is a spurious PANTHER label, plants lack such receptors |
| panther | MtrunA17_Chr5g0410511 | Ankyrin repeat protein | PGG domain-containing protein | Only PGG domain (39-153); no ankyrin repeats detected; ankyrin label from PANTHER and a weak (34%) Arabidopsis hit |
| panther | MtrunA17_Chr7g0274241 | Genome assembly, chromosome: A03 | Ankyrin repeat and TPR domain-containing protein (TPR10-like) | Ank repeats + TPR_BSK1_C; 59% id to At3g04710 TPR10; 'Genome assembly, chromosome: A03' is a meaningless PANTHER label |
| panther | MtrunA17_Chr4g0062371 | Nuclear-interacting partner of ALK | C3HC zinc finger-like protein | zf-C3HC; 42% id full-length to At1g48950 C3HC zinc finger-like; 'partner of ALK' is an animal PANTHER label |
| panther | MtrunA17_Chr1g0202161 | Cinnamyl alcohol dehydrogenase | Cinnamoyl-CoA reductase CAD2-like (fragment) | No Pfam; PANTHER SDR epimerase/dehydratase SF626; 96% id to M. truncatula CCR CAD2 over 17% of subject; MDR-type CAD unsupported |
| sp_homolog | MtrunA17_Chr7g0236011 | 1-aminocyclopropane-1-carboxylate oxidase | 2-oxoglutarate/Fe(II)-dependent dioxygenase (ACC oxidase homolog 1-like) | DIOX_N + 2OG-FeII_Oxy; 52% id to ACO homolog 1, PANTHER ACO-homolog subfamily; true ACC oxidase activity unsupported |
| sp_homolog | MtrunA17_Chr2g0321661 | Capsanthin/capsorubin synthase, chromoplastic (CCS-like) | Lycopene beta cyclase family protein (CCS/NSY-like) | Lycopene_cycl; near-equal hits to CCS 64%, NSY 61-64%, LCYB 54%; capsanthin synthesis is Capsicum-specific |
| sp_weak | MtrunA17_Chr4g0066851 | Acyl-CoA-binding domain-containing protein | Kelch repeat-containing protein | Kelch propeller (96-394) but no ACB domain; 62% id full-length to At5g18590 kelch protein; ACBP hits weak (35%) |
| sp_weak | MtrunA17_Chr3g0123301 | Ultraviolet-B receptor | Regulator of chromosome condensation (RCC1) family protein | RCC1 repeats; 77% id full-length to At3g26100 RCC1 protein; only 31% to UVR8, not UVR8 ortholog |
| sp_weak | MtrunA17_Chr4g0010331 | Protein ENHANCED PSEUDOMONAS SUSCEPTIBILITY | HXXXD-type acyltransferase (BAHD family) | Transferase (PF02458) BAHD domain; 38-39% id to EPS1 and At3g50280 alike; EPS1-specific name unsupported |
| sp_weak | MtrunA17_Chr8g0361781 | Akuammiline synthase | HXXXD-type acyltransferase (BAHD family) | Transferase (PF02458); only 30-33% id to diverse BAHDs; akuammiline synthase is an Apocynaceae alkaloid enzyme |
| sp_weak | MtrunA17_Chr2g0323511 | Coumaroyl-CoA:anthocyanidin 3-O-glucoside-6''-O-coumaroyltransferase | HXXXD-type acyltransferase (BAHD family) | Transferase (PF02458); only 37-38% id to anthocyanin acyltransferases; specific 3AT1 substrate claim unsupported |
| sp_weak | MtrunA17_Chr4g0039331 | Phenylacetaldehyde reductase | NAD-dependent epimerase/dehydratase family protein (CCR-like, partial) | No Pfam domain; PANTHER SDR epimerase/dehydratase; only 48-49% id to PAR and CCR over 55% of subject; substrate unsupported |
| sp_weak | MtrunA17_Chr6g0465121 | D-xylose 1-dehydrogenase (NADP(+)) | Gfo/Idh/MocA family oxidoreductase (At4g09670-like) | GFO_IDH_MocA domains; 61% id full-length to uncharacterized At4g09670; xylose dehydrogenase hit only 41% over 55% |
| sp_weak | MtrunA17_Chr1g0199561 | Akuammiline synthase | HXXXD-type acyltransferase (BAHD family) | Transferase (PF02458) BAHD domain; only 31-35% id to diverse BAHDs; akuammiline synthase is an Apocynaceae alkaloid enzyme |
| uncharacterized | MtrunA17_Chr3g0095411 | Uncharacterized protein | Transcription factor PIF4-like (truncated model lacking bHLH DNA-binding domain) | 42 aa; RefSeq PIF4 and PlantTFDB bHLH Medtr3g449770 at 100% id, but no bHLH domain; incomplete gene model |
| uncharacterized | MtrunA17_Chr4g0057981 | Uncharacterized protein | NAD(P)H-quinone oxidoreductase subunit J-like (plastid-derived fragment) | 44-aa ORF 66% id to plastid NdhJ over whole query; 59% to ATCG00420; homology present, so 'no evidence' call is wrong |
| uncharacterized | MtrunA17_Chr4g0003541 | Uncharacterized protein | ATP synthase subunit beta, chloroplastic-like (plastid-derived fragment) | 54-aa ORF 62-64% id to plastid atpB over 83% of query; homology present, so 'no evidence' call is wrong |
