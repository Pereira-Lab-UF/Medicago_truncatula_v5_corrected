#!/usr/bin/env python3
"""Test G: my manual verdicts on the evidence cards (out/G_cards.txt), recorded with a one-line rationale.
coding: A = agree the gene is not an intact/supported protein-coding gene; U = uncertain; D = disagree (evidence for an intact
coding gene). label: whether the v5c class/reason itself is right (ok / wrong / questionable)."""
import sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, wilson
V = {
# ---- unsupported_orf (label: 'no transcript, homology or domain support')
"MtrunA17_Chr6g0461031": ("A", "questionable", "47 aa, no homolog/domain/NCBI model; INRAE UTRs (transcript evidence) but no reads"),
"MtrunA17_Chr4g0001211": ("A", "questionable", "55 aa, nothing; INRAE 5'UTR"),
"MtrunA17_Chr4g0065921": ("A", "questionable", "46 aa, nothing; INRAE UTRs"),
"MtrunA17_Chr2g0322701": ("A", "ok", "69 aa antisense to NCBI CDS; reads are strand leakage (5 own/47 anti)"),
"MtrunA17_Chr6g0471191": ("A", "ok", "43 aa antisense to NCBI CDS; UTR from sense transcript"),
"MtrunA17_Chr4g0033211": ("A", "questionable", "65 aa, nothing; long INRAE UTRs"),
"MtrunA17_Chr8g0344571": ("A", "questionable", "74 aa, nothing; INRAE UTRs"),
"MtrunA17_Chr2g0290591": ("A", "ok", "162 aa in BLASTN repeat; only partial hit to an uncharacterized soybean protein"),
"MtrunA17_Chr3g0083931": ("A", "questionable", "56 aa; INRAE UTRs; 1 own/8 anti reads"),
"MtrunA17_Chr1g0197091": ("A", "ok", "164 aa; partial chickpea hit (38%); no RNA, no NCBI"),
"MtrunA17_Chr1g0173611": ("A", "questionable", "52 aa inside an LTR retrotransposon; INRAE UTRs"),
"MtrunA17_Chr6g0481441": ("A", "questionable", "42 aa inside an LTR retrotransposon; INRAE UTRs"),
"MtrunA17_Chr6g0483871": ("A", "questionable", "152 aa repeat-derived; INRAE 3'UTR"),
"MtrunA17_Chr3g0130261": ("A", "ok", "87 aa; no evidence of any kind"),
"MtrunA17_Chr2g0311991": ("A", "ok", "51 aa antisense; leakage reads (3/76)"),
"MtrunA17_Chr4g0018131": ("A", "ok", "57 aa; no evidence"),
"MtrunA17_Chr5g0397751": ("A", "questionable", "59 aa repeat family; antisense reads only; INRAE 5'UTR"),
"MtrunA17_Chr2g0294491": ("A", "ok", "77 aa repeat family; antisense reads only"),
"MtrunA17_Chr8g0367191": ("A", "ok", "68 aa antisense to NCBI CDS; leakage"),
"MtrunA17_Chr4g0005241": ("A", "wrong", "51 aa, 3 exons; 20 own-strand reads (1 anti) + INRAE UTRs: transcribed -> lncRNA candidate, not 'no transcript'"),
"MtrunA17_Chr7g0265951": ("A", "ok", "86 aa antisense; 0 own/94 anti"),
"MtrunA17_Chr3g0094151": ("A", "ok", "378 aa partial match to a 1,609-aa CCHC (gag-like) protein; TE-derived"),
"MtrunA17_Chr1g0198571": ("A", "questionable", "40 aa; INRAE UTRs only"),
"MtrunA17_Chr8g0385561": ("A", "wrong", "59 aa; 619 own-strand reads (FPKM 94): strongly transcribed -> lncRNA candidate"),
"MtrunA17_Chr3g0095621": ("A", "ok", "72 aa; no evidence"),
"MtrunA17_Chr1g0201861": ("A", "wrong", "99 aa; NCBI lncRNA, 9 own-strand reads: transcribed"),
"MtrunA17_Chr1g0178551": ("A", "wrong", "42 aa in LTR-RT; NCBI lncRNA: transcribed"),
"MtrunA17_Chr6g0478981": ("A", "wrong", "60 aa in TRIM element; 6 own-strand reads + UTRs"),
"MtrunA17_Chr8g0386811": ("A", "ok", "109 aa; no evidence"),
"MtrunA17_Chr4g0034671": ("A", "wrong", "83 aa; 5 own-strand reads + UTRs: transcribed"),
# ---- pseudogene
"MtrunA17_Chr8g0338481": ("A", "ok", "RLK piece (30% of 807 aa); 1 FS + 2 stops vs RefSeq paralog"),
"MtrunA17_Chr5g0410461": ("D", "wrong", "PGG protein, full-length in 2/3 legumes; template = NCBI's own intact 853-aa model of THIS locus (not low-quality, 98% RNA-seq)"),
"MtrunA17_Chr6g0469511": ("A", "ok", "GDSL lipase piece; NCBI pseudogene"),
"MtrunA17_Chr3g0113041": ("A", "ok", "NAC piece; NCBI pseudogene"),
"MtrunA17_Chr8g0349061": ("A", "ok", "FRO piece; NCBI pseudogene"),
"MtrunA17_Chr5g0445691": ("A", "ok", "ABCC piece (26% of 1,512 aa); NCBI pseudogene"),
"MtrunA17_Chr2g0324031": ("A", "ok", "PXMP piece; 2 FS + 2 stops; NCBI pseudogene"),
"MtrunA17_Chr3g0143221": ("A", "ok", "subtilase piece; NCBI pseudogene"),
"MtrunA17_Chr2g0286131": ("A", "ok", "RPL18A copy, 1 FS; ribosomal-protein pseudogene"),
"MtrunA17_Chr1g0186271": ("A", "ok", "SHMT; NCBI model is LOW QUALITY (genome corrected)"),
"MtrunA17_Chr8g0357861": ("A", "ok", "kinase piece; NCBI LOW QUALITY"),
"MtrunA17_Chr8g0359361": ("A", "ok", "uncharacterized family, 4 FS; repeat"),
"MtrunA17_Chr4g0074921": ("A", "ok", "galactinol synthase piece; NCBI pseudogene"),
"MtrunA17_Chr3g0097611": ("A", "ok", "RPS2-LRR piece; NCBI pseudogene"),
"MtrunA17_Chr5g0427581": ("A", "ok", "UGT piece; NCBI pseudogene"),
"MtrunA17_Chr6g0480471": ("A", "ok", "kinase piece (5% of 1,044 aa); 3 FS"),
"MtrunA17_Chr2g0330621": ("U", "questionable", "LRR-RLK piece; EviAnn+NCBI both model an intact 438/439-aa protein with intron support (8 samples); called pseudogene vs paralog with 6 FS"),
"MtrunA17_Chr5g0413821": ("A", "ok", "NB-ARC piece; NCBI pseudogene"),
"MtrunA17_Chr4g0013311": ("A", "ok", "Tim44 piece in Helitron; NCBI pseudogene"),
"MtrunA17_Chr2g0287021": ("A", "ok", "F-box piece; NCBI pseudogene"),
"MtrunA17_Chr4g0018791": ("A", "ok", "TPP piece, 6 FS; transcribed (NCBI lncRNA)"),
"MtrunA17_Chr2g0292661": ("A", "ok", "TPR piece in LTR-RT; 2 FS + 1 stop"),
"MtrunA17_Chr1g0197671": ("U", "questionable", "F-box 212 aa; template only 58% identical (3 FS); NCBI models nothing"),
"MtrunA17_Chr8g0356771": ("A", "ok", "G6PD piece; NCBI LOW QUALITY"),
"MtrunA17_Chr5g0446881": ("A", "ok", "RLP LRR piece; NCBI pseudogene"),
"MtrunA17_Chr2g0300061": ("A", "questionable", "88 aa; NCBI lncRNA (non-coding, but 'pseudogene' label weak)"),
"MtrunA17_Chr2g0323461": ("A", "ok", "acyltransferase piece; NCBI pseudogene"),
"MtrunA17_Chr6g0480481": ("A", "ok", "kinase piece; 2 FS + stop"),
"MtrunA17_Chr7g0266941": ("A", "ok", "F-box/LRR MIF1-like; NCBI pseudogene (transcribed)"),
"MtrunA17_Chr4g0062631": ("A", "ok", "TAF2 piece in Helitron; intact TAF2 kept on Chr7 (MtrunA17_Chr7g0225321)"),
# ---- gene_fragment
"MtrunA17_Chr4g0066251": ("A", "ok", "GT piece; NCBI pseudogene"),
"MtrunA17_Chr8g0379851": ("A", "questionable", "EGY1 piece; NCBI lncRNA and 49 own-strand reads (reason 'no transcript' wrong)"),
"MtrunA17_Chr3g0101511": ("A", "ok", "piece (8% of 883 aa); repeat"),
"MtrunA17_Chr4g0003071": ("U", "questionable", "RLP LRR 189 aa; NCBI identical named 190-aa model (no RNA support) - fragment rule overrides RefSeq support"),
"MtrunA17_Chr2g0300431": ("A", "ok", "QSOX piece in Helitron"),
"MtrunA17_Chr4g0076661": ("A", "ok", "COX1 NUMT piece (98% to soybean COX1)"),
"MtrunA17_Chr3g0129871": ("A", "ok", "PHD/ATXR5 piece"),
"MtrunA17_Chr8g0340381": ("A", "ok", "JMJ piece (17%)"),
"MtrunA17_Chr6g0482201": ("U", "questionable", "157 aa transcribed (34 own-strand reads), partial similarity to a 218-aa transmembrane protein"),
"MtrunA17_Chr8g0378781": ("A", "ok", "piece (12% of 620 aa)"),
"MtrunA17_Chr6g0457451": ("A", "ok", "BIG2 piece (3%)"),
"MtrunA17_Chr1g0212761": ("A", "ok", "DUF674 piece; repeat"),
"MtrunA17_Chr2g0311061": ("A", "ok", "EF-G piece"),
"MtrunA17_Chr7g0254841": ("U", "wrong", "class computed on a different 54-aa v6 ORF; r1.9 100-aa GRF-zf ORF resembles a 96-aa soybean GRF protein"),
"MtrunA17_Chr1g0191871": ("A", "ok", "TANGLED piece; NCBI pseudogene"),
"MtrunA17_Chr1g0170161": ("A", "ok", "weak F-box/LRR piece"),
"MtrunA17_Chr5g0404671": ("U", "questionable", "BCS1-AAA 167 aa; NCBI identical named 175-aa model, 88% RNA-seq coverage"),
"MtrunA17_Chr5g0406851": ("A", "ok", "LOX piece"),
"MtrunA17_Chr3g0094351": ("A", "ok", "ARPC3 piece (47 aa); full-length ARPC3 kept elsewhere"),
"MtrunA17_Chr2g0291071": ("A", "ok", "DDB1 piece (4%)"),
"MtrunA17_Chr8g0369611": ("A", "ok", "Ycf2 NUPT piece"),
"MtrunA17_Chr3g0111391": ("A", "questionable", "transposase-like piece; NCBI lncRNA, transcribed"),
"MtrunA17_Chr4g0010731": ("A", "ok", "F-box piece"),
"MtrunA17_Chr2g0278611": ("A", "ok", "SDC piece (124 aa; NCBI identical 125-aa model); three intact SDCs kept"),
"MtrunA17_Chr7g0220361": ("A", "ok", "no legume hit; weak RefSeq piece"),
"MtrunA17_Chr6g0466921": ("A", "ok", "F-box piece; repeat"),
"MtrunA17_Chr3g0103241": ("A", "ok", "RPS2 LRR piece in TIR element"),
"MtrunA17_Chr5g0445241": ("A", "ok", "no homolog in legumes; class from a different 140-aa ORF"),
"MtrunA17_Chr2g0316761": ("A", "ok", "F-box/LRR piece"),
"MtrunA17_Chr1g0193931": ("A", "ok", "GTF3C4 piece (10%)"),
# ---- transposable_element
"MtrunA17_Chr6g0478531": ("D", "wrong", "HARBI1/ALP1-like nuclease: full-length in 2/3 legumes at 82%, NCBI identical named, introns supported in 145 samples (domesticated)"),
"MtrunA17_Chr4g0010341": ("A", "ok", "CACTA transposase in LTR region"),
"MtrunA17_Chr5g0413371": ("U", "ok", "MuDR-DBD protein; NCBI identical (152 intron samples) - TE-derived but expressed"),
"MtrunA17_Chr2g0325301": ("U", "ok", "RNase H-like; NCBI identical (81 intron samples)"),
"MtrunA17_Chr6g0486461": ("A", "wrong", "EF-Ts (PETs) fragment, not a TE ('polyprotein' name)"),
"MtrunA17_Chr4g0052611": ("U", "ok", "hAT dimerisation + RNase-H (RICESLEEPER-like), full-length in chickpea, transcribed"),
"MtrunA17_Chr8g0363431": ("A", "ok", "full Ty3/gypsy polyprotein"),
"MtrunA17_Chr2g0302521": ("A", "ok", "copia gag"),
"MtrunA17_Chr3g0085391": ("A", "ok", "RVT_2"),
"MtrunA17_Chr1g0208701": ("A", "ok", "full copia polyprotein"),
"MtrunA17_Chr1g0179111": ("A", "ok", "Transpos_assoc protein"),
"MtrunA17_Chr7g0224651": ("A", "ok", "zinc-knuckle piece in LTR-RT"),
"MtrunA17_Chr7g0226111": ("A", "ok", "CACTA DUF4216/4218"),
"MtrunA17_Chr3g0137291": ("A", "ok", "RVT_3 piece in LTR-RT"),
"MtrunA17_Chr2g0309021": ("A", "ok", "CACTA Transposase_24"),
"MtrunA17_Chr4g0023831": ("A", "ok", "LINE ORF2 (EEP+RT)"),
"MtrunA17_Chr5g0424441": ("A", "ok", "zf-RVT piece"),
"MtrunA17_Chr2g0304391": ("A", "ok", "Ty3 SH3/chromo piece"),
"MtrunA17_Chr8g0389551": ("A", "questionable", "'exostosin' piece, TE only by homolog names; no domain, no legume hit"),
"MtrunA17_Chr4g0012551": ("U", "ok", "retrotransposon-related domain protein; NCBI identical, 56 intron samples, highly expressed"),
"MtrunA17_Chr8g0350261": ("A", "ok", "Ty3 SH3 piece"),
"MtrunA17_Chr3g0093991": ("A", "ok", "MYM/DUF4371 (hAT-related) with 2 FS"),
"MtrunA17_Chr1g0209241": ("A", "ok", "RVT_1 piece"),
"MtrunA17_Chr3g0094941": ("A", "ok", "integrase-named small ORF"),
"MtrunA17_Chr2g0278281": ("U", "ok", "RNase H-like, full-length in 2/3 legumes, NCBI model with 73 intron samples, 375 reads"),
"MtrunA17_Chr1g0182461": ("A", "ok", "Pol_BBD/gag-pre-integrase"),
"MtrunA17_Chr7g0220681": ("A", "ok", "RT-named small ORF"),
"MtrunA17_Chr4g0053141": ("A", "ok", "full Ty3 polyprotein"),
"MtrunA17_Chr2g0281381": ("A", "ok", "MuDR transposase (MULE + Transposase_mut)"),
"MtrunA17_Chr2g0302511": ("A", "ok", "RVT_2 in LTR-RT"),
}
LNC_U = {"MtrunA17_Chr4g0002091": "NCBI codes a protein in another frame of this locus (r1.9 ORF in the wrong frame)"}
G = pd.read_csv(A + "/out/G_sample.tsv", sep="\t", keep_default_na=False)
rows = []
for r in G[G.set == "G"].itertuples():
    if r.gene_id in V:
        c, lab, why = V[r.gene_id]
    elif r.cls in ("lncRNA_candidate", "lncRNA"):
        c, lab, why = ("U", "questionable", LNC_U[r.gene_id]) if r.gene_id in LNC_U else ("A", "ok", "short transcribed ORF, no domain/conserved homolog")
    else:
        raise SystemExit("missing verdict " + r.gene_id)
    rows.append(dict(gene_id=r.gene_id, cls=r.cls, coding_verdict=c, label_verdict=lab, rationale=why))
d = pd.DataFrame(rows)
d.to_csv(A + "/out/G_verdicts.tsv", sep="\t", index=False)
print("class               n  agree uncertain disagree  agree% (95% CI)   label ok/questionable/wrong")
for c, y in d.groupby("cls", sort=False):
    n = len(y); a = (y.coding_verdict == "A").sum(); u = (y.coding_verdict == "U").sum(); dd = (y.coding_verdict == "D").sum()
    lo, hi = wilson(a, n); lo2, hi2 = wilson(a + u, n)
    print(f"{c:20s} {n:3d} {a:5d} {u:9d} {dd:8d}  {a/n:.0%} ({lo:.0%}-{hi:.0%}); counting uncertain as agree {(a+u)/n:.0%} ({lo2:.0%}-{hi2:.0%})   "
          f"{(y.label_verdict=='ok').sum()}/{(y.label_verdict=='questionable').sum()}/{(y.label_verdict=='wrong').sum()}")
