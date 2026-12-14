#!/usr/bin/env python3
"""Condense INRAE InterProScan 5 (r87) output into one row per gene.

Usage: 04_condense_iprscan.py <iprscan.tsv> <PANTHER19_HMM_classifications> <interpro entry.list> <out.tsv> [entry.list of InterPro 87]
Entry names come from the current InterPro release; entries retired since release 87 (the release
used by the INRAE run) fall back to their release-87 names.
Output columns:
  gene_id, panther_family, panther_family_name, panther_subfamily, panther_subfamily_name,
  interpro (IPR:name; ordered by start), smart, prosite_profiles, iprscan_dbs_with_hits,
  tm_helices (Phobius/TMHMM), signal_peptide
"""
import collections
import sys

ipr_tsv, panther_cls, entry_list, out = sys.argv[1:5]
old_list = sys.argv[5] if len(sys.argv) > 5 else None

pnames = {}
for line in open(panther_cls, encoding="utf-8", errors="replace"):
    f = line.rstrip("\n").split("\t")
    if len(f) > 1:
        pnames[f[0]] = f[1]
iprnames = {}
for path in [x for x in (old_list, entry_list) if x]:  # current release overrides release 87
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) == 3 and f[0].startswith("IPR"):
            iprnames[f[0]] = (f[1], f[2])

g = collections.defaultdict(lambda: dict(pfam=None, psf=None, ipr={}, smart={}, prof={}, dbs=set(), tm=0, sp=False))
for line in open(ipr_tsv):
    f = line.rstrip("\n").split("\t")
    if len(f) < 11:
        continue
    gid, db, acc, desc, start = f[0], f[3], f[4], f[5], int(f[6])
    score = f[8]
    d = g[gid]
    d["dbs"].add(db)
    if db == "PANTHER":
        ev = float(score) if score not in ("-", "") else 1.0
        key = "psf" if ":" in acc else "pfam"
        if d[key] is None or ev < d[key][1]:
            d[key] = (acc, ev, desc)
    elif db == "SMART":
        d["smart"].setdefault(acc + ":" + desc, start)
    elif db == "ProSiteProfiles":
        d["prof"].setdefault(acc + ":" + desc, start)
    elif db in ("Phobius",) and acc == "TRANSMEMBRANE":
        d["tm"] += 1
    elif db in ("SignalP_EUK",) or (db == "Phobius" and acc == "SIGNAL_PEPTIDE"):
        d["sp"] = True
    if len(f) > 11 and f[11].startswith("IPR"):
        d["ipr"].setdefault(f[11], start)
        d["ipr"][f[11]] = min(d["ipr"][f[11]], start)

with open(out, "w") as fo:
    fo.write("gene_id\tpanther_family\tpanther_family_name\tpanther_subfamily\tpanther_subfamily_name\t"
             "interpro\tinterpro_types\tsmart\tprosite_profiles\tiprscan_dbs\ttm_helices\tsignal_peptide\n")
    for gid, d in g.items():
        pf = d["pfam"][0] if d["pfam"] else ""
        sf = d["psf"][0] if d["psf"] else ""
        pfn = pnames.get(pf) or (d["pfam"][2] if d["pfam"] else "")
        sfn = pnames.get(sf) or (d["psf"][2] if d["psf"] else "")
        iprs = sorted(d["ipr"].items(), key=lambda kv: kv[1])
        ipr_txt = "; ".join(f"{k}:{iprnames.get(k, ('', ''))[1]}" for k, _ in iprs)
        ipr_typ = "; ".join(f"{k}:{iprnames.get(k, ('', ''))[0]}" for k, _ in iprs)
        sm = "; ".join(k for k, _ in sorted(d["smart"].items(), key=lambda kv: kv[1]))
        pr = "; ".join(k for k, _ in sorted(d["prof"].items(), key=lambda kv: kv[1]))
        fo.write(f"{gid}\t{pf}\t{pfn}\t{sf}\t{sfn}\t{ipr_txt}\t{ipr_typ}\t{sm}\t{pr}\t{','.join(sorted(d['dbs']))}\t{d['tm']}\t{'yes' if d['sp'] else ''}\n")
