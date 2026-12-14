#!/usr/bin/env python3
"""Deterministic helpers for the three-step expert review (reviewer -> skeptic -> judge).

  review_tools.py subset    <cards.md> <reviewer.tsv> <out.md>
      High-impact rows for the skeptic: every row the reviewer did not simply accept, every gene
      whose published name claims a TF, every gene the reviewer calls a DNA-binding TF, every
      TF call that differs from the pipeline, and every row with published_ok = no.
  review_tools.py contested <subset.md> <skeptic.tsv> <out.md>
      Rows the skeptic overturned, with both arguments, for the judge.
  review_tools.py finalize  <cards_dir> <reviewer_dir> <skeptic_dir> <judge_dir> <out_dir>
      Merge the three steps into one decision file per batch, with a `verification` column.
  review_tools.py export    <out.tsv> <set_name>=<review_dir_prefix> [...]
      One audit table of every decision: reviewer A, skeptic verdict/argument, judge winner/rationale.
      <review_dir_prefix> is e.g. /path/review/qa_ (expects qa_cards, qa_decisions, qa_skeptic, qa_judge).
"""
import csv
import glob
import os
import re
import sys

COLS = ["gene_id", "decision", "final_description", "dna_binding_tf", "tf_family", "rationale", "published_ok"]


def read_cards(path):
    text = open(path).read()
    cards = {}
    for block in re.split(r"(?m)^(?=### )", text):
        m = re.match(r"### (\S+)", block)
        if m:
            cards[m.group(1)] = block.strip()
    return cards


def read_tsv(path):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0].startswith("MtrunA17"):
                rows[f[0]] = dict(zip(header, f + [""] * (len(header) - len(f))))
    return rows


def pipeline_call(card):
    m = re.search(r"^Pipeline TF call: DNA-binding TF, family (\S+)", card, re.M)
    return m.group(1) if m else ""


def claims_tf(card):
    m = re.search(r"^Published: (.*)$", card, re.M)
    return bool(m and "transcription factor" in m.group(1).lower())


def subset(cards_md, reviewer_tsv, out_md):
    cards, dec = read_cards(cards_md), read_tsv(reviewer_tsv)
    out = []
    for g, card in cards.items():
        d = dec.get(g)
        if not d:
            continue
        rev_tf = d.get("dna_binding_tf", "").lower() == "yes"
        pipe_fam = pipeline_call(card)
        high = (d.get("decision", "").lower() != "accept" or claims_tf(card) or rev_tf or bool(pipe_fam) != rev_tf
                or (rev_tf and d.get("tf_family", "") != pipe_fam) or d.get("published_ok", "").lower() == "no")
        if high:
            out.append(card + "\n" + "Reviewer A: " + " | ".join(f"{k}={d.get(k, '')}" for k in COLS[1:]))
    with open(out_md, "w") as fo:
        fo.write("\n\n".join(out) + "\n")
    print(f"{len(out)} of {len(cards)} cards selected for verification -> {out_md}")


def contested(subset_md, skeptic_tsv, out_md):
    cards, sk = read_cards(subset_md), read_tsv(skeptic_tsv)
    out = []
    for g, card in cards.items():
        s = sk.get(g)
        if s and s.get("verdict", "").lower() == "overturn":
            out.append(card + "\n" + "Reviewer B (skeptic): " + " | ".join(
                f"{k}={s.get(k, '')}" for k in ["final_description", "dna_binding_tf", "tf_family", "published_ok", "argument"]))
    with open(out_md, "w") as fo:
        fo.write("\n\n".join(out) + "\n")
    print(f"{len(out)} contested cards -> {out_md}")


def finalize(cards_dir, rev_dir, sk_dir, judge_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    tot = {}
    for cards_md in sorted(glob.glob(os.path.join(cards_dir, "batch_*.md"))):
        b = os.path.basename(cards_md)[:-3]
        cards = read_cards(cards_md)
        rev = read_tsv(os.path.join(rev_dir, b + ".tsv"))
        sk = read_tsv(os.path.join(sk_dir, b + ".tsv"))
        jd = read_tsv(os.path.join(judge_dir, b + ".tsv"))
        subset_ids = set(read_cards(os.path.join(sk_dir, b + ".subset.md")).keys()) if os.path.exists(os.path.join(sk_dir, b + ".subset.md")) else set()
        rows = []
        for g in cards:
            d = dict(rev.get(g, {}))
            if not d:
                rows.append({"gene_id": g, "verification": "not reviewed"})
                continue
            s, j = sk.get(g), jd.get(g)
            if g not in subset_ids:
                v = "single review (low impact: pipeline call accepted)"
            elif not s:
                v = "single review (verification missing)"
            elif s.get("verdict", "").lower() == "uphold":
                v = "verified: upheld by independent skeptic"
            elif j:
                w = j.get("winner", "").lower()
                for k in ("final_description", "dna_binding_tf", "tf_family", "published_ok"):
                    if j.get(k, "") != "":
                        d[k] = j[k]
                d["rationale"] = j.get("rationale", d.get("rationale", ""))
                d["decision"] = "revise" if w != "a" else d.get("decision", "")
                v = f"contested: resolved by judge ({'reviewer A' if w == 'a' else 'skeptic' if w in ('b', 'skeptic') else 'new call'})"
            else:
                v = "contested: unresolved (reviewer A kept)"
            d["verification"] = v
            rows.append(d)
            tot[v] = tot.get(v, 0) + 1
        with open(os.path.join(out_dir, b + ".tsv"), "w", newline="") as fo:
            w = csv.DictWriter(fo, fieldnames=COLS + ["verification"], delimiter="\t", lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    for k, v in sorted(tot.items(), key=lambda kv: -kv[1]):
        print(f"{v:6d}  {k}")


def export(out_tsv, *sets):
    cols = ["gene_id", "review_set", "batch", "reviewer_decision", "reviewer_description", "reviewer_dna_binding_tf",
            "reviewer_tf_family", "reviewer_published_ok", "reviewer_rationale", "skeptic_verdict", "skeptic_description",
            "skeptic_dna_binding_tf", "skeptic_tf_family", "skeptic_published_ok", "skeptic_argument", "judge_winner",
            "judge_description", "judge_dna_binding_tf", "judge_tf_family", "judge_published_ok", "judge_rationale"]
    n = 0
    with open(out_tsv, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for spec in sets:
            name, prefix = spec.split("=", 1)
            for cards_md in sorted(glob.glob(prefix + "cards/batch_*.md")):
                b = os.path.basename(cards_md)[:-3]
                rev = read_tsv(prefix + "decisions/" + b + ".tsv")
                sk = read_tsv(prefix + "skeptic/" + b + ".tsv")
                jd = read_tsv(prefix + "judge/" + b + ".tsv")
                for g in read_cards(cards_md):
                    a, s_, j = rev.get(g, {}), sk.get(g, {}), jd.get(g, {})
                    w.writerow([g, name, b, a.get("decision", ""), a.get("final_description", ""), a.get("dna_binding_tf", ""),
                                a.get("tf_family", ""), a.get("published_ok", ""), a.get("rationale", ""), s_.get("verdict", ""),
                                s_.get("final_description", ""), s_.get("dna_binding_tf", ""), s_.get("tf_family", ""),
                                s_.get("published_ok", ""), s_.get("argument", ""), j.get("winner", ""), j.get("final_description", ""),
                                j.get("dna_binding_tf", ""), j.get("tf_family", ""), j.get("published_ok", ""), j.get("rationale", "")])
                    n += 1
    print(n, "decisions ->", out_tsv)


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"subset": subset, "contested": contested, "finalize": finalize, "export": export}[cmd](*sys.argv[2:])
