"""Shared rules for the A17 T2T v6.0 gene set: descriptions of non-coding classes and the DAP-seq
recommendation."""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from tf_vocab import is_tf_name  # noqa: E402

CLASSES = ["protein_coding", "pseudogene", "gene_fragment", "transposable_element", "readthrough", "partial_model",
           "lncRNA_candidate", "unsupported_orf", "lncRNA", "ncRNA"]
PREFIX = re.compile(r"^(Pseudogene: |Gene fragment \(possible pseudogene\): |Partial model \(superseded by a more complete model\): )")
MODEL_PROBLEM = r"\btruncated\b|\bincomplete\b|\bsplit\b|\bpartial\b|lacking (the )?DNA-binding|\bfragment(ary|s)?\b|mis-?splic"


def describe(cls, base, aa="", parts=None):
    """Description shown for a gene of class `cls` whose protein (or source protein) is named `base`."""
    base = PREFIX.sub("", base or "Uncharacterized protein")
    if cls == "pseudogene":
        return f"Pseudogene: {base}"
    if cls == "gene_fragment":
        return f"Gene fragment (possible pseudogene): {base}"
    if cls == "lncRNA_candidate":
        return f"Possible non-coding RNA (short ORF of {aa or '?'} aa without coding evidence)"
    if cls == "unsupported_orf":
        return "Unsupported ORF (no transcript, homology or domain evidence)"
    if cls == "readthrough":
        return "Read-through transcript joining: " + " + ".join(parts) if parts else base
    if cls == "partial_model":
        return f"Partial model (superseded by a more complete model): {base}"
    return base


def dapseq(cls, desc, tf, caveat, flag_text, rebuilt=False, inrae_desc=""):
    """DAP-seq recommendation for one gene ('' when the gene is irrelevant to a TF panel). flag_text holds the gene-model
    flags, the review rationale and the description; rebuilt=True ignores them (not used: rebuilt models carry their own flags)."""
    if cls in ("lncRNA", "ncRNA"):
        return ""
    issue = (not rebuilt) and bool(re.search(MODEL_PROBLEM, flag_text, re.I))
    if tf == "yes":
        if cls != "protein_coding":
            return "exclude: " + cls.replace("_", " ")
        if issue:
            return "include, but check the gene model"
        if caveat:
            return "include with caveat: " + caveat
        return "include"
    base = PREFIX.sub("", desc)
    if cls == "protein_coding" and issue and is_tf_name(base):
        return "TF gene with incomplete model: clone from a full-length model instead"
    if is_tf_name(base) or "transcription factor" in inrae_desc.lower():
        return "exclude: not a sequence-specific DNA-binding TF" if cls == "protein_coding" else "exclude: " + cls.replace("_", " ")
    return ""
