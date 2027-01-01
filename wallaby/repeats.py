"""Fast RepeatMasker human-TE interval lookup for separating non-reference insertions from known human TE sites.

Reads a 4-column gzipped or plain TSV/BED file produced by tools/fetch_rmsk_te.py:
    chrom\tstart\tend\trepClass/repFamily:repName
"""
import gzip
import re
from collections import defaultdict

import numpy as np

_NON_TE_CLASS_MAP = {
    "simple_repeat": "simple_repeat",
    "satellite": "satellite",
    "low_complexity": "low_complexity",
    "rrna": "rRNA",
    "rdna": "rRNA",
    "centromeric": "centromeric",
}
_NON_TE_CLASSES = frozenset(_NON_TE_CLASS_MAP.values())
_CANONICAL_TE_CLASSES = frozenset({"LINE", "SINE", "LTR", "DNA", "RC", "RETROPOSON", "TRANSPOSON", "SVA", "ERV"})
_CENTROMERIC_RE = re.compile(r"(?:^|[/_\-])(centr|alr|alpha|bsat|hsat|sst1|gsat|acromeric)", re.IGNORECASE)


def classify_repeat(family, name=""):
    """Classifies a RepeatMasker `repClass/repFamily` tag into canonical TE vs non-TE repeat classes."""
    fam = family or ""
    rep_class = fam.split("/", 1)[0].strip()
    low = rep_class.lower()
    if low == "satellite" and _CENTROMERIC_RE.search(f"{fam}:{name}"):
        return "centromeric"
    mapped = _NON_TE_CLASS_MAP.get(low)
    if mapped:
        return mapped
    if rep_class.upper() in _CANONICAL_TE_CLASSES:
        return "TE"
    if _CENTROMERIC_RE.search(f"{fam}:{name}"):
        return "centromeric"
    if (name or "").upper().startswith("RDNA"):
        return "rRNA"
    return "other"


class Repeats:
    """Sorted per-chromosome RepeatMasker intervals with O(log N) overlap and flank search."""

    def __init__(self, rows_by_chrom):
        self.tables = {}
        seen_classes = set()
        for chrom, rows in rows_by_chrom.items():
            rows.sort(key=lambda r: (r[0], r[1]))
            starts = np.array([r[0] for r in rows], dtype=np.int32)
            ends = np.array([r[1] for r in rows], dtype=np.int32)
            labels = [r[2] for r in rows]
            for lbl in labels:
                parts = self._split_label(lbl)
                seen_classes.add(classify_repeat(parts["family"], parts["name"]))
            max_len = int((ends - starts).max()) if len(rows) else 0
            self.tables[chrom] = (starts, ends, labels, max_len)
        self.seen_classes = frozenset(seen_classes)
        self.has_non_te_repeats = bool(self.seen_classes & _NON_TE_CLASSES)
        self.te_bed_only = not self.has_non_te_repeats

    @staticmethod
    def _spellings(chrom):
        short = chrom.removeprefix("chr")
        yield from (chrom, short, f"chr{short}")
        if short in ("M", "MT"):
            yield from ("M", "MT", "chrM", "chrMT")

    def _table(self, chrom):
        for spelling in self._spellings(chrom):
            if spelling in self.tables:
                return self.tables[spelling]
        return None

    @staticmethod
    def _split_label(label):
        family, sep, name = label.partition(":")
        if not sep:
            return {"family": "", "name": label}
        return {"family": family, "name": name}

    def overlap(self, chrom, start, end, flank=500):
        """Returns best repeat hit within `flank` bp of [start, end] (0-based/1-based tolerant), or None.

        Hit dict: {"name", "family", "repeat_class", "distance", "inside"}.
        """
        table = self._table(chrom)
        if table is None:
            return None
        starts, ends, labels, max_len = table
        if not len(starts):
            return None
        lo = int(start) - flank
        hi = int(end) + flank
        left = int(np.searchsorted(starts, lo - max_len, side="left"))
        right = int(np.searchsorted(starts, hi, side="right"))
        if left >= right:
            return None
        sub_s = starts[left:right]
        sub_e = ends[left:right]
        hit_mask = sub_e >= lo
        if not np.any(hit_mask):
            return None
        hits = np.flatnonzero(hit_mask)
        best = None
        for idx in hits:
            rs = int(sub_s[idx])
            re_ = int(sub_e[idx])
            if re_ >= start and rs <= end:
                dist = 0
            elif rs > end:
                dist = rs - int(end)
            else:
                dist = int(start) - re_
            cand = (dist, -(re_ - rs), left + int(idx))
            if best is None or cand < best:
                best = cand
        if best is None or best[0] > flank:
            return None
        dist, _, pos = best
        parts = self._split_label(labels[pos])
        rclass = classify_repeat(parts["family"], parts["name"])
        return {"name": parts["name"], "family": parts["family"], "repeat_class": rclass, "distance": dist, "inside": dist == 0}


def load_repeats(path):
    """Loads a 4-column gzipped or plain TSV/BED file of human TE coordinates."""
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = defaultdict(list)
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            rows[parts[0]].append((int(parts[1]), int(parts[2]), parts[3]))
    return Repeats(rows)
