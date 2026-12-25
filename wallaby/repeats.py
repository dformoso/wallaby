"""Fast RepeatMasker human-TE interval lookup for separating non-reference insertions from known human TE sites.

Reads a 4-column gzipped or plain TSV/BED file produced by tools/fetch_rmsk_te.py:
    chrom\tstart\tend\trepClass/repFamily:repName
"""
import gzip
from collections import defaultdict

import numpy as np


class Repeats:
    """Sorted per-chromosome TE intervals with O(log N) overlap and flank search."""

    def __init__(self, rows_by_chrom):
        self.tables = {}
        for chrom, rows in rows_by_chrom.items():
            rows.sort(key=lambda r: (r[0], r[1]))
            starts = np.array([r[0] for r in rows], dtype=np.int32)
            ends = np.array([r[1] for r in rows], dtype=np.int32)
            labels = [r[2] for r in rows]
            max_len = int((ends - starts).max()) if len(rows) else 0
            self.tables[chrom] = (starts, ends, labels, max_len)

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

        Hit dict: {"name": rep_name, "family": "LINE/L1", "distance": dist_bp, "inside": bool}.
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
        return {"name": parts["name"], "family": parts["family"], "distance": dist, "inside": dist == 0}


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
