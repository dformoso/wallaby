"""Builds deduplicated, human- and SDUST-masked `lr_prescreen_v2.fa` (plus `.hifi.mmi` & `.ont.mmi`) from `wallaby_nt_v2`.

Ensures 100% sequence-for-sequence parity between the long-read soft-clip/SA/unmapped minimap2 pre-screen
and the MMseqs2 classification database (`wallaby_nt_v2`), while dropping `HUMAN_SELF|*` records and
deduplicating overlapping `V5|` / `VIRAL|` / `DFAM_EUK|` / `SENTINEL_*|` entries by canonical accession
so circular viral hits combine cleanly on a single target ID (e.g. `NC_003977.2`).
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from wallaby import longread

_PREFIX_PRIORITY = {
    "V5": 0,
    "VIRAL": 1,
    "DFAM_EUK": 2,
    "V3": 3,
    "V4ADDON": 4,
}


def _prefix_rank(raw_id):
    if "|" not in raw_id:
        return (5, "")
    pfx = raw_id.split("|", 1)[0]
    if pfx in _PREFIX_PRIORITY:
        return (_PREFIX_PRIORITY[pfx], pfx)
    if pfx.startswith("SENTINEL_"):
        return (5, pfx)
    return (6, pfx)


def _canonical_id(raw_id):
    norm = longread._normalize_lr_target(raw_id)
    if norm != raw_id:
        return norm
    for pfx in ("V5|", "VIRAL|", "DFAM_EUK|", "V3|", "V4ADDON|"):
        if raw_id.startswith(pfx):
            return raw_id[len(pfx):]
    if raw_id.startswith("SENTINEL_") and "|" in raw_id:
        return raw_id.split("|", 1)[1]
    return raw_id


def _iter_fasta(path):
    hdr = None
    chunks = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(chunks)
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
    if hdr is not None:
        yield hdr, "".join(chunks)


def build_prescreen(mmseqs_db, out_fa, threads=4, build_mmi=True):
    db_p = Path(mmseqs_db)
    out_p = Path(out_fa)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    mmseqs_bin = shutil.which("mmseqs")
    if not mmseqs_bin:
        raise RuntimeError("mmseqs binary not found on PATH")
    mm2_bin = shutil.which("minimap2") if build_mmi else None
    if build_mmi and not mm2_bin:
        raise RuntimeError("minimap2 binary not found on PATH")

    raw_counts = Counter()
    kept_meta = {}  # canon_id -> (rank, pfx, seq_len, byte_seq_or_idx)
    dropped_human = 0
    dedup_skipped = 0

    with tempfile.TemporaryDirectory(prefix="wallaby-lrpre-") as td:
        dump_fa = Path(td) / "wallaby_nt_v2.fa"
        subprocess.run(
            [mmseqs_bin, "convert2fasta", str(db_p), str(dump_fa)],
            check=True,
        )
        # Pass 1: choose canonical winner per accession without holding all 650+ MB of sequence in RAM
        for raw_id, seq in _iter_fasta(dump_fa):
            if raw_id.startswith("HUMAN_SELF|"):
                dropped_human += 1
                continue
            rank, pfx = _prefix_rank(raw_id)
            raw_counts[pfx or "OTHER"] += 1
            cid = _canonical_id(raw_id)
            prev = kept_meta.get(cid)
            if prev is None:
                kept_meta[cid] = (rank, pfx or "OTHER", len(seq), raw_id)
            else:
                dedup_skipped += 1
                # Prefer higher-priority prefix; on tie prefer longer sequence
                if rank < prev[0] or (rank == prev[0] and len(seq) > prev[2]):
                    kept_meta[cid] = (rank, pfx or "OTHER", len(seq), raw_id)

        winners = {meta[3]: cid for cid, meta in kept_meta.items()}
        written_ids = set()
        kept_counts = Counter()
        total_bases = 0
        tmp_fa = out_p.with_name(f".{out_p.name}.{os.getpid()}.tmp")
        try:
            with open(tmp_fa, "w", encoding="utf-8", newline="\n") as fo:
                for raw_id, seq in _iter_fasta(dump_fa):
                    cid = winners.get(raw_id)
                    if cid is None or cid in written_ids:
                        continue
                    written_ids.add(cid)
                    _, pfx, _, _ = kept_meta[cid]
                    kept_counts[pfx] += 1
                    total_bases += len(seq)
                    fo.write(f">{cid}\n")
                    for i in range(0, len(seq), 80):
                        fo.write(seq[i:i + 80] + "\n")
            os.replace(tmp_fa, out_p)
        finally:
            if tmp_fa.exists():
                tmp_fa.unlink(missing_ok=True)

    mmi_sizes = {}
    if build_mmi:
        for plat, args in (
            ("hifi", ["-x", "map-hifi"]),
            ("ont", ["-x", "map-ont", "-k", "13", "-w", "5"]),
        ):
            mmi_p = out_p.with_suffix(f".{plat}.mmi")
            tmp_mmi = mmi_p.with_name(f".{mmi_p.name}.{os.getpid()}.tmp")
            try:
                cmd = [mm2_bin, *args, "-t", str(max(1, threads)), "-d", str(tmp_mmi), str(out_p)]
                subprocess.run(cmd, check=True)
                os.replace(tmp_mmi, mmi_p)
                mmi_sizes[plat] = mmi_p.stat().st_size
            finally:
                if tmp_mmi.exists():
                    tmp_mmi.unlink(missing_ok=True)

    summary = {
        "source_db": str(db_p),
        "out_fa": str(out_p),
        "fa_bytes": out_p.stat().st_size,
        "total_records": len(written_ids),
        "total_bases": total_bases,
        "dropped_human_self": dropped_human,
        "dedup_skipped": dedup_skipped,
        "raw_prefix_counts": dict(raw_counts),
        "kept_prefix_counts": dict(kept_counts),
        "mmi_bytes": mmi_sizes,
    }
    sum_p = out_p.with_suffix(".summary.json")
    sum_p.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mmseqs-db", default="data/mmseqs2_db/wallaby_nt_v2")
    ap.add_argument("--out", default="data/mmseqs2_db/lr_prescreen_v2.fa")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--no-mmi", action="store_true")
    args = ap.parse_args()
    summary = build_prescreen(args.mmseqs_db, args.out, threads=args.threads, build_mmi=not args.no_mmi)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
