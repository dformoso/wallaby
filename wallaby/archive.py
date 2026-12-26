"""Wallaby-lossless cleaned genome archiving (.wra.cram + .crai + .wra.json).

Retains both primary mates of every post-fastp-trimmed pair that could matter for
Wallaby integration calling (unmapped/half-mapped, end-clipped >= 8 bp,
supplementary/split, discordant, internal indel >= 3 bp, high edit rate > 3.5%,
or low-MAPQ clipped >= 5 bp), renumbers kept pair names sequentially for compact
CRAM 3.1 compression while preserving 100% cross-slice mate pairing, and drops
base qualities after fastp trimming.
"""
import argparse
import asyncio
import datetime as dt
import json
import os
import re
import shutil
import sys
from pathlib import Path

from .stages import StageError, run_chain

CLIP_BP = 8
MAX_TLEN = 1500
MAX_NM_RATE = 0.035
LOW_MAPQ_CLIP_BP = 5
MIN_INDEL_BP = 3
DEFAULT_FLOOR_GB = 150.0
CRAM_VERSION = "3.1"
CRAM_LEVEL = "7"
SCHEMA = 1

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_REASON_ORDER = ("unmapped", "supplementary", "clipped", "discordant", "indel", "high_nm", "low_mapq_clip")


def parse_cigar_metrics(cigar):
    """Return (leading_clip, trailing_clip, aligned_len, max_indel) from a SAM CIGAR string."""
    if not cigar or cigar == "*":
        return 0, 0, 0, 0
    ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
    if not ops:
        return 0, 0, 0, 0
    lead = 0
    i = 0
    while i < len(ops) and ops[i][1] in ("S", "H"):
        lead += ops[i][0]
        i += 1
    trail = 0
    j = len(ops) - 1
    while j >= i and ops[j][1] in ("S", "H"):
        trail += ops[j][0]
        j -= 1
    aligned = sum(n for n, op in ops if op in ("M", "=", "X", "I", "D"))
    max_indel = max((n for n, op in ops if op in ("I", "D")), default=0)
    return lead, trail, aligned, max_indel


def parse_cigar_clips_and_aligned(cigar):
    """Return (leading_clip, trailing_clip, aligned_len) from a SAM CIGAR string."""
    lead, trail, aligned, _ = parse_cigar_metrics(cigar)
    return lead, trail, aligned


def _record_reasons(cols):
    """Return the set of Wallaby-lossless keep reasons triggered by one SAM record."""
    reasons = set()
    flag = int(cols[1])
    if (flag & 0x4) or (flag & 0x8):
        reasons.add("unmapped")
    if (flag & 0x800) or any(tok.startswith("SA:Z:") for tok in cols[11:]):
        reasons.add("supplementary")
    lead, trail, aligned, max_indel = parse_cigar_metrics(cols[5])
    max_clip = max(lead, trail)
    if max_clip >= CLIP_BP:
        reasons.add("clipped")
    if max_indel >= MIN_INDEL_BP:
        reasons.add("indel")
    if (flag & 0x1) and (flag & 0xC) == 0 and (flag & 0x900) == 0:
        rname, rnext = cols[2], cols[6]
        tlen = int(cols[8])
        if (flag & 0x2) == 0 or rnext not in ("=", "*", rname) or abs(tlen) > MAX_TLEN:
            reasons.add("discordant")
    if aligned > 0:
        for tok in cols[11:]:
            if tok.startswith("NM:i:"):
                try:
                    if int(tok[5:]) / aligned > MAX_NM_RATE:
                        reasons.add("high_nm")
                except ValueError:
                    pass
                break
    try:
        mapq = int(cols[4])
    except ValueError:
        mapq = 0
    if mapq == 0 and max_clip >= LOW_MAPQ_CLIP_BP:
        reasons.add("low_mapq_clip")
    return reasons


def classify_pair_reasons(records):
    """Return the union of keep reasons across all SAM records sharing one pair QNAME."""
    reasons = set()
    for cols in records:
        reasons.update(_record_reasons(cols))
    return reasons


def should_keep_pair(records):
    """Return True if any alignment record of a read pair triggers a keep rule."""
    return bool(classify_pair_reasons(records))


def _norm_qname(qname):
    if qname.endswith(("/1", "/2")):
        return qname[:-2]
    return qname


def _emit_group(records, out_stream, state, q_mode):
    state["total_pairs"] += 1
    reasons = classify_pair_reasons(records)
    if not reasons:
        return
    state["kept_pairs"] += 1
    pair_id = str(state["kept_pairs"])
    for key in reasons:
        state["reasons"][key] += 1
    for cols in records:
        flag = int(cols[1])
        if flag & 0x900:  # emit primary alignments only (no secondary/supplementary duplicates)
            continue
        out = list(cols)
        out[0] = pair_id
        if q_mode == "drop" and out[9] != "*":
            out[10] = "I" * len(out[9])
        out_stream.write("\t".join(out) + "\n")


def filter_sam_stream(in_stream, out_stream, *, q_mode="drop"):
    """Filter a queryname-grouped SAM stream into a Wallaby-lossless SAM stream."""
    if q_mode not in ("drop", "keep"):
        raise ValueError(f"q_mode must be 'drop' or 'keep', not {q_mode!r}")
    state = {
        "total_pairs": 0,
        "kept_pairs": 0,
        "reasons": {name: 0 for name in _REASON_ORDER},
    }
    cur_name = None
    group = []
    for line in in_stream:
        if not line:
            continue
        if line[0] == "@":
            out_stream.write(line if line.endswith("\n") else line + "\n")
            continue
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) < 11:
            continue
        qname = _norm_qname(cols[0])
        if cur_name is None:
            cur_name = qname
            group = [cols]
        elif qname == cur_name:
            group.append(cols)
        else:
            _emit_group(group, out_stream, state, q_mode)
            cur_name = qname
            group = [cols]
    if group:
        _emit_group(group, out_stream, state, q_mode)
    total = state["total_pairs"]
    kept = state["kept_pairs"]
    return {
        "total_pairs": total,
        "kept_pairs": kept,
        "kept_fraction": round(kept / total, 6) if total else 0.0,
        "reasons": state["reasons"],
    }


def archive_paths(archive_dir, name):
    base = Path(archive_dir) / f"{name}.wra"
    return {
        "cram": Path(f"{base}.cram"),
        "crai": Path(f"{base}.cram.crai"),
        "json": Path(f"{base}.json"),
        "manifest": Path(archive_dir) / "manifest.jsonl",
    }


def already_archived(archive_dir, name):
    """True if .wra.cram, .wra.cram.crai, and .wra.json all exist and CRAM is non-empty."""
    paths = archive_paths(archive_dir, name)
    try:
        return (
            paths["cram"].stat().st_size > 0
            and paths["crai"].stat().st_size > 0
            and paths["json"].stat().st_size > 0
        )
    except OSError:
        return False


def _copy_atomic(src, dst):
    tmp = dst.parent / f".{dst.name}.tmp"
    try:
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _write_json_atomic(path, payload):
    tmp = path.parent / f".{path.name}.tmp"
    try:
        tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


async def ensure_mm2_index(recipient_prefix, budget, lock):
    """Build or reuse a minimap2 short-read index (.sr.mmi) next to the recipient FASTA."""
    prefix = Path(recipient_prefix)
    mmi = prefix.parent / f"{prefix.stem}.sr.mmi"
    marker = prefix.parent / f"{prefix.stem}.sr.mmi.done"
    async with lock:
        if marker.exists() and mmi.exists() and mmi.stat().st_size > 0:
            return mmi
        tmp_mmi = prefix.parent / f".{prefix.stem}.sr.mmi.tmp"
        log = prefix.parent / f"{prefix.stem}.sr.mmi.log"
        async with budget.reserve("mm2-index", prefix.stem, least=1, most=8, memory_gb=14) as granted:
            try:
                await run_chain(
                    [["minimap2", "-x", "sr", "-t", granted, "-d", tmp_mmi, prefix]],
                    log,
                    f"minimap2 index for {prefix.name}",
                )
                os.replace(tmp_mmi, mmi)
                marker.write_text(f"{mmi.stat().st_size}\n", encoding="utf-8")
            except BaseException:
                tmp_mmi.unlink(missing_ok=True)
                raise
        return mmi


def _free_gb(path):
    path = Path(path)
    while not path.exists() and path != path.parent:
        path = path.parent
    return shutil.disk_usage(path).free / 1e9


async def archive_sample(
    name,
    raw_source,
    recipient_prefix,
    mm2_index,
    archive_dir,
    work_dir,
    scan_dir,
    quality_report_path,
    budget,
    settings,
    *,
    trim=True,
    floor_gb=DEFAULT_FLOOR_GB,
    accession="",
    source_bytes=0,
    q_mode="drop",
):
    """Stream raw reads through fastp -> minimap2 -> WRA filter -> sorted CRAM 3.1 + index."""
    from . import fetch, stream
    from .pipeline import FIRST, NO_TRIM, TRIM, read_quality, told

    archive_dir = Path(archive_dir)
    if already_archived(archive_dir, name):
        return None
    archive_dir.mkdir(parents=True, exist_ok=True)
    avail = _free_gb(archive_dir)
    if avail < floor_gb:
        print(
            f"  {name}: skipping archive ({avail:.1f} GB free on {archive_dir}, floor is {floor_gb:.0f} GB)",
            file=sys.stderr,
            flush=True,
        )
        return None

    work_dir = Path(work_dir)
    scan_dir = Path(scan_dir)
    tmp = work_dir / "archive_tmp" / name
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)
    stats_path = tmp / "filter_stats.json"
    tmp_cram = tmp / f"{name}.wra.cram"
    tmp_crai = tmp / f"{name}.wra.cram.crai"
    log_path = tmp / "archive.log"
    slim = TRIM if trim else NO_TRIM

    archive_feed = None
    try:
        async with budget.reserve(
            "archive", name, least=min(6, settings.threads), most=min(16, settings.threads), memory_gb=14
        ) as granted:
            fastp_t = 2
            mm2_t = max(2, granted - 4)
            if isinstance(raw_source, fetch.Streamed):
                archive_feed = await stream.Feed.open(raw_source.sra, stream.slices_folder(work_dir))
                first_files = await archive_feed.start(max(2, min(6, granted // 2)))
                first_report = scan_dir / "fastp.json"
                if trim and not first_report.exists():
                    first_report = tmp / "first_fastp.json"
                    await run_chain(
                        [[
                            "fastp", "-i", first_files[0], "-I", first_files[1],
                            "--reads_to_process", FIRST, "--thread", 2,
                            "--json", first_report, "--html", "/dev/null", *TRIM,
                        ]],
                        tmp / "first.log",
                        f"archive first look at {name}",
                    )
                extra = told(first_report, first_files[0]) if trim and first_report.exists() else []
                kept_trim = [each for each in slim if each != "--detect_adapter_for_pe"]
                fastp_cmd = [
                    "fastp", "-i", archive_feed.mates[0], "-I", archive_feed.mates[1],
                    "--stdout", "--thread", fastp_t, "--dont_eval_duplication",
                    "--json", "/dev/null", "--html", "/dev/null", *extra, *kept_trim,
                ]
            else:
                r1, r2 = raw_source
                fastp_cmd = [
                    "fastp", "-i", r1, "-I", r2,
                    "--stdout", "--thread", fastp_t, "--dont_eval_duplication",
                    "--json", "/dev/null", "--html", "/dev/null", *slim,
                ]

            commands = [
                fastp_cmd,
                ["minimap2", "-ax", "sr", "--secondary=no", "-t", mm2_t, "-K", "100M", mm2_index, "-"],
                [sys.executable, "-m", "wallaby.archive", "_filter", "--stats", stats_path, "--q-mode", q_mode],
                ["samtools", "sort", "-@", 2, "-m", "512M", "-T", tmp / "sort", "-u", "-"],
                [
                    "samtools", "view", "-@", 2, "-C", "-T", recipient_prefix,
                    "--output-fmt-option", f"version={CRAM_VERSION}",
                    "--output-fmt-option", f"level={CRAM_LEVEL}",
                    "-o", tmp_cram, "-",
                ],
            ]
            try:
                await run_chain(commands, log_path, f"archive of {name}")
                if archive_feed is not None:
                    await archive_feed.finish()
            except BaseException:
                if archive_feed is not None:
                    await archive_feed.abort()
                raise

            await run_chain(
                [["samtools", "index", "-@", 2, tmp_cram]],
                tmp / "index.log",
                f"CRAM index of {name}",
            )

        filter_stats = json.loads(stats_path.read_text(encoding="utf-8"))
        cram_bytes = tmp_cram.stat().st_size
        crai_bytes = tmp_crai.stat().st_size
        src_bytes = int(source_bytes or 0)
        if not src_bytes and isinstance(raw_source, fetch.Streamed):
            try:
                src_bytes = raw_source.sra.stat().st_size
            except OSError:
                src_bytes = 0
        ratio = round(src_bytes / cram_bytes, 2) if src_bytes and cram_bytes else None

        quality = None
        if quality_report_path and Path(quality_report_path).exists():
            try:
                quality = read_quality(quality_report_path)
            except Exception:
                quality = None

        paths = archive_paths(archive_dir, name)
        _copy_atomic(tmp_cram, paths["cram"])
        _copy_atomic(tmp_crai, paths["crai"])

        sidecar = {
            "schema": SCHEMA,
            "sample": name,
            "accession": accession or name,
            "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "reference": Path(recipient_prefix).name,
            "cram_file": paths["cram"].name,
            "crai_file": paths["crai"].name,
            "cram_bytes": cram_bytes,
            "crai_bytes": crai_bytes,
            "source_bytes": src_bytes,
            "compression_ratio": ratio,
            "q_mode": q_mode,
            "rules": {
                "clip_bp": CLIP_BP,
                "max_tlen": MAX_TLEN,
                "max_nm_rate": MAX_NM_RATE,
                "low_mapq_clip_bp": LOW_MAPQ_CLIP_BP,
                "min_indel_bp": MIN_INDEL_BP,
            },
            "filter": filter_stats,
            "quality": quality,
        }
        _write_json_atomic(paths["json"], sidecar)

        summary = {
            "sample": name,
            "accession": accession or name,
            "created_utc": sidecar["created_utc"],
            "cram_bytes": cram_bytes,
            "source_bytes": src_bytes,
            "compression_ratio": ratio,
            "total_pairs": filter_stats["total_pairs"],
            "kept_pairs": filter_stats["kept_pairs"],
            "kept_fraction": filter_stats["kept_fraction"],
            "q_mode": q_mode,
        }
        with open(paths["manifest"], "a", encoding="utf-8") as mf:
            mf.write(json.dumps(summary) + "\n")
        return summary
    finally:
        if archive_feed is not None:
            archive_feed.close()
        shutil.rmtree(tmp, ignore_errors=True)


def _cmd_filter(args):
    stats = filter_sam_stream(sys.stdin, sys.stdout, q_mode=args.q_mode)
    if args.stats:
        _write_json_atomic(Path(args.stats), stats)
    return 0


def _cmd_inspect(args):
    target = Path(args.target)
    if target.is_dir():
        manifest = target / "manifest.jsonl"
        if not manifest.exists():
            print(f"No manifest.jsonl in {target}")
            return 0
        rows = [json.loads(line) for line in manifest.read_text(encoding="utf-8").splitlines() if line.strip()]
        total_cram = sum(r.get("cram_bytes", 0) for r in rows)
        total_src = sum(r.get("source_bytes", 0) for r in rows)
        avg_kept = (sum(r.get("kept_fraction", 0) for r in rows) / len(rows)) if rows else 0.0
        print(
            f"{len(rows)} archived samples | CRAM {total_cram / 1e9:.2f} GB | "
            f"source {total_src / 1e9:.2f} GB | mean kept {avg_kept * 100:.2f}%"
        )
        for row in rows[-10:]:
            print(
                f"  {row['sample']}: {row['cram_bytes'] / 1e6:.1f} MB "
                f"({row.get('kept_pairs', 0):,}/{row.get('total_pairs', 0):,} pairs, "
                f"{row.get('kept_fraction', 0) * 100:.2f}%)"
            )
        return 0
    sidecar = target.with_name(target.name.removesuffix(".cram") + ".json")
    if sidecar.exists():
        print(sidecar.read_text(encoding="utf-8").rstrip())
        return 0
    print(f"No sidecar found for {target}", file=sys.stderr)
    return 1


def main(argv=None):
    parser = argparse.ArgumentParser(prog="wallaby.archive")
    sub = parser.add_subparsers(dest="command", required=True)

    flt = sub.add_parser("_filter", help="filter queryname-grouped SAM stream from stdin to stdout")
    flt.add_argument("--stats", default="")
    flt.add_argument("--q-mode", choices=["drop", "keep"], default="drop")
    flt.set_defaults(handler=_cmd_filter)

    insp = sub.add_parser("inspect", help="inspect an archive directory or .wra.cram sidecar")
    insp.add_argument("target")
    insp.set_defaults(handler=_cmd_inspect)

    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
