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
from collections import Counter
import datetime as dt
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import zlib
from pathlib import Path
try:
    import fcntl
except ImportError:
    fcntl = None

from .stages import free_gb as _free_gb, run_chain, stop as _stop_procs, write_json

_MANIFEST_LOCK = threading.Lock()

CLIP_BP = 8
MAX_TLEN = 1500
MAX_NM_RATE = 0.035
LOW_MAPQ_CLIP_BP = 5
MIN_INDEL_BP = 3
DEFAULT_FLOOR_GB = 150.0
CRAM_VERSION = "3.1"
CRAM_LEVEL = "2"
SCHEMA = 1
_FUSED_SORT_SUPPORTED = None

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


def _write_depth_track(depth_out, depth_map, read_len_sum, read_cnt, bin_bp=1024):
    """Writes a compact gzipped 1-kb uint16 primary-alignment count track (`*.wra.depth.gz`)."""
    import gzip
    import struct
    if not depth_out or not depth_map:
        return None
    chroms = []
    nonzero = []
    raw_chunks = []
    for cname, arr in depth_map.items():
        if hasattr(arr, "tobytes"):
            n_bins = int(arr.shape[0])
            chroms.append([cname, n_bins])
            raw_chunks.append(arr.astype("<u2", copy=False).tobytes())
            # Subsample for fast median estimate
            step = max(1, n_bins // 50000)
            nz = arr[::step]
            nz = nz[nz > 0]
            if nz.size:
                nonzero.extend(nz.tolist())
        else:
            n_bins = len(arr)
            chroms.append([cname, n_bins])
            raw_chunks.append(struct.pack(f"<{n_bins}H", *arr))
            step = max(1, n_bins // 50000)
            for v in arr[::step]:
                if v > 0:
                    nonzero.append(v)
    mean_rl = (read_len_sum / read_cnt) if read_cnt > 0 else 150.0
    if nonzero:
        nonzero.sort()
        med_cnt = nonzero[len(nonzero) // 2]
        med_depth = round(med_cnt * mean_rl / bin_bp, 2)
    else:
        med_depth = 0.0
    meta = {
        "schema": 1,
        "bin_bp": bin_bp,
        "mean_read_len": round(mean_rl, 1),
        "median_depth": med_depth,
        "chroms": chroms,
    }
    p = Path(depth_out)
    tmp = p.parent / f".{p.name}.{os.getpid()}.tmp"
    try:
        with gzip.open(tmp, "wb", compresslevel=3) as fh:
            fh.write((json.dumps(meta, separators=(",", ":")) + "\n").encode("utf-8"))
            for chunk in raw_chunks:
                fh.write(chunk)
        os.replace(tmp, p)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return meta


def filter_sam_stream(in_stream, out_stream, *, q_mode="drop", depth_out=None, bin_bp=1024):
    """Filter a queryname-grouped SAM stream into a Wallaby-lossless SAM stream."""
    if q_mode not in ("drop", "keep"):
        raise ValueError(f"q_mode must be 'drop' or 'keep', not {q_mode!r}")
    state = {
        "total_pairs": 0,
        "kept_pairs": 0,
        "reasons": {name: 0 for name in _REASON_ORDER},
    }
    track_depth = bool(depth_out)
    depth_map = {}
    read_len_sum = 0
    read_cnt = 0
    cur_name = None
    group = []
    for line in in_stream:
        if not line:
            continue
        if line[0] == "@":
            if track_depth and line.startswith("@SQ\t"):
                sn = ln = None
                for tok in line.rstrip("\r\n").split("\t")[1:]:
                    if tok.startswith("SN:"):
                        sn = tok[3:]
                    elif tok.startswith("LN:"):
                        try:
                            ln = int(tok[3:])
                        except ValueError:
                            ln = None
                if sn and ln and ln > 0 and (re.fullmatch(r"(?:chr)?(?:\d{1,2}|X|Y|M|MT)", sn)):
                    n_bins = (ln + bin_bp - 1) // bin_bp
                    depth_map[sn] = [0] * n_bins
            out_stream.write(line if line.endswith("\n") else line + "\n")
            continue
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) < 11:
            continue
        if track_depth:
            try:
                fl = int(cols[1])
                if not (fl & 0xD04) and int(cols[4]) >= 20:
                    arr = depth_map.get(cols[2])
                    if arr is not None:
                        bi = (int(cols[3]) - 1) // bin_bp
                        if 0 <= bi < len(arr) and arr[bi] < 65535:
                            arr[bi] += 1
                        seq_s = cols[9]
                        if seq_s and seq_s != "*":
                            read_len_sum += len(seq_s)
                            read_cnt += 1
            except (ValueError, IndexError):
                pass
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
    res = {
        "total_pairs": total,
        "kept_pairs": kept,
        "kept_fraction": round(kept / total, 6) if total else 0.0,
        "reasons": state["reasons"],
    }
    if track_depth and depth_map:
        dmeta = _write_depth_track(depth_out, depth_map, read_len_sum, read_cnt, bin_bp=bin_bp)
        if dmeta:
            res["median_depth"] = dmeta["median_depth"]
    return res


_NUMBA_FILTER = None
_NUMBA_AVAILABLE = None
_nb_np = None


def _nb_norm_qend(data, s, e):
    if e - s >= 2 and data[e - 2] == 47 and (data[e - 1] == 49 or data[e - 1] == 50):
        return e - 2
    return e


def _nb_bytes_eq(data, s1, e1, s2, e2):
    n = e1 - s1
    if n != e2 - s2:
        return False
    for i in range(n):
        if data[s1 + i] != data[s2 + i]:
            return False
    return True


def _nb_parse_uint(data, s, e):
    v = 0
    for i in range(s, e):
        b = data[i]
        if 48 <= b <= 57:
            v = v * 10 + (b - 48)
    return v


def _nb_parse_int_strict(data, s, e):
    if s >= e:
        return 0, False
    neg = False
    i = s
    if data[i] == 45:
        neg = True
        i += 1
    elif data[i] == 43:
        i += 1
    if i >= e:
        return 0, False
    v = 0
    for j in range(i, e):
        b = data[j]
        if b < 48 or b > 57:
            return 0, False
        v = v * 10 + (b - 48)
    return (-v if neg else v), True


def _nb_parse_cigar(data, s, e):
    if s >= e or (e - s == 1 and data[s] == 42):
        return 0, 0, 0, 0
    if data[e - 1] == 77:
        all_d = True
        num = 0
        for i in range(s, e - 1):
            b = data[i]
            if 48 <= b <= 57:
                num = num * 10 + (b - 48)
            else:
                all_d = False
                break
        if all_d and num > 0:
            return 0, 0, num, 0
    lead = 0
    trail = 0
    aligned = 0
    max_indel = 0
    seen_non_clip = False
    num = 0
    for i in range(s, e):
        b = data[i]
        if 48 <= b <= 57:
            num = num * 10 + (b - 48)
        else:
            if b == 83 or b == 72:  # S or H
                if not seen_non_clip:
                    lead += num
                else:
                    trail += num
            else:
                seen_non_clip = True
                trail = 0
                if b == 77 or b == 61 or b == 88:  # M, =, X
                    aligned += num
                elif b == 73 or b == 68:  # I, D
                    aligned += num
                    if num > max_indel:
                        max_indel = num
            num = 0
    return lead, trail, aligned, max_indel


def _nb_write_uint(out, pos, val):
    if val == 0:
        out[pos] = 48
        return pos + 1
    tmp = _nb_np.empty(24, dtype=_nb_np.uint8)
    n = 0
    while val > 0:
        tmp[n] = 48 + (val % 10)
        val //= 10
        n += 1
    for i in range(n - 1, -1, -1):
        out[pos] = tmp[i]
        pos += 1
    return pos


def _nb_copy_bytes(data, s, e, out, pos):
    for i in range(s, e):
        out[pos] = data[i]
        pos += 1
    return pos


def _nb_eval_and_emit_depth(
    data, out, out_pos, q_mode_drop, counts, grp_n,
    g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
    g_ci, g_bi, g_slen, depth_offs, depth_lens, depth_buf, rl_acc,
):
    needed = 0
    r_mask = 0
    for k in range(grp_n):
        r_mask |= g_mask[k]
        if (g_flag[k] & 0x900) == 0:
            row_bytes = (g_le[k] - g_f0e[k]) + 24
            if q_mode_drop:
                seq_s = g_f9s[k]
                seq_len = g_f9e[k] - seq_s
                if not (seq_len == 1 and data[seq_s] == 42):
                    qual_len = g_f10e[k] - g_f10s[k]
                    if seq_len > qual_len:
                        row_bytes += seq_len - qual_len
            needed += row_bytes
    if r_mask != 0 and out_pos + needed > out.shape[0]:
        return -1
    for k in range(grp_n):
        ci = g_ci[k]
        if ci >= 0:
            bi = g_bi[k]
            if 0 <= bi < depth_lens[ci]:
                idx = depth_offs[ci] + bi
                if depth_buf[idx] < 65535:
                    depth_buf[idx] += 1
            slen = g_slen[k]
            if slen > 0:
                rl_acc[0] += slen
                rl_acc[1] += 1
    counts[0] += 1
    if r_mask == 0:
        return out_pos
    counts[1] += 1
    pair_id = counts[1]
    for bit in range(7):
        if r_mask & (1 << bit):
            counts[2 + bit] += 1
    for k in range(grp_n):
        if g_flag[k] & 0x900:
            continue
        out_pos = _nb_write_uint(out, out_pos, pair_id)
        out_pos = _nb_copy_bytes(data, g_f0e[k], g_f10s[k], out, out_pos)
        seq_s = g_f9s[k]
        seq_e = g_f9e[k]
        seq_len = seq_e - seq_s
        if q_mode_drop and not (seq_len == 1 and data[seq_s] == 42):
            for _ in range(seq_len):
                out[out_pos] = 73  # 'I'
                out_pos += 1
        else:
            out_pos = _nb_copy_bytes(data, g_f10s[k], g_f10e[k], out, out_pos)
        out_pos = _nb_copy_bytes(data, g_f10e[k], g_le[k], out, out_pos)
        out[out_pos] = 10
        out_pos += 1
    return out_pos


def _nb_filter_chunk_depth(
    data, start_pos, out, q_mode_drop, flush_last, counts,
    g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
    g_ci, g_bi, g_slen,
    flat_names, name_offs, name_lens, depth_offs, depth_lens, depth_buf, rl_acc, bin_bp_,
):
    n = data.shape[0]
    n_chr = name_lens.shape[0]
    pos = start_pos
    out_pos = 0
    cur_qs = -1
    cur_qe = -1
    grp_n = 0
    grp_cap = g_ls.shape[0]
    last_ci = -1
    fs = _nb_np.empty(12, dtype=_nb_np.int64)
    fe = _nb_np.empty(12, dtype=_nb_np.int64)
    while pos < n:
        nl = pos
        while nl < n and data[nl] != 10:
            nl += 1
        if nl == n and not flush_last:
            return 0, out_pos, (g_ls[0] if grp_n > 0 else pos)
        le = nl
        if le > pos and data[le - 1] == 13:
            le -= 1
        ls = pos
        pos = nl + 1 if nl < n else n
        if le == ls:
            continue
        if data[ls] == 64:
            if grp_n > 0:
                res = _nb_eval_and_emit_depth(
                    data, out, out_pos, q_mode_drop, counts, grp_n,
                    g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
                    g_ci, g_bi, g_slen, depth_offs, depth_lens, depth_buf, rl_acc,
                )
                if res < 0:
                    return -1, out_pos, g_ls[0]
                out_pos = res
                grp_n = 0
                cur_qs = -1
            if out_pos + (le - ls) + 1 > out.shape[0]:
                return -1, out_pos, ls
            out_pos = _nb_copy_bytes(data, ls, le, out, out_pos)
            out[out_pos] = 10
            out_pos += 1
            continue

        nf = 0
        f0 = ls
        i = ls
        while i < le and nf < 11:
            if data[i] == 9:
                fs[nf] = f0
                fe[nf] = i
                nf += 1
                f0 = i + 1
            i += 1
        if nf < 10:
            continue
        if nf == 10:
            fs[10] = f0
            fe[10] = le
            opt_s = le
        else:
            opt_s = f0

        qs = fs[0]
        qe = _nb_norm_qend(data, fs[0], fe[0])
        if grp_n > 0 and not _nb_bytes_eq(data, cur_qs, cur_qe, qs, qe):
            res = _nb_eval_and_emit_depth(
                data, out, out_pos, q_mode_drop, counts, grp_n,
                g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
                g_ci, g_bi, g_slen, depth_offs, depth_lens, depth_buf, rl_acc,
            )
            if res < 0:
                return -1, out_pos, g_ls[0]
            out_pos = res
            grp_n = 0
        if grp_n >= grp_cap:
            return -2, out_pos, g_ls[0]
        if grp_n == 0:
            cur_qs = qs
            cur_qe = qe

        flag = _nb_parse_uint(data, fs[1], fe[1])
        rmask = 0
        if (flag & 0x4) or (flag & 0x8):
            rmask |= 1
        if flag & 0x800:
            rmask |= 2
        lead, trail, aligned, max_indel = _nb_parse_cigar(data, fs[5], fe[5])
        max_clip = lead if lead >= trail else trail
        if max_clip >= CLIP_BP:
            rmask |= 4
        if max_indel >= MIN_INDEL_BP:
            rmask |= 16
        if (flag & 0x1) and (flag & 0xC) == 0 and (flag & 0x900) == 0:
            tlen, _ = _nb_parse_int_strict(data, fs[8], fe[8])
            if tlen < 0:
                tlen = -tlen
            rn_s = fs[6]
            rn_e = fe[6]
            rn_len = rn_e - rn_s
            same_ref = (
                (rn_len == 1 and (data[rn_s] == 61 or data[rn_s] == 42))
                or _nb_bytes_eq(data, rn_s, rn_e, fs[2], fe[2])
            )
            if (flag & 0x2) == 0 or (not same_ref) or tlen > MAX_TLEN:
                rmask |= 8
        mapq, ok_mq = _nb_parse_int_strict(data, fs[4], fe[4])
        if not ok_mq:
            mapq = 0
        if mapq == 0 and max_clip >= LOW_MAPQ_CLIP_BP:
            rmask |= 64

        ci = -1
        bi = -1
        slen_d = 0
        if n_chr > 0 and (flag & 0xD04) == 0 and mapq >= 20:
            rlen = fe[2] - fs[2]
            if last_ci >= 0 and name_lens[last_ci] == rlen:
                ok = True
                off = name_offs[last_ci]
                for k in range(rlen):
                    if flat_names[off + k] != data[fs[2] + k]:
                        ok = False
                        break
                if ok:
                    ci = last_ci
            if ci < 0:
                for c in range(n_chr):
                    if name_lens[c] == rlen:
                        ok = True
                        off = name_offs[c]
                        for k in range(rlen):
                            if flat_names[off + k] != data[fs[2] + k]:
                                ok = False
                                break
                        if ok:
                            ci = c
                            last_ci = c
                            break
            if ci >= 0:
                rpos = _nb_parse_uint(data, fs[3], fe[3])
                bi = (rpos - 1) // bin_bp_
                sl = fe[9] - fs[9]
                if sl > 0 and not (sl == 1 and data[fs[9]] == 42):
                    slen_d = sl

        seen_nm = False
        ts = opt_s
        while ts < le:
            if data[ts] == 9:
                ts += 1
            te = ts
            while te < le and data[te] != 9:
                te += 1
            tlen_b = te - ts
            if tlen_b >= 5:
                b0 = data[ts]
                b1 = data[ts + 1]
                b2 = data[ts + 2]
                b3 = data[ts + 3]
                b4 = data[ts + 4]
                if b0 == 83 and b1 == 65 and b2 == 58 and b3 == 90 and b4 == 58:
                    rmask |= 2
                elif (not seen_nm) and aligned > 0 and b0 == 78 and b1 == 77 and b2 == 58 and b3 == 105 and b4 == 58:
                    nm, ok_nm = _nb_parse_int_strict(data, ts + 5, te)
                    if ok_nm and nm / aligned > MAX_NM_RATE:
                        rmask |= 32
                    seen_nm = True
            ts = te

        g_ls[grp_n] = ls
        g_le[grp_n] = le
        g_f0e[grp_n] = fe[0]
        g_f9s[grp_n] = fs[9]
        g_f9e[grp_n] = fe[9]
        g_f10s[grp_n] = fs[10]
        g_f10e[grp_n] = fe[10]
        g_flag[grp_n] = flag
        g_mask[grp_n] = rmask
        g_ci[grp_n] = ci
        g_bi[grp_n] = bi
        g_slen[grp_n] = slen_d
        grp_n += 1

    if grp_n > 0:
        if flush_last:
            res = _nb_eval_and_emit_depth(
                data, out, out_pos, q_mode_drop, counts, grp_n,
                g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
                g_ci, g_bi, g_slen, depth_offs, depth_lens, depth_buf, rl_acc,
            )
            if res < 0:
                return -1, out_pos, g_ls[0]
            return 0, res, n
        return 0, out_pos, g_ls[0]
    return 0, out_pos, n


def _get_numba_filter():
    """Lazily compile the cached module-level Numba raw-byte Profile B SAM filter, or return None if unavailable."""
    global _NUMBA_FILTER, _NUMBA_AVAILABLE, _nb_np
    global _nb_norm_qend, _nb_bytes_eq, _nb_parse_uint, _nb_parse_int_strict
    global _nb_parse_cigar, _nb_write_uint, _nb_copy_bytes
    global _nb_eval_and_emit_depth, _nb_filter_chunk_depth
    if _NUMBA_AVAILABLE is False:
        return None
    if _NUMBA_FILTER is not None:
        return _NUMBA_FILTER
    try:
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
        if not os.access(Path(__file__).resolve().parent, os.W_OK):
            import tempfile
            os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "wallaby_numba_cache"))
        import numpy as np
        from numba import njit
    except Exception:
        _NUMBA_AVAILABLE = False
        return None

    _nb_np = np
    _nb_norm_qend = njit(cache=True)(_nb_norm_qend)
    _nb_bytes_eq = njit(cache=True)(_nb_bytes_eq)
    _nb_parse_uint = njit(cache=True)(_nb_parse_uint)
    _nb_parse_int_strict = njit(cache=True)(_nb_parse_int_strict)
    _nb_parse_cigar = njit(cache=True)(_nb_parse_cigar)
    _nb_write_uint = njit(cache=True)(_nb_write_uint)
    _nb_copy_bytes = njit(cache=True)(_nb_copy_bytes)
    _nb_eval_and_emit_depth = njit(cache=True)(_nb_eval_and_emit_depth)
    _nb_filter_chunk_depth = njit(cache=True)(_nb_filter_chunk_depth)

    _NUMBA_FILTER = (np, _nb_filter_chunk_depth)
    _NUMBA_AVAILABLE = True
    return _NUMBA_FILTER


def filter_sam_binary(in_buf, out_buf, *, q_mode="drop", chunk_bytes=4 << 20, depth_out=None, bin_bp=1024):
    """Numba-accelerated raw-byte equivalent of filter_sam_stream (falls back to Python if unavailable)."""
    if q_mode not in ("drop", "keep"):
        raise ValueError(f"q_mode must be 'drop' or 'keep', not {q_mode!r}")
    compiled = _get_numba_filter()
    if compiled is None:
        import io
        return filter_sam_stream(
            io.TextIOWrapper(in_buf, encoding="utf-8", errors="replace"),
            io.TextIOWrapper(out_buf, encoding="utf-8", write_through=True),
            q_mode=q_mode,
            depth_out=depth_out,
            bin_bp=bin_bp,
        )
    np, _filter_chunk_depth_nb = compiled
    track_depth = bool(depth_out)
    q_mode_drop = q_mode == "drop"
    counts = np.zeros(9, dtype=np.int64)
    grp_cap = 1024
    g_ls = np.empty(grp_cap, dtype=np.int64)
    g_le = np.empty(grp_cap, dtype=np.int64)
    g_f0e = np.empty(grp_cap, dtype=np.int64)
    g_f9s = np.empty(grp_cap, dtype=np.int64)
    g_f9e = np.empty(grp_cap, dtype=np.int64)
    g_f10s = np.empty(grp_cap, dtype=np.int64)
    g_f10e = np.empty(grp_cap, dtype=np.int64)
    g_flag = np.empty(grp_cap, dtype=np.int64)
    g_mask = np.empty(grp_cap, dtype=np.int64)
    g_ci = np.empty(grp_cap, dtype=np.int64)
    g_bi = np.empty(grp_cap, dtype=np.int64)
    g_slen = np.empty(grp_cap, dtype=np.int64)
    out_arr = np.empty(max(chunk_bytes * 2 + 65536, 1 << 20), dtype=np.uint8)

    depth_init = not track_depth
    chrom_names = []
    flat_names = np.empty(0, dtype=np.uint8)
    name_offs = np.empty(0, dtype=np.int64)
    name_lens = np.empty(0, dtype=np.int64)
    depth_offs = np.empty(0, dtype=np.int64)
    depth_lens = np.empty(0, dtype=np.int64)
    depth_buf = np.empty(0, dtype=np.uint16)
    rl_acc = np.zeros(2, dtype=np.int64)
    hdr_chroms = []
    seen_chroms = set()

    carry = b""
    eof = False
    while not eof:
        chunk = in_buf.read(chunk_bytes)
        if not chunk:
            eof = True
        data_bytes = carry + chunk if carry else chunk
        if not data_bytes:
            break
        start_off = 0
        if not depth_init:
            n_b = len(data_bytes)
            pos_b = 0
            while pos_b < n_b:
                nl = data_bytes.find(b"\n", pos_b)
                if nl < 0:
                    if not eof:
                        break
                    nl = n_b
                le = nl - 1 if nl > pos_b and data_bytes[nl - 1] == 13 else nl
                if le == pos_b:
                    pos_b = nl + 1 if nl < n_b else n_b
                    continue
                if data_bytes[pos_b] != 64:
                    depth_init = True
                    break
                hline = data_bytes[pos_b:le]
                if hline.startswith(b"@SQ\t"):
                    sn = ln = None
                    for tok in hline.split(b"\t")[1:]:
                        if tok.startswith(b"SN:"):
                            sn = tok[3:].decode("ascii", errors="ignore")
                        elif tok.startswith(b"LN:"):
                            try:
                                ln = int(tok[3:])
                            except ValueError:
                                ln = None
                    if sn and ln and ln > 0 and re.fullmatch(r"(?:chr)?(?:\d{1,2}|X|Y|M|MT)", sn):
                        if sn not in seen_chroms:
                            seen_chroms.add(sn)
                            hdr_chroms.append((sn, (ln + bin_bp - 1) // bin_bp))
                out_buf.write(hline)
                out_buf.write(b"\n")
                pos_b = nl + 1 if nl < n_b else n_b
            start_off = pos_b
            if not depth_init and not eof:
                carry = data_bytes[start_off:]
                continue
            depth_init = True
            if hdr_chroms:
                chrom_names = [c for c, _ in hdr_chroms]
                nb_list = [nb for _, nb in hdr_chroms]
                raw_names = [c.encode("ascii") for c in chrom_names]
                flat_names = np.frombuffer(b"".join(raw_names), dtype=np.uint8)
                offs, cur = [], 0
                for rn in raw_names:
                    offs.append(cur)
                    cur += len(rn)
                name_offs = np.array(offs, dtype=np.int64)
                name_lens = np.array([len(rn) for rn in raw_names], dtype=np.int64)
                doffs, dcur = [], 0
                for nb in nb_list:
                    doffs.append(dcur)
                    dcur += nb
                depth_offs = np.array(doffs, dtype=np.int64)
                depth_lens = np.array(nb_list, dtype=np.int64)
                depth_buf = np.zeros(dcur, dtype=np.uint16)
            if start_off >= n_b:
                carry = b""
                continue

        data = np.frombuffer(bytearray(data_bytes), dtype=np.uint8)
        need_out = (data.shape[0] - start_off) * 2 + 65536
        if out_arr.shape[0] < need_out:
            out_arr = np.empty(need_out, dtype=np.uint8)
        cur_start = start_off
        while True:
            status, out_pos, next_start = _filter_chunk_depth_nb(
                data, cur_start, out_arr, q_mode_drop, eof, counts,
                g_ls, g_le, g_f0e, g_f9s, g_f9e, g_f10s, g_f10e, g_flag, g_mask,
                g_ci, g_bi, g_slen,
                flat_names, name_offs, name_lens, depth_offs, depth_lens, depth_buf, rl_acc, bin_bp,
            )
            if out_pos > 0:
                out_buf.write(memoryview(out_arr)[:out_pos])
            if status == -1:
                out_arr = np.empty(out_arr.shape[0] * 2, dtype=np.uint8)
                cur_start = next_start
                continue
            if status == -2:
                grp_cap *= 2
                g_ls = np.empty(grp_cap, dtype=np.int64)
                g_le = np.empty(grp_cap, dtype=np.int64)
                g_f0e = np.empty(grp_cap, dtype=np.int64)
                g_f9s = np.empty(grp_cap, dtype=np.int64)
                g_f9e = np.empty(grp_cap, dtype=np.int64)
                g_f10s = np.empty(grp_cap, dtype=np.int64)
                g_f10e = np.empty(grp_cap, dtype=np.int64)
                g_flag = np.empty(grp_cap, dtype=np.int64)
                g_mask = np.empty(grp_cap, dtype=np.int64)
                g_ci = np.empty(grp_cap, dtype=np.int64)
                g_bi = np.empty(grp_cap, dtype=np.int64)
                g_slen = np.empty(grp_cap, dtype=np.int64)
                cur_start = next_start
                continue
            break
        carry = data_bytes[next_start:] if next_start < len(data_bytes) else b""

    total = int(counts[0])
    kept = int(counts[1])
    res = {
        "total_pairs": total,
        "kept_pairs": kept,
        "kept_fraction": round(kept / total, 6) if total else 0.0,
        "reasons": {
            "unmapped": int(counts[2]),
            "supplementary": int(counts[3]),
            "clipped": int(counts[4]),
            "discordant": int(counts[5]),
            "indel": int(counts[6]),
            "high_nm": int(counts[7]),
            "low_mapq_clip": int(counts[8]),
        },
    }
    if track_depth and depth_init and chrom_names:
        depth_map = {cn: depth_buf[int(depth_offs[i]):int(depth_offs[i] + depth_lens[i])] for i, cn in enumerate(chrom_names)}
        dmeta = _write_depth_track(depth_out, depth_map, int(rl_acc[0]), int(rl_acc[1]), bin_bp=bin_bp)
        if dmeta:
            res["median_depth"] = dmeta["median_depth"]
    return res


def archive_paths(archive_dir, name):
    base = Path(archive_dir) / f"{name}.wra"
    return {
        "cram": Path(f"{base}.cram"),
        "crai": Path(f"{base}.cram.crai"),
        "json": Path(f"{base}.json"),
        "depth": Path(f"{base}.depth.gz"),
        "manifest": Path(archive_dir) / "manifest.jsonl",
    }


def _gzip_readable(path):
    """True when `path` is a non-empty, fully readable gzip stream (drains to EOF to check CRC32)."""
    try:
        total = 0
        with gzip.open(path, "rb") as fh:
            while chunk := fh.read(65536):
                total += len(chunk)
        return total > 0
    except (OSError, EOFError, ValueError, zlib.error):
        return False


def already_archived(archive_dir, name):
    """True if .wra.cram, .wra.cram.crai, .wra.json (and recorded .wra.depth.gz) exist, match sidecar sizes, and pass quickcheck."""
    paths = archive_paths(archive_dir, name)
    try:
        cram_st = paths["cram"].stat()
        crai_st = paths["crai"].stat()
        if cram_st.st_size <= 0 or crai_st.st_size <= 0 or paths["json"].stat().st_size <= 0:
            return False
        sidecar = json.loads(paths["json"].read_text(encoding="utf-8"))
        exp_cram = int(sidecar.get("cram_bytes") or 0)
        exp_crai = int(sidecar.get("crai_bytes") or 0)
        if exp_cram <= 0 or cram_st.st_size != exp_cram or exp_crai <= 0 or crai_st.st_size != exp_crai:
            return False
        depth_name = sidecar.get("depth_track")
        if depth_name:
            dp = Path(archive_dir) / depth_name
            if not dp.exists() or dp.stat().st_size <= 0 or not _gzip_readable(dp):
                return False
    except (OSError, ValueError, TypeError):
        return False
    if shutil.which("samtools"):
        try:
            res = subprocess.run(
                ["samtools", "quickcheck", str(paths["cram"])],
                capture_output=True, text=True, timeout=60,
            )
            if res.returncode != 0:
                return False
        except subprocess.TimeoutExpired:
            print(
                f"  {name}: warning: samtools quickcheck timed out after 60s on {paths['cram']}; failing closed so raw reads stay safe",
                file=sys.stderr, flush=True,
            )
            return False
        except (OSError, subprocess.SubprocessError):
            return False
    return True


async def already_archived_async(archive_dir, name):
    """Runs `already_archived()` off the asyncio event loop."""
    return await asyncio.to_thread(already_archived, archive_dir, name)


def _copy_atomic(src, dst):
    tmp = dst.parent / f".{dst.name}.{os.getpid()}.tmp"
    try:
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def mm2_index_paths(recipient_prefix):
    """Returns `(mmi_path, done_marker_path)` for the recipient minimap2 short-read index."""
    prefix = Path(recipient_prefix)
    return prefix.parent / f"{prefix.stem}.sr.mmi", prefix.parent / f"{prefix.stem}.sr.mmi.done"


def trim_front_flags(auto_trim):
    """Returns fastp `--trim_front1`/`--trim_front2` flags for a `(m1, m2)` tuple."""
    m1, m2 = (auto_trim or (0, 0))
    m1, m2 = max(0, int(m1)), max(0, int(m2))
    return (["--trim_front1", str(m1)] if m1 > 0 else []) + (["--trim_front2", str(m2)] if m2 > 0 else [])


async def ensure_mm2_index(recipient_prefix, budget, lock):
    """Build or reuse a minimap2 short-read index (.sr.mmi) next to the recipient FASTA."""
    prefix = Path(recipient_prefix)
    mmi, marker = mm2_index_paths(prefix)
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


def probe_5p_clip_from_sam(sam_stream, *, min_clip_bp=6, min_mapped=200, min_frac=0.60, band_bp=2, max_trim_bp=40, cancelled=None):
    """Detect uniform 5' soft-clip prefixes `(m1, m2)` across primary mapped R1/R2 reads.

    Checks the true 5' end of each read (leading clip on `+` strand, trailing clip on `-` strand).
    Returns `(m1, m2)` where each mate gets modal `M >= min_clip_bp` only when `>= min_frac` of its
    primary mapped reads share a 5' clip within `M ± band_bp`; otherwise `0`.
    """
    clips = {1: [], 2: []}
    for line in sam_stream:
        if cancelled is not None and cancelled.is_set():
            break
        if not line or line[0] == "@":
            continue
        cols = line.split("\t", 7)
        if len(cols) < 6:
            continue
        try:
            flag = int(cols[1])
        except ValueError:
            continue
        if flag & 0x904:  # unmapped, secondary, supplementary
            continue
        mate = 2 if (flag & 0x80) and not (flag & 0x40) else 1
        lead, trail, _, _ = parse_cigar_metrics(cols[5])
        clip_5p = trail if (flag & 0x10) else lead
        clips[mate].append(clip_5p)
    result = [0, 0]
    for idx, mate in enumerate((1, 2)):
        vals = clips[mate]
        n = len(vals)
        if n < min_mapped:
            continue
        freq = Counter(c for c in vals if min_clip_bp <= c <= max_trim_bp)
        if not freq:
            continue
        best_m, best_band, best_exact = 0, 0, 0
        for m, exact_cnt in freq.items():
            band_cnt = sum(cnt for k, cnt in freq.items() if abs(k - m) <= band_bp)
            if (band_cnt, exact_cnt, -m) > (best_band, best_exact, -best_m):
                best_m, best_band, best_exact = m, band_cnt, exact_cnt
        if best_m >= min_clip_bp and (best_band / n) >= min_frac:
            result[idx] = best_m
    return result[0], result[1]


async def detect_clip_async(r1, r2, mm2_index, *, threads=4):
    """Cancel-safe async wrapper around `detect_uniform_5p_clip()` that stops minimap2 on task cancellation."""
    ev = threading.Event()
    proc_box = []
    try:
        return await asyncio.to_thread(detect_uniform_5p_clip, r1, r2, mm2_index, threads=threads, cancelled=ev, proc_box=proc_box)
    except BaseException:
        ev.set()
        if proc_box:
            _stop_procs(proc_box)
        raise


def detect_uniform_5p_clip(
    r1, r2, mm2_index, *, max_pairs=20_000, threads=4, min_clip_bp=6, min_mapped=200, min_frac=0.60, band_bp=2,
    cancelled=None, proc_box=None,
):
    """Align up to `max_pairs` head read pairs with `minimap2 -x sr` and detect uniform 5' soft-clips."""
    if cancelled is not None and cancelled.is_set():
        return 0, 0
    p1, p2 = Path(r1), Path(r2)
    if not (p1.is_file() and p2.is_file() and Path(mm2_index).is_file()):
        return 0, 0

    def _open_bin(p):
        return gzip.open(p, "rb") if str(p).endswith(".gz") else open(p, "rb")

    sess = {"start_new_session": True} if os.name != "nt" else {}
    try:
        proc = subprocess.Popen(
            ["minimap2", "-ax", "sr", "--secondary=no", "-N", "1", "-t", str(max(1, int(threads))), str(mm2_index), "-"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            **sess,
        )
    except OSError as error:
        print(f"  warning: detect_uniform_5p_clip could not launch minimap2: {error}", file=sys.stderr, flush=True)
        return 0, 0
    if proc_box is not None:
        proc_box.append(proc)
    if cancelled is not None and cancelled.is_set():
        _stop_procs([proc])
        return 0, 0

    def _feeder():
        try:
            with _open_bin(p1) as f1, _open_bin(p2) as f2:
                buf = bytearray()
                for _ in range(max_pairs):
                    if cancelled is not None and cancelled.is_set():
                        break
                    lines1 = [f1.readline() for _ in range(4)]
                    lines2 = [f2.readline() for _ in range(4)]
                    if not lines1[3] or not lines2[3]:
                        break
                    for ln in lines1:
                        buf.extend(ln)
                    for ln in lines2:
                        buf.extend(ln)
                    if len(buf) >= 262_144:
                        proc.stdin.write(buf)
                        buf.clear()
                if buf and (cancelled is None or not cancelled.is_set()):
                    proc.stdin.write(buf)
        except OSError:
            pass
        finally:
            try:
                proc.stdin.close()
            except OSError:
                pass

    stderr_chunks = []

    def _drain_err():
        try:
            data = proc.stderr.read()
            if data:
                stderr_chunks.append(data[-500:])
        except OSError:
            pass
        finally:
            try:
                proc.stderr.close()
            except OSError:
                pass

    t = threading.Thread(target=_feeder, daemon=True)
    te = threading.Thread(target=_drain_err, daemon=True)
    t.start()
    te.start()
    try:
        import io
        m1, m2 = probe_5p_clip_from_sam(
            io.TextIOWrapper(proc.stdout, encoding="utf-8", errors="replace"),
            min_clip_bp=min_clip_bp,
            min_mapped=min_mapped,
            min_frac=min_frac,
            band_bp=band_bp,
            cancelled=cancelled,
        )
    except OSError:
        m1, m2 = 0, 0
    finally:
        try:
            proc.stdout.close()
        except OSError:
            pass
        t.join(timeout=5)
        te.join(timeout=5)
        if proc.poll() is None:
            _stop_procs([proc])
        try:
            rc = proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            _stop_procs([proc])
            try:
                rc = proc.wait(timeout=2)
            except subprocess.TimeoutExpired:
                rc = -9
    if rc != 0:
        detail = b"".join(stderr_chunks).decode("utf-8", errors="replace").strip()
        print(
            f"  warning: detect_uniform_5p_clip minimap2 exit {rc}" + (f": {detail[:300]}" if detail else ""),
            file=sys.stderr, flush=True,
        )
        return 0, 0
    return m1, m2


def samtools_supports_fused_cram_index():
    """Returns True when installed `samtools sort` supports `-O cram,... --write-index`."""
    global _FUSED_SORT_SUPPORTED
    if _FUSED_SORT_SUPPORTED is not None:
        return _FUSED_SORT_SUPPORTED
    try:
        res = subprocess.run(["samtools", "sort", "--help"], capture_output=True, text=True, timeout=10)
        help_txt = (res.stdout or "") + (res.stderr or "")
        _FUSED_SORT_SUPPORTED = ("--write-index" in help_txt) and ("--output-fmt" in help_txt or "-O" in help_txt)
    except (OSError, subprocess.SubprocessError):
        _FUSED_SORT_SUPPORTED = False
    return _FUSED_SORT_SUPPORTED


def prune_stale_archive_tmp(work_dir, active_names=()):
    """Removes orphan `work_dir/archive_tmp/*` subdirs except any currently active sample."""
    root = Path(work_dir) / "archive_tmp"
    if not root.is_dir():
        return []
    keep = set(active_names or ())
    removed = []
    for child in list(root.iterdir()):
        if child.name in keep:
            continue
        shutil.rmtree(child, ignore_errors=True)
        removed.append(child.name)
    return removed


def build_archive_commands(
    fastp_cmd, mm2_t, mm2_index, stats_path, q_mode, tmp_depth, sam_t, sort_prefix, recipient_prefix, tmp_cram, tmp_crai,
    *, mm2_k="150M", sort_mem="256M", fused=None,
):
    """Builds the archiving command chain; returns `(commands, needs_separate_index)`."""
    if fused is None:
        fused = samtools_supports_fused_cram_index()
    base = [
        fastp_cmd,
        ["minimap2", "-ax", "sr", "--secondary=no", "-N", "1", "-t", mm2_t, "-K", mm2_k, mm2_index, "-"],
        [sys.executable, "-m", "wallaby.archive", "_filter", "--stats", stats_path, "--q-mode", q_mode, "--depth-out", tmp_depth],
    ]
    if fused:
        base.append([
            "samtools", "sort", "-@", sam_t, "-m", sort_mem, "-T", sort_prefix,
            "-O", f"cram,version={CRAM_VERSION},level={CRAM_LEVEL}",
            "--reference", recipient_prefix,
            "--write-index",
            "-o", f"{tmp_cram}##idx##{tmp_crai}",
            "-",
        ])
        return base, False
    base.extend([
        ["samtools", "sort", "-@", sam_t, "-m", sort_mem, "-T", sort_prefix, "-u", "-"],
        [
            "samtools", "view", "-@", sam_t, "-C", "-T", recipient_prefix,
            "--output-fmt-option", f"version={CRAM_VERSION}",
            "--output-fmt-option", f"level={CRAM_LEVEL}",
            "-o", tmp_cram, "-",
        ],
    ])
    return base, True


def _build_collate_filter_commands(
    in_bam, stats_path, q_mode, tmp_depth, sam_t, sort_mem, sort_prefix, recipient_prefix, tmp_cram, tmp_crai,
    *, collate_prefix, fused=None,
):
    """Builds the queryname-collate -> WRA filter -> sorted CRAM 3.1 + index chain for a pre-aligned BAM."""
    if fused is None:
        fused = samtools_supports_fused_cram_index()
    base = [
        ["samtools", "collate", "-@", max(2, sam_t), "-u", "-O", in_bam, collate_prefix],
        ["samtools", "view", "-@", 2, "-h", "-"],
        [sys.executable, "-m", "wallaby.archive", "_filter", "--stats", stats_path, "--q-mode", q_mode, "--depth-out", tmp_depth],
    ]
    if fused:
        base.append([
            "samtools", "sort", "-@", sam_t, "-m", sort_mem, "-T", sort_prefix,
            "-O", f"cram,version={CRAM_VERSION},level={CRAM_LEVEL}",
            "--reference", recipient_prefix,
            "--write-index",
            "-o", f"{tmp_cram}##idx##{tmp_crai}",
            "-",
        ])
        return base, False
    base.extend([
        ["samtools", "sort", "-@", sam_t, "-m", sort_mem, "-T", sort_prefix, "-u", "-"],
        [
            "samtools", "view", "-@", sam_t, "-C", "-T", recipient_prefix,
            "--output-fmt-option", f"version={CRAM_VERSION}",
            "--output-fmt-option", f"level={CRAM_LEVEL}",
            "-o", tmp_cram, "-",
        ],
    ])
    return base, True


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
    auto_trim=None,
    on_progress=None,
    on_stage=None,
    check_existing=True,
):
    """Stream raw reads through fastp -> minimap2 -> WRA filter -> sorted CRAM 3.1 + index."""
    from contextlib import nullcontext
    from . import fetch, parabricks, stream
    from .pipeline import FIRST, NO_TRIM, TRIM, read_quality, told

    archive_dir = Path(archive_dir)
    if check_existing and await already_archived_async(archive_dir, name):
        return None
    archive_dir.mkdir(parents=True, exist_ok=True)
    avail = _free_gb(archive_dir)
    if avail < floor_gb:
        print(
            f"  {name}: skipping archive ({avail:.1f} GB free on {archive_dir}, floor is {floor_gb:.0f} GB)",
            file=sys.stderr,
            flush=True,
        )
        return {"skipped": "low_disk", "free_gb": round(avail, 1), "floor_gb": float(floor_gb)}

    work_dir = Path(work_dir)
    scan_dir = Path(scan_dir)
    tmp = work_dir / "archive_tmp" / name
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)
    stats_path = tmp / "filter_stats.json"
    tmp_cram = tmp / f"{name}.wra.cram"
    tmp_crai = tmp / f"{name}.wra.cram.crai"
    tmp_depth = tmp / f"{name}.wra.depth.gz"
    log_path = tmp / "archive.log"
    slim = TRIM if trim else NO_TRIM

    archive_feed = None
    resolved_trim = (0, 0)
    cur_stage = "human_align"
    best_pct = 0.0

    def emit(pct, note, stage="human_align"):
        nonlocal cur_stage, best_pct
        if stage != cur_stage:
            cur_stage = stage
            best_pct = 0.0
        best_pct = max(best_pct, min(100.0 if stage == "saving" else 99.0, round(float(pct), 1)))
        if on_progress is not None:
            try:
                on_progress(best_pct, note)
            except Exception:
                pass
        if on_stage is not None:
            try:
                on_stage(stage, best_pct, note)
            except Exception:
                pass

    try:
        compact_mem = budget.memory_gb <= 48
        very_low_mem = budget.memory_gb <= 24
        arch_least = min(max(6, settings.threads // 2), settings.threads)
        arch_most = (
            max(arch_least, min(20, settings.threads))
            if very_low_mem
            else max(arch_least, settings.threads - 4 if settings.threads >= 12 else settings.threads)
        )
        arch_mem = budget.memory_gb if budget.memory_gb <= 20 else min(16, budget.memory_gb)
        aligner_used = "minimap2-sr"
        chain_stages = []
        need_index = False
        gpu_done = False

        # Compute raw source byte size for the load-aware GPU switcher
        est_bytes = int(source_bytes or 0)
        if not est_bytes:
            if isinstance(raw_source, fetch.Streamed):
                try:
                    est_bytes = raw_source.sra.stat().st_size
                except OSError:
                    est_bytes = 0
            else:
                est_bytes = sum(Path(p).stat().st_size for p in raw_source if Path(p).is_file())

        gpu_lease = parabricks.try_acquire_gpu(
            "fq2bam", sample=name, work_dir=work_dir, raw_bytes=est_bytes, ref_fa=recipient_prefix,
        )
        if gpu_lease is not None:
            pb_r1 = tmp / "pb_r1.fq.gz"
            pb_r2 = tmp / "pb_r2.fq.gz"
            pb_bam = tmp / "pb_out.bam"
            pb_tmp = tmp / "pb_tmp"
            gpu_feed = None
            gpu_feed_finished = False
            try:
                pb_least = min(4, settings.threads)
                pb_most = max(pb_least, min(8, settings.threads))
                async with budget.reserve("human-align", name, least=pb_least, most=pb_most, memory_gb=min(18, budget.memory_gb)) as granted:
                    sam_t = 4 if granted >= 6 else 2
                    fastp_t = max(2, min(6, granted))
                    if isinstance(raw_source, fetch.Streamed):
                        emit(0.0, "reading SRA index (GPU)", stage="human_align")
                        feed_dir = (tmp / "feed") if compact_mem else stream.slices_folder(work_dir)
                        feed_dir.mkdir(parents=True, exist_ok=True)
                        gpu_feed = await stream.Feed.open(raw_source.sra, feed_dir)
                        emit(0.5, f"decoding first of {len(gpu_feed.ranges)} slices (GPU)", stage="human_align")
                        first_files = await gpu_feed.start(max(2, min(6, granted)))
                        if trim:
                            if auto_trim is not None:
                                resolved_trim = (max(0, int(auto_trim[0])), max(0, int(auto_trim[1])))
                            else:
                                emit(1.0, "probing 5' clip (GPU)")
                                resolved_trim = await detect_clip_async(first_files[0], first_files[1], mm2_index, threads=min(4, granted))
                        trim_front_args = trim_front_flags(resolved_trim)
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
                        stage_fastp = [
                            "fastp", "-i", gpu_feed.mates[0], "-I", gpu_feed.mates[1],
                            "-o", pb_r1, "-O", pb_r2, "-z", "1",
                            "--thread", fastp_t, "--dont_eval_duplication",
                            "--json", "/dev/null", "--html", "/dev/null", *extra, *trim_front_args, *kept_trim,
                        ]
                    else:
                        r1, r2 = raw_source
                        if trim:
                            if auto_trim is not None:
                                resolved_trim = (max(0, int(auto_trim[0])), max(0, int(auto_trim[1])))
                            else:
                                emit(2.0, "probing 5' clip (GPU)", stage="human_align")
                                resolved_trim = await detect_clip_async(r1, r2, mm2_index, threads=min(4, granted))
                        trim_front_args = trim_front_flags(resolved_trim)
                        stage_fastp = [
                            "fastp", "-i", r1, "-I", r2,
                            "-o", pb_r1, "-O", pb_r2, "-z", "1",
                            "--thread", fastp_t, "--dont_eval_duplication",
                            "--json", "/dev/null", "--html", "/dev/null", *trim_front_args, *slim,
                        ]
                    emit(5.0, "staging trimmed reads for GPU", stage="human_align")
                    stage_res = await run_chain([stage_fastp], tmp / "pb_stage.log", f"GPU stage fastp of {name}") or []
                    chain_stages.extend(stage_res)
                    if gpu_feed is not None:
                        await gpu_feed.finish()
                        gpu_feed_finished = True

                    loop = asyncio.get_running_loop()

                    def _pb_prog(pct, note):
                        def _upd():
                            if pct is not None:
                                emit(20.0 + 0.52 * pct, note, stage="human_align")
                            else:
                                emit(max(best_pct, 22.0), note, stage="human_align")
                        loop.call_soon_threadsafe(_upd)

                    emit(20.0, "GPU fq2bam (BWA-MEM)", stage="human_align")
                    await asyncio.to_thread(
                        parabricks.run_fq2bam,
                        gpu_lease,
                        ref_fa=recipient_prefix,
                        r1_fq=pb_r1,
                        r2_fq=pb_r2,
                        out_bam=pb_bam,
                        tmp_dir=pb_tmp,
                        sample=name,
                        threads=min(16, max(4, settings.threads)),
                        mem_gb=22.0,
                        on_progress=_pb_prog,
                    )
                    # Free staging files and GPU lock immediately before CPU collate/CRAM compress
                    pb_r1.unlink(missing_ok=True)
                    pb_r2.unlink(missing_ok=True)
                    shutil.rmtree(pb_tmp, ignore_errors=True)
                    gpu_lease.release()

                    emit(75.0, "filtering & compressing CRAM", stage="human_align")
                    col_cmds, need_index = _build_collate_filter_commands(
                        pb_bam, stats_path, q_mode, tmp_depth,
                        sam_t, "256M", tmp / "sort", recipient_prefix, tmp_cram, tmp_crai,
                        collate_prefix=tmp / "collate",
                    )
                    col_res = await run_chain(col_cmds, log_path, f"human-align filter of {name}") or []
                    chain_stages.extend(col_res)
                    pb_bam.unlink(missing_ok=True)
                    aligner_used = "parabricks-fq2bam"
                    gpu_done = True
            except BaseException as exc:
                if gpu_feed is not None and not gpu_feed_finished:
                    with __import__("contextlib").suppress(Exception):
                        await gpu_feed.abort()
                    gpu_feed_finished = True
                if not isinstance(exc, Exception):
                    raise
                print(
                    f"  {name}: GPU fq2bam failed ({exc}); falling back to CPU minimap2",
                    file=sys.stderr, flush=True,
                )
                for p in (pb_r1, pb_r2, pb_bam, stats_path, tmp_cram, tmp_crai, tmp_depth):
                    p.unlink(missing_ok=True)
                shutil.rmtree(pb_tmp, ignore_errors=True)
                chain_stages = []
                cur_stage = "human_align"
                best_pct = 0.0
            finally:
                gpu_lease.release()
                if gpu_feed is not None:
                    gpu_feed.close()

        if not gpu_done:
            async with budget.reserve(
                "human-align", name, least=arch_least, most=arch_most, memory_gb=arch_mem
            ) as granted:
                fastp_t = 3 if granted >= 12 else 2
                sam_t = 4 if granted >= 16 else 2
                mm2_t = min(14, max(4, granted - 4)) if very_low_mem else max(4, granted - fastp_t - sam_t)
                mm2_k = "150M" if compact_mem else "250M"
                sort_mem = "256M"
                if isinstance(raw_source, fetch.Streamed):
                    emit(0.0, "reading SRA index", stage="human_align")
                    feed_dir = (tmp / "feed") if compact_mem else stream.slices_folder(work_dir)
                    feed_dir.mkdir(parents=True, exist_ok=True)
                    archive_feed = await stream.Feed.open(raw_source.sra, feed_dir)
                feed_finished = False
                arch_ticker = None
                try:
                    if archive_feed is not None:
                        emit(0.5, f"decoding first of {len(archive_feed.ranges)} slices", stage="human_align")
                        max_dec = 4 if granted <= 16 else 6
                        first_files = await archive_feed.start(max(2, min(max_dec, granted // 2)))
                        if trim:
                            if auto_trim is not None:
                                resolved_trim = (max(0, int(auto_trim[0])), max(0, int(auto_trim[1])))
                            else:
                                emit(1.0, "probing 5' clip")
                                resolved_trim = await detect_clip_async(
                                    first_files[0], first_files[1], mm2_index, threads=min(4, mm2_t)
                                )
                        trim_front_args = trim_front_flags(resolved_trim)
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
                            "--json", "/dev/null", "--html", "/dev/null", *extra, *trim_front_args, *kept_trim,
                        ]
                    else:
                        emit(0.0, "starting alignment", stage="human_align")
                        r1, r2 = raw_source
                        if trim:
                            if auto_trim is not None:
                                resolved_trim = (max(0, int(auto_trim[0])), max(0, int(auto_trim[1])))
                            else:
                                emit(5.0, "probing 5' clip", stage="human_align")
                                resolved_trim = await detect_clip_async(
                                    r1, r2, mm2_index, threads=min(4, mm2_t)
                                )
                        trim_front_args = trim_front_flags(resolved_trim)
                        fastp_cmd = [
                            "fastp", "-i", r1, "-I", r2,
                            "--stdout", "--thread", fastp_t, "--dont_eval_duplication",
                            "--json", "/dev/null", "--html", "/dev/null", *trim_front_args, *slim,
                        ]
                        emit(15.0, "aligning & filtering")

                    commands, need_index = build_archive_commands(
                        fastp_cmd, mm2_t, mm2_index, stats_path, q_mode, tmp_depth,
                        sam_t, tmp / "sort", recipient_prefix, tmp_cram, tmp_crai,
                        mm2_k=mm2_k, sort_mem=sort_mem,
                    )
                    if on_progress is not None or on_stage is not None:
                        r1_real = r2_real = ""
                        in_bytes = 0
                        if archive_feed is None:
                            r1_p, r2_p = Path(raw_source[0]), Path(raw_source[1])
                            r1_real, r2_real = os.path.realpath(r1_p), os.path.realpath(r2_p)
                            in_bytes = sum(p.stat().st_size for p in (r1_p, r2_p) if p.is_file())

                        def _fq_pos():
                            best = 0
                            try:
                                for ent in Path("/proc").iterdir():
                                    if not ent.name.isdigit():
                                        continue
                                    try:
                                        if b"fastp" not in (ent / "cmdline").read_bytes():
                                            continue
                                        cur = 0
                                        for fd in (ent / "fd").iterdir():
                                            try:
                                                tgt = os.path.realpath(os.readlink(fd))
                                                if tgt == r1_real or tgt == r2_real:
                                                    for ln in (ent / "fdinfo" / fd.name).read_text(encoding="utf-8", errors="ignore").splitlines():
                                                        if ln.startswith("pos:"):
                                                            cur += int(ln.split()[1])
                                                            break
                                            except (OSError, ValueError, IndexError):
                                                pass
                                        if cur > best:
                                            best = cur
                                    except OSError:
                                        pass
                            except OSError:
                                pass
                            return best

                        async def _arch_tick():
                            while True:
                                if stats_path.exists():
                                    if archive_feed is not None:
                                        emit(best_pct, "sorting & compressing CRAM", stage="human_align")
                                    else:
                                        cram_gb = (tmp_cram.stat().st_size / 1e9) if tmp_cram.exists() else 0.0
                                        note = f"sorting & compressing CRAM ({cram_gb:.1f} GB)" if cram_gb >= 0.1 else "sorting & compressing CRAM"
                                        emit(88.0, note, stage="human_align")
                                elif archive_feed is not None:
                                    consumed, decoded, raw_total = archive_feed.counts()
                                    total = max(1, raw_total)
                                    p = min(99.0, 99.0 * (0.75 * consumed + 0.25 * decoded) / total)
                                    note = (
                                        f"{consumed} of {total} slices aligned to hg38"
                                        if consumed > 0
                                        else f"0 of {total} slices ({decoded} decoded)"
                                    )
                                    emit(p, note, stage="human_align")
                                elif in_bytes > 0:
                                    pos = _fq_pos()
                                    if pos > 0:
                                        frac = min(1.0, pos / in_bytes)
                                        emit(15.0 + 70.0 * frac, f"{pos / 1e9:.1f}/{in_bytes / 1e9:.1f} GB aligned to hg38", stage="human_align")
                                await asyncio.sleep(5)

                        arch_ticker = asyncio.create_task(_arch_tick())
                    chain_stages = await run_chain(commands, log_path, f"human-align of {name}") or []
                    if archive_feed is not None:
                        await archive_feed.finish()
                        feed_finished = True
                except BaseException:
                    if archive_feed is not None and not feed_finished:
                        await archive_feed.abort()
                        feed_finished = True
                    raise
                finally:
                    if arch_ticker is not None:
                        arch_ticker.cancel()
                        try:
                            await arch_ticker
                        except asyncio.CancelledError:
                            pass

        track_ctx = budget.track("save-cram", name, threads=sam_t) if hasattr(budget, "track") else nullcontext()
        async with track_ctx:
            if need_index or not (tmp_crai.exists() and tmp_crai.stat().st_size > 0):
                emit(70.0, "indexing CRAM", stage="saving")
                await run_chain(
                    [["samtools", "index", "-@", sam_t, tmp_cram]],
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
                except (OSError, ValueError, KeyError, TypeError) as error:
                    print(f"warning: could not read quality report {quality_report_path}: {error}", file=sys.stderr)
                    quality = None

            emit(90.0, "writing CRAM & depth to archive", stage="saving")
            paths = archive_paths(archive_dir, name)
            await asyncio.to_thread(_copy_atomic, tmp_cram, paths["cram"])
            await asyncio.to_thread(_copy_atomic, tmp_crai, paths["crai"])
            has_depth = tmp_depth.exists() and tmp_depth.stat().st_size > 0
            if has_depth:
                await asyncio.to_thread(_copy_atomic, tmp_depth, paths["depth"])

            sidecar = {
                "schema": SCHEMA,
                "sample": name,
                "accession": accession or name,
                "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                "reference": Path(recipient_prefix).name,
                "cram_file": paths["cram"].name,
                "crai_file": paths["crai"].name,
                **({"depth_track": paths["depth"].name} if has_depth else {}),
                **({"median_depth": filter_stats.get("median_depth")} if "median_depth" in filter_stats else {}),
                "cram_bytes": cram_bytes,
                "crai_bytes": crai_bytes,
                "source_bytes": src_bytes,
                "compression_ratio": ratio,
                "q_mode": q_mode,
                "aligner": aligner_used,
                "auto_trim_front": [resolved_trim[0], resolved_trim[1]],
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
            write_json(paths["json"], sidecar, indent=2)
            if not await already_archived_async(archive_dir, name):
                for key in ("cram", "crai", "depth", "json"):
                    paths[key].unlink(missing_ok=True)
                raise RuntimeError(f"{name}: archived CRAM failed post-copy integrity check (size, gzip CRC, or samtools quickcheck)")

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
                "aligner": aligner_used,
            }
            profile_rows = [s.summary() for s in chain_stages if hasattr(s, "summary")]
            if profile_rows:
                summary["profile"] = profile_rows
            line = json.dumps({k: v for k, v in summary.items() if k != "profile"}) + "\n"
            with _MANIFEST_LOCK, open(paths["manifest"], "a", encoding="utf-8") as mf:
                if fcntl is not None:
                    fcntl.flock(mf.fileno(), fcntl.LOCK_EX)
                try:
                    mf.write(line)
                    mf.flush()
                finally:
                    if fcntl is not None:
                        fcntl.flock(mf.fileno(), fcntl.LOCK_UN)
            emit(100.0, "saved CRAM", stage="saving")
            return summary
    finally:
        if archive_feed is not None:
            archive_feed.close()
        shutil.rmtree(tmp, ignore_errors=True)


def _cmd_filter(args):
    stats = filter_sam_binary(sys.stdin.buffer, sys.stdout.buffer, q_mode=args.q_mode, depth_out=args.depth_out or None)
    if args.stats:
        write_json(Path(args.stats), stats, indent=2)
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
    flt.add_argument("--depth-out", default="", help="optional path to write 1-kb uint16 coverage track (.wra.depth.gz)")
    flt.set_defaults(handler=_cmd_filter)

    insp = sub.add_parser("inspect", help="inspect an archive directory or .wra.cram sidecar")
    insp.add_argument("target")
    insp.set_defaults(handler=_cmd_inspect)

    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
