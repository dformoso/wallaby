"""Long-read sibling engine for PacBio HiFi and Oxford Nanopore (ONT R10.4.1) WGS.

Provides:
  * Align command builders (`minimap2 -ax map-hifi`; ONT piped via `samtools fastq -T MM,ML,Mm,Ml,dx | minimap2 -ax map-ont -Y -y`)
  * Strict mammalian 5mC CpG parser for `MM`/`ML` (`Mm`/`Ml`) tags that handles reverse-strand reads
    and explicitly discards bacterial 6mA (`A+a`) and 4mC (`C+21839`) modifications
  * Single-read uninterrupted `host-insert-host` calling with CpG-island masking and duplex (`dx:i:1`) tracking
  * Locked compact JSON sidecar (`transfer.meth` + `locus.long_reads`, <=10 reads/locus, <=32-char `cpg_bins`)
  * ROI-only BAM slicer so `D:\\wallaby_archive` keeps MBs instead of 30-100 GB per long-read run
  * Optional matched-sample cis Hi-C confirmation hook (skips low-VAF somatic inserts; trans-only never confirms)
"""
import json
import os
import re
import shutil
import signal
import statistics
import subprocess
import sys
import threading
import time
import uuid
from collections import defaultdict, deque
from pathlib import Path

_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MM_HEAD_RE = re.compile(r"^([ACGTUN])([+-])([a-zA-Z]+|\d+)([.?]?)$")
_MM2_MAPPED_RE = re.compile(r"mapped\s+(\d+)\s+sequences")
_SRA_SPOTS_RE = re.compile(r'spot_count="(\d+)"')
SPAN_INSERT_SIZES = (1000, 2000, 3000, 4000, 5000)


def _fmt_reads(n):
    n = int(n or 0)
    if n >= 1_000_000:
        return f"{n / 1e6:.2f}M"
    if n >= 1_000:
        return f"{n / 1e3:.1f}k"
    return str(n)


def _sra_spot_count(path):
    try:
        r = subprocess.run(["sra-stat", "--xml", "--quick", str(path)], capture_output=True, text=True, timeout=15)
        if r.returncode == 0:
            m = _SRA_SPOTS_RE.search(r.stdout or "")
            if m:
                return int(m.group(1))
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return 0


def _proc_fd_pos(pid, target_real):
    fd_dir = Path(f"/proc/{pid}/fd")
    try:
        for fd in fd_dir.iterdir():
            try:
                if os.path.realpath(os.readlink(fd)) == target_real:
                    for line in Path(f"/proc/{pid}/fdinfo/{fd.name}").read_text(encoding="utf-8", errors="ignore").splitlines():
                        if line.startswith("pos:"):
                            return int(line.split()[1])
            except (OSError, ValueError, IndexError):
                pass
    except OSError:
        pass
    return 0


def _proc_read_bytes(pid):
    try:
        for line in Path(f"/proc/{pid}/io").read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("read_bytes:"):
                return int(line.split()[1])
    except (OSError, ValueError, IndexError):
        pass
    return 0


def _proc_tree_read_bytes(root_pid):
    total = _proc_read_bytes(root_pid)
    root_s = str(root_pid)
    try:
        for entry in Path("/proc").iterdir():
            if not entry.name.isdigit() or entry.name == root_s:
                continue
            try:
                stat = (entry / "stat").read_text(encoding="utf-8", errors="ignore")
                rparen = stat.rfind(")")
                if rparen > 0 and stat[rparen + 2:].split()[1] == root_s:
                    total += _proc_read_bytes(entry.name)
            except (OSError, IndexError):
                pass
    except OSError:
        pass
    return total


def read_span_factor(read_len, insert_sizes=SPAN_INSERT_SIZES, flank_bp=500):
    """Fraction of a read of length `read_len` that can span a full-length insertion
    with at least `flank_bp` mapped host flank on each side (averaged over `insert_sizes`).

    Formula per insert size `L_ins`: `max(0, L_read - L_ins - 2 * flank_bp) / L_read`.
    """
    if read_len <= 0 or not insert_sizes:
        return 0.0
    need_flanks = 2 * max(0, int(flank_bp))
    return sum(max(0, read_len - int(ins) - need_flanks) for ins in insert_sizes) / (len(insert_sizes) * read_len)


def compute_n_eff_lr(total_span_bp, platform="hifi", genome_bp=3.1e9, mappable_frac=0.85, recall_frac=0.90):
    """Conservative diploid cell-genomes inspected by single-molecule spanning long reads.

    Applies read-length insert-spanning geometry via `total_span_bp` (`sum(L_read * read_span_factor)`).
    ONT returns strictly `0.0` until duplex BAMs or calibrated simplex calling exist.
    """
    if str(platform or "").strip().lower() != "hifi" or total_span_bp <= 0.0:
        return 0.0
    return round(0.5 * (float(total_span_bp) / float(genome_bp)) * mappable_frac * recall_frac, 3)


def _load_mei_truth_bed(bed_path):
    """Loads known polymorphic/reference MEI truth intervals as `{chrom: [(start_1, end_1), ...]}`."""
    out = defaultdict(list)
    if not bed_path:
        return out
    path = Path(bed_path)
    if not path.exists():
        return out
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) >= 3:
                try:
                    out[cols[0]].append((int(cols[1]) + 1, int(cols[2])))
                except ValueError:
                    pass
    for chrom in out:
        out[chrom].sort()
    return out


def _compute_mei_recall(calls, truth_sites, tol=500):
    """Computes fraction of MEI truth-set intervals matched within `±tol` bp by called insertions."""
    total = sum(len(v) for v in truth_sites.values())
    if total <= 0:
        return None
    by_chr = defaultdict(list)
    for c in calls:
        by_chr[c["chr"]].append(int(c["pos"]))
    matched = 0
    for chrom, ivs in truth_sites.items():
        positions = by_chr.get(chrom)
        if not positions:
            continue
        for s1, e1 in ivs:
            if any((s1 - tol) <= p <= (e1 + tol) for p in positions):
                matched += 1
    return round(matched / total, 4)


def _approx_seq_match(a, b):
    """Exact match for short TSDs (<=7 bp), allowing at most 1 mismatch for >=8 bp TSDs."""
    if not a or len(a) != len(b):
        return False
    a_u, b_u = a.upper(), b.upper()
    if any(ch not in "ACGT" for ch in a_u) or any(ch not in "ACGT" for ch in b_u):
        return False
    mm = sum(1 for x, y in zip(a_u, b_u) if x != y)
    return mm == 0 if len(a_u) < 8 else mm <= 1


def _infer_cigar_tsd(ins_seq, left_tail, right_head, hit):
    """Recovers a duplicated TSD copy sitting at the edge of a CIGAR `I` insert outside the donor hit."""
    if not ins_seq or not hit:
        return 0, None
    qlen = int(hit.get("qlen") or len(ins_seq))
    qs = hit.get("qstart")
    qe = hit.get("qend")
    if qs is None or qe is None or qlen <= 0:
        return 0, None
    qlo, qhi = min(int(qs), int(qe)), max(int(qs), int(qe))
    lead_un = max(0, qlo - 1)
    trail_un = max(0, qlen - qhi)
    if 1 <= trail_un <= 25 and lead_un <= 2 and len(left_tail) >= trail_un:
        if _approx_seq_match(ins_seq[-trail_un:], left_tail[-trail_un:]):
            return trail_un, "R"
    if 1 <= lead_un <= 25 and trail_un <= 2 and len(right_head) >= lead_un:
        if _approx_seq_match(ins_seq[:lead_un], right_head[:lead_un]):
            return lead_un, "L"
    return 0, None


def _revcomp(seq):
    return seq.translate(_TRANS)[::-1]


def cached_minimap2_index(recipient_ref, platform="ont"):
    """Path for the platform-specific minimap2 `.mmi` index beside `recipient_ref`."""
    ref_p = Path(recipient_ref)
    if ref_p.suffix == ".mmi":
        return ref_p
    tag = "hifi" if platform == "hifi" else "ont"
    return ref_p.with_suffix(f".{tag}.mmi")


def ensure_minimap2_index(recipient_ref, platform="ont", threads=8, min_ref_bytes=10_000_000):
    """Returns cached `.ont.mmi`/`.hifi.mmi`, building it atomically once for large FASTA references."""
    ref_p = Path(recipient_ref)
    mmi = cached_minimap2_index(ref_p, platform=platform)
    if mmi.is_file() and mmi.stat().st_size > 0:
        return str(mmi)
    if ref_p.suffix == ".mmi" or not ref_p.is_file():
        return str(recipient_ref)
    tmp_mmi = None
    try:
        if ref_p.stat().st_size < min_ref_bytes:
            return str(recipient_ref)
        preset = "map-hifi" if platform == "hifi" else "map-ont"
        tmp_mmi = mmi.with_suffix(f".mmi.tmp.{uuid.uuid4().hex[:8]}")
        subprocess.run(
            ["minimap2", "-x", preset, "-t", str(max(1, int(threads))), "-d", str(tmp_mmi), str(ref_p)],
            check=True,
        )
        os.replace(tmp_mmi, mmi)
        return str(mmi)
    except (OSError, subprocess.SubprocessError):
        if tmp_mmi is not None:
            tmp_mmi.unlink(missing_ok=True)
        return str(recipient_ref)


def build_align_cmd(input_path, recipient_ref, platform="ont", threads=8):
    """Returns `(fastq_cmd_or_None, minimap2_cmd)`.

    Uses `-y` ONLY for BAM/CRAM inputs (`samtools fastq -T`, which emits valid SAM aux tags
    in FASTQ comments) and `-Y` so supplementary alignments are soft-clipped rather than hard-clipped.
    SRA inputs use clean `--defline-seq`/`--defline-qual` without `-y` to avoid non-SAM header comments.
    """
    inp = str(input_path)
    is_bam = inp.lower().endswith((".bam", ".ubam", ".cram", ".sam"))
    is_sra = inp.lower().endswith(".sra")
    preset = "map-hifi" if platform == "hifi" else "map-ont"
    tags = "MM,ML,Mm,Ml,dx" if platform == "ont" else "MM,ML,Mm,Ml"
    mmi = cached_minimap2_index(recipient_ref, platform=platform)
    target = str(mmi) if (mmi.is_file() and mmi.stat().st_size > 0) else str(recipient_ref)
    if is_bam:
        fq_cmd = ["samtools", "fastq", "-T", tags, inp]
        mm_cmd = ["minimap2", "-ax", preset, "-Y", "-y", "--secondary=no", "-M", "0.8", "-t", str(threads), target, "-"]
        return fq_cmd, mm_cmd
    if is_sra:
        fq_cmd = ["fastq-dump", "--stdout", "--skip-technical", "--defline-seq", "@$ac.$si/$ri", "--defline-qual", "+", inp]
        mm_cmd = ["minimap2", "-ax", preset, "-Y", "--secondary=no", "-M", "0.8", "-t", str(threads), target, "-"]
        return fq_cmd, mm_cmd
    mm_cmd = ["minimap2", "-ax", preset, "-Y", "--secondary=no", "-M", "0.8", "-t", str(threads), target, inp]
    return None, mm_cmd


def _terminate_procs(procs):
    """Terminates (then kills if still alive after 2s) spawned alignment subprocesses/groups."""
    for p in procs:
        if p is None or p.poll() is not None:
            continue
        try:
            if os.name != "nt":
                os.killpg(p.pid, signal.SIGTERM)
            else:
                p.terminate()
        except OSError:
            pass
    deadline = time.monotonic() + 2.0
    for p in procs:
        if p is None or p.poll() is not None:
            continue
        rem = max(0.05, deadline - time.monotonic())
        try:
            p.wait(timeout=rem)
        except subprocess.TimeoutExpired:
            try:
                if os.name != "nt":
                    os.killpg(p.pid, signal.SIGKILL)
                else:
                    p.kill()
            except OSError:
                pass
            try:
                p.wait(timeout=1.0)
            except subprocess.TimeoutExpired:
                pass


def _stage_fastq_for_parabricks(input_path, stage_path, platform="ont", threads=8, cancelled=None):
    """Converts `.sra` or BAM/CRAM inputs to a bgzipped FASTQ file under `/work` for Parabricks.

    Returns `(staged_path, created_bool, copy_comment_bool)`. Existing `.fq`/`.fastq`/`.gz` files
    are passed through directly without copying.
    """
    inp = str(input_path)
    low = inp.lower()
    is_bam = low.endswith((".bam", ".ubam", ".cram", ".sam"))
    is_sra = low.endswith(".sra")
    if not is_bam and not is_sra:
        return Path(input_path), False, False
    stage_p = Path(stage_path)
    stage_p.parent.mkdir(parents=True, exist_ok=True)
    stage_p.unlink(missing_ok=True)
    tags = "MM,ML,Mm,Ml,dx" if platform == "ont" else "MM,ML,Mm,Ml"
    if is_bam:
        fq_cmd = ["samtools", "fastq", "-@", str(max(1, min(8, int(threads)))), "-T", tags, inp]
        copy_comment = True
    else:
        fq_cmd = ["fastq-dump", "--stdout", "--skip-technical", "--defline-seq", "@$ac.$si/$ri", "--defline-qual", "+", inp]
        copy_comment = False
    zip_cmd = ["bgzip", "-@", str(max(1, min(8, int(threads)))), "-l", "1", "-c"]
    sess = {"start_new_session": True} if os.name != "nt" else {}
    with open(stage_p, "wb") as out_fh:
        p1 = subprocess.Popen(fq_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, **sess)
        p2 = subprocess.Popen(zip_cmd, stdin=p1.stdout, stdout=out_fh, stderr=subprocess.PIPE, **sess)
        p1.stdout.close()
        try:
            while p1.poll() is None or p2.poll() is None:
                if cancelled is not None and cancelled.is_set():
                    _terminate_procs([p1, p2])
                    stage_p.unlink(missing_ok=True)
                    raise InterruptedError("Parabricks FASTQ staging cancelled")
                time.sleep(0.2)
            rc1 = p1.wait()
            rc2 = p2.wait()
            if rc1 or rc2:
                err1 = (p1.stderr.read() if p1.stderr else b"").decode("utf-8", errors="replace")[-300:]
                err2 = (p2.stderr.read() if p2.stderr else b"").decode("utf-8", errors="replace")[-300:]
                stage_p.unlink(missing_ok=True)
                raise RuntimeError(f"FASTQ staging failed (codes {rc1}, {rc2}): {err1} {err2}".strip())
        except BaseException:
            _terminate_procs([p1, p2])
            raise
        finally:
            for st in (p1.stderr, p2.stderr):
                if st is not None:
                    st.close()
    if not stage_p.exists() or stage_p.stat().st_size <= 0:
        raise RuntimeError(f"FASTQ staging produced empty file: {stage_p}")
    return stage_p, True, copy_comment


def align_long_reads(
    input_path,
    recipient_ref,
    out_bam,
    platform="ont",
    threads=8,
    sort_mem="256M",
    on_progress=None,
    cancelled=None,
    *,
    sample=None,
    raw_bytes=0,
    work_dir=None,
):
    """Aligns HiFi or ONT reads to `recipient_ref` while preserving `MM`/`ML`/`dx`, coordinate-sorted & indexed.

    For large ONT runs (and HiFi only when overflow is explicitly enabled), tries an exclusive
    GPU Parabricks `minimap2` sibling container first and falls back cleanly to CPU `minimap2`.
    """
    if cancelled is not None and cancelled.is_set():
        raise InterruptedError("Long-read alignment cancelled")
    out_bam = str(out_bam)
    out_p = Path(out_bam)
    inp_p = Path(input_path)
    is_sra = str(input_path).lower().endswith(".sra")
    total_spots = _sra_spot_count(inp_p) if (is_sra and on_progress is not None) else 0
    best_pct = 0.0

    def emit(pct, note):
        nonlocal best_pct
        best_pct = max(best_pct, min(100.0, round(float(pct), 1)))
        if on_progress is not None:
            try:
                on_progress(best_pct, note)
            except Exception:
                pass

    plat = str(platform or "").strip().lower()
    if plat in ("ont", "hifi"):
        from . import parabricks

        task = "minimap2-ont" if plat == "ont" else "minimap2-hifi"
        eff_work = Path(work_dir) if work_dir else out_p.resolve().parent
        eff_bytes = int(raw_bytes or 0) or (inp_p.stat().st_size if inp_p.exists() else 0)
        eff_sample = sample or out_p.parent.name or "sample"
        gpu_lease = parabricks.try_acquire_gpu(
            task, sample=eff_sample, work_dir=eff_work, raw_bytes=eff_bytes, ref_fa=recipient_ref,
        )
        if gpu_lease is not None:
            pb_stage = out_p.parent / "pb_in.fq.gz"
            pb_tmp = out_p.parent / "pb_tmp"
            created_stage = False
            try:
                target_ref = ensure_minimap2_index(recipient_ref, platform=plat, threads=threads)
                emit(0.0, f"staging FASTQ for GPU ({plat})")
                staged_fq, created_stage, copy_comment = _stage_fastq_for_parabricks(
                    input_path, pb_stage, platform=plat, threads=min(8, threads), cancelled=cancelled,
                )

                def _pb_prog(pct, note):
                    if pct is not None:
                        emit(10.0 + 0.85 * pct, note)
                    else:
                        emit(best_pct, note)

                emit(10.0, f"GPU minimap2 ({plat})")
                parabricks.run_minimap2(
                    gpu_lease,
                    ref_fa=recipient_ref,
                    index_path=target_ref,
                    in_fq=staged_fq,
                    out_bam=out_p,
                    tmp_dir=pb_tmp,
                    platform=plat,
                    sample=eff_sample,
                    copy_comment=copy_comment,
                    threads=min(16, max(4, int(threads))),
                    mem_gb=24.0,
                    total_reads=total_spots,
                    on_progress=_pb_prog,
                    cancelled=cancelled,
                )
                emit(97.0, "indexing BAM")
                if not Path(f"{out_bam}.bai").exists():
                    subprocess.run(["samtools", "index", "-@", str(max(1, min(4, int(threads)))), out_bam], check=True)
                emit(100.0, "alignment complete (GPU)")
                return out_p
            except InterruptedError:
                raise
            except Exception as err:
                print(
                    f"  {eff_sample}: GPU Parabricks minimap2 ({plat}) failed ({err}); falling back to CPU minimap2",
                    file=sys.stderr, flush=True,
                )
                out_p.unlink(missing_ok=True)
                Path(f"{out_bam}.bai").unlink(missing_ok=True)
            finally:
                gpu_lease.release()
                if created_stage:
                    pb_stage.unlink(missing_ok=True)
                shutil.rmtree(pb_tmp, ignore_errors=True)

    target_ref = ensure_minimap2_index(recipient_ref, platform=platform, threads=threads)
    fq_cmd, mm_cmd = build_align_cmd(input_path, target_ref, platform=platform, threads=threads)
    sort_cmd = ["samtools", "sort", "-@", str(max(1, min(4, threads))), "-m", str(sort_mem), "-T", f"{out_bam}.tmp", "-o", out_bam, "-"]

    emit(0.0, f"minimap2 ({platform})")
    inp_size = inp_p.stat().st_size if (on_progress is not None and inp_p.exists()) else 0
    inp_real = os.path.realpath(inp_p) if on_progress is not None else ""

    sess = {"start_new_session": True} if os.name != "nt" else {}
    p1 = subprocess.Popen(fq_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", **sess) if fq_cmd is not None else None
    p2 = subprocess.Popen(mm_cmd, stdin=p1.stdout if p1 is not None else None, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", **sess)
    if p1 is not None:
        p1.stdout.close()
    p3 = subprocess.Popen(sort_cmd, stdin=p2.stdout, stderr=subprocess.PIPE, text=True, errors="replace", **sess)
    p2.stdout.close()

    stop_ev = threading.Event()
    aligned_reads = 0
    err_tails = {"fq": deque(maxlen=10), "mm2": deque(maxlen=10), "sort": deque(maxlen=10)}
    threads_bg = []

    def _drain_stderr(stream, key, count_mapped=False):
        nonlocal aligned_reads
        if stream is None:
            return
        try:
            for line in stream:
                s = line.strip()
                if s:
                    err_tails[key].append(s)
                if count_mapped and on_progress is not None:
                    m = _MM2_MAPPED_RE.search(line)
                    if m:
                        aligned_reads += int(m.group(1))
        except (OSError, ValueError):
            pass

    for proc_obj, key, count_m in ((p1, "fq", False), (p2, "mm2", True), (p3, "sort", False)):
        if proc_obj is not None and getattr(proc_obj, "stderr", None) is not None:
            th = threading.Thread(target=_drain_stderr, args=(proc_obj.stderr, key, count_m), daemon=True)
            th.start()
            threads_bg.append(th)

    if on_progress is not None:
        def _watch():
            tmp_total = None
            while not stop_ev.wait(2.0):
                if p2.poll() is None:
                    if total_spots > 0 and aligned_reads > 0:
                        frac = min(1.0, aligned_reads / total_spots)
                        emit(85.0 * frac, f"{_fmt_reads(aligned_reads)} / {_fmt_reads(total_spots)} reads ({platform})")
                    elif inp_size > 0:
                        pos = _proc_fd_pos(p1.pid if p1 is not None else p2.pid, inp_real)
                        if pos <= 0 and p1 is not None:
                            pos = _proc_tree_read_bytes(p1.pid)
                        if pos > 0:
                            frac = min(1.0, pos / inp_size)
                            reads_sfx = f" · {_fmt_reads(aligned_reads)} reads" if aligned_reads else ""
                            emit(85.0 * frac, f"{pos / 1e9:.1f}/{inp_size / 1e9:.1f} GB{reads_sfx} ({platform})")
                elif p3.poll() is None:
                    if tmp_total is None:
                        tmp_total = sum(f.stat().st_size for f in out_p.parent.glob(f"{out_p.name}.tmp*.bam") if f.is_file())
                    out_sz = out_p.stat().st_size if out_p.exists() else 0
                    if tmp_total > 0:
                        frac = min(1.0, out_sz / tmp_total)
                        emit(85.0 + 11.0 * frac, f"merging sorted BAM ({out_sz / 1e9:.1f}/{tmp_total / 1e9:.1f} GB)")
                    else:
                        emit(88.0, "merging sorted BAM")
                else:
                    break

        th = threading.Thread(target=_watch, daemon=True)
        th.start()
        threads_bg.append(th)

    procs = [p for p in (p1, p2, p3) if p is not None]
    try:
        while any(p.poll() is None for p in procs):
            if cancelled is not None and cancelled.is_set():
                _terminate_procs(procs)
                raise InterruptedError("Long-read alignment cancelled")
            time.sleep(0.2)
        rc3 = p3.wait()
        rc2 = p2.wait()
        rc1 = p1.wait() if p1 is not None else 0
    except BaseException:
        _terminate_procs(procs)
        raise
    finally:
        stop_ev.set()
        for th in threads_bg:
            th.join(timeout=5.0)
        for proc_obj in procs:
            st = getattr(proc_obj, "stderr", None)
            if st is not None:
                st.close()

    if cancelled is not None and cancelled.is_set():
        raise InterruptedError("Long-read alignment cancelled")
    if rc1 or rc2 or rc3:
        parts = [f"{k}: {' | '.join(list(err_tails[k])[-3:])}" for k in ("fq", "mm2", "sort") if err_tails[k]]
        tail_msg = f": {'; '.join(parts)}" if parts else ""
        codes = f"({rc1}, {rc2}, {rc3})" if p1 is not None else f"({rc2}, {rc3})"
        raise RuntimeError(f"Long-read alignment pipeline failed (codes {codes}){tail_msg}")
    emit(97.0, "indexing BAM")
    subprocess.run(["samtools", "index", out_bam], check=True)
    emit(100.0, "alignment complete")
    return out_p


def extract_5mc_cpg_positions(seq, mm_tag, ml_tag, is_reverse=False, prob_threshold=0.5):
    """Extracts mammalian 5mC CpG calls from SAM `MM`/`ML` tags in aligned-read coordinates.

    Returns list of `(aligned_pos, prob_0_to_1)`.
    Explicitly discards bacterial 6mA (`A+a`), 4mC (`C+21839`), 5hmC (`C+h`), and non-CpG 5mC.
    When `is_reverse=True`, decodes `MM` offsets along the original 5'->3' read (`_revcomp(seq)`)
    and maps each qualifying CpG position back onto the aligned `seq` coordinate.
    """
    if not seq or not mm_tag or ml_tag is None:
        return []
    probs = list(ml_tag)
    orig = _revcomp(seq.upper()) if is_reverse else seq.upper()
    n = len(orig)
    if n == 0:
        return []

    ml_idx = 0
    hits = []
    for entry in mm_tag.strip().split(";"):
        if not entry:
            continue
        parts = entry.split(",")
        header = parts[0]
        m = _MM_HEAD_RE.match(header)
        if not m:
            continue
        base, strand, code, _mode = m.groups()
        deltas = [int(x) for x in parts[1:] if x != ""]
        stride = 1 if (not code or code.isdigit()) else len(code)
        raw_block = probs[ml_idx:ml_idx + len(deltas) * stride]
        ml_idx += len(deltas) * stride

        # Keep strictly mammalian 5mC (`m`): C+m (fwd CpG C) or G-m (rev CpG G), incl. concatenated multi-mod codes (e.g. C+hm)
        has_m = code == "m" or (not code.isdigit() and "m" in code)
        is_c_plus_m = base == "C" and strand == "+" and has_m
        is_g_minus_m = base == "G" and strand == "-" and has_m
        if not (is_c_plus_m or is_g_minus_m):
            continue
        m_off = 0 if code == "m" else code.index("m")
        block_probs = raw_block[m_off::stride]

        # Precompute positions of target canonical base in original 5'->3' read orientation
        positions = [i for i, ch in enumerate(orig) if ch == base]
        cursor = -1
        for delta, raw_p in zip(deltas, block_probs):
            cursor += delta + 1
            if cursor >= len(positions):
                break
            orig_pos = positions[cursor]
            # Strict CpG dinucleotide context in original 5'->3' read
            if is_c_plus_m:
                if orig_pos + 1 >= n or orig[orig_pos + 1] != "G":
                    continue
            else:
                if orig_pos <= 0 or orig[orig_pos - 1] != "C":
                    continue
            prob = max(0.0, min(1.0, raw_p / 255.0))
            if prob_threshold is not None and prob < prob_threshold:
                continue
            aligned_pos = (n - 1 - orig_pos) if is_reverse else orig_pos
            hits.append((aligned_pos, prob))
    hits.sort(key=lambda pair: pair[0])
    return hits


def is_cpg_island(seq):
    """Gardiner-Garden & Frommer heuristic: GC >= 50%, Obs/Exp CpG >= 0.60, length >= 200 bp."""
    s = (seq or "").upper()
    n = sum(1 for ch in s if ch in "ACGT")
    if n < 200:
        return False
    c_cnt = s.count("C")
    g_cnt = s.count("G")
    cg_cnt = sum(1 for i in range(len(s) - 1) if s[i:i + 2] == "CG")
    gc = (c_cnt + g_cnt) / n
    obs_exp = (cg_cnt * n) / max(1, c_cnt * g_cnt)
    return gc >= 0.50 and obs_exp >= 0.60


def load_cpg_islands(bed_path):
    """Loads CpG island intervals from a BED file as `{chrom: [(start_0, end_0), ...]}`."""
    out = defaultdict(list)
    path = Path(bed_path)
    if not path.exists():
        return out
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) >= 3:
                try:
                    out[cols[0]].append((int(cols[1]), int(cols[2])))
                except ValueError:
                    pass
    for chrom in out:
        out[chrom].sort()
    return out


def _overlaps_cgi(chrom, start, end, cpg_islands):
    if not cpg_islands:
        return False
    for s, e in cpg_islands.get(chrom, ()):
        if s <= end and e >= start:
            return True
    return False


def encode_cpg_bins(cpg_hits, read_len, n_bins=32):
    """Encodes per-base 5mC CpG probabilities into a <=32-char decile string (`0`-`9`, `.` = no CpG)."""
    if read_len <= 0 or n_bins <= 0:
        return ""
    width = min(32, n_bins)
    bins = [[] for _ in range(width)]
    for pos, prob in cpg_hits:
        idx = min(width - 1, max(0, int((pos / max(1, read_len)) * width)))
        bins[idx].append(prob)
    chars = []
    for bucket in bins:
        if not bucket:
            chars.append(".")
        else:
            mean_p = sum(bucket) / len(bucket)
            chars.append(str(min(9, max(0, int(mean_p * 10)))))
    return "".join(chars)


def _mean_phred(rec):
    quals = rec.query_qualities
    if quals is None or len(quals) == 0:
        return None
    return sum(quals) / len(quals)


def _extract_tags(rec):
    mm = None
    ml = None
    for k in ("MM", "Mm"):
        if rec.has_tag(k):
            mm = rec.get_tag(k)
            break
    for k in ("ML", "Ml"):
        if rec.has_tag(k):
            ml = rec.get_tag(k)
            break
    dx = int(rec.get_tag("dx")) if rec.has_tag("dx") else 0
    return mm, ml, 1 if dx == 1 else 0


def score_hic_cis_support(cis_contacts, trans_contacts, expected_cis_bg=0.5, vaf=None, min_cis=3, min_ratio=3.0, min_vaf=0.15):
    """Scores matched-sample cis Hi-C support for an integration.

    Skips low-VAF somatic inserts (`vaf < min_vaf`). Trans-only contacts (`cis_contacts == 0`)
    never confirm an insertion.
    """
    cis = max(0, int(cis_contacts))
    trans = max(0, int(trans_contacts))
    if vaf is not None and vaf < min_vaf:
        return {"cis_confirmed": False, "skipped_low_vaf": True, "cis_contacts": cis, "trans_contacts": trans, "ratio": 0.0}
    denom = max(float(expected_cis_bg), 0.1)
    ratio = round(cis / denom, 2)
    confirmed = bool(cis >= min_cis and ratio >= min_ratio and cis > trans)
    return {
        "cis_confirmed": confirmed,
        "skipped_low_vaf": False,
        "cis_contacts": cis,
        "trans_contacts": trans,
        "ratio": ratio,
    }


def _parse_sa_cigar_stats(cigar):
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar or "")]
    if not ops:
        return 0, 0, 0, 0
    lead = ops[0][1] in ("S", "H") and ops[0][0] or 0
    trail = ops[-1][1] in ("S", "H") and ops[-1][0] or 0
    ref_len = sum(n for n, op in ops if op in ("M", "D", "N", "=", "X"))
    q_aln = sum(n for n, op in ops if op in ("M", "I", "=", "X"))
    return lead, trail, ref_len, q_aln


def _is_lr_low_complexity(seq):
    """Low-complexity check via `denovo._is_low_complexity`, sampling head/mid/tail for sequences >1 kb."""
    from . import denovo
    if not seq:
        return False
    n = len(seq)
    if n <= 1000:
        return denovo._is_low_complexity(seq)
    mid = max(0, (n - 400) // 2)
    windows = (seq[:400], seq[mid:mid + 400], seq[-400:])
    return sum(1 for w in windows if denovo._is_low_complexity(w)) >= 2


def _parse_sa_segments(rec):
    """Parses primary + `SA` tag segments in forward-read query coords: `(q0, q1, chrom, r0, r1, strand, mapq)`."""
    if not rec.has_tag("SA"):
        return []
    strand_p = "-" if rec.is_reverse else "+"
    lead_p, trail_p, _, q_aln_p = _parse_sa_cigar_stats(rec.cigarstring)
    pq0 = trail_p if rec.is_reverse else lead_p
    segs = [(pq0, pq0 + q_aln_p, rec.reference_name, rec.reference_start, rec.reference_end or rec.reference_start, strand_p, rec.mapping_quality)]
    for part in str(rec.get_tag("SA")).split(";"):
        if not part:
            continue
        cols = part.split(",")
        if len(cols) < 5:
            continue
        chrom, pos_s, st, cig, mq_s = cols[0], cols[1], cols[2], cols[3], cols[4]
        try:
            r0 = int(pos_s) - 1
            mq = int(mq_s)
        except ValueError:
            continue
        l_c, t_c, r_len, q_aln = _parse_sa_cigar_stats(cig)
        q0 = t_c if st == "-" else l_c
        segs.append((q0, q0 + q_aln, chrom, r0, r0 + r_len, st, mq))
    if len(segs) < 2:
        return []
    segs.sort(key=lambda s: s[0])
    return segs


def _find_sa_events(
    rec,
    min_insert_bp,
    min_flank_bp=200,
    min_mapq=20,
    *,
    mode="both",
    max_bridge=3,
    collinear_min_flank=None,
    collinear_min_mapq=None,
):
    """Unified SA event detector yielding collinear `sa_split` and/or non-collinear `sa_complex` tuples.

    Tracks collinear and complex completion independently per anchor segment `a` so an intervening
    low-MAPQ, short-flank, or opposite-mode hit never masks a valid downstream event.
    """
    col_fl = min_flank_bp if collinear_min_flank is None else collinear_min_flank
    col_mq = min_mapq if collinear_min_mapq is None else collinear_min_mapq
    q_len = len(rec.query_sequence or "")
    if q_len < 2 * min_flank_bp + min_insert_bp:
        return []
    segs = _parse_sa_segments(rec)
    if not segs:
        return []
    want_col = mode in ("both", "collinear")
    want_cmp = mode in ("both", "complex")
    events = []
    for i in range(len(segs) - 1):
        a = segs[i]
        if (a[1] - a[0]) < min_flank_bp or a[6] < min_mapq:
            continue
        done_col = not want_col
        done_cmp = not want_cmp
        for j in range(i + 1, min(len(segs), i + 1 + max_bridge)):
            if done_col and done_cmp:
                break
            b = segs[j]
            if (b[1] - b[0]) < min_flank_bp or b[6] < min_mapq:
                continue
            ins_q0, ins_q1 = a[1], b[0]
            ins_len = ins_q1 - ins_q0
            if ins_q0 < 50 or (q_len - ins_q1) < 50:
                continue
            same_col = a[2] == b[2] and a[5] == b[5]
            if same_col:
                if a[5] == "+":
                    host_delta, ref_1, b_ref_1 = a[4] - b[3], a[4] + 1, b[3] + 1
                else:
                    host_delta, ref_1, b_ref_1 = b[4] - a[3], b[4] + 1, a[3] + 1
                is_collinear = (min_insert_bp <= ins_len <= 25_000) and (-25 <= host_delta <= 30)
            else:
                host_delta = 0
                ref_1 = (a[4] + 1) if a[5] == "+" else (a[3] + 1)
                b_ref_1 = (b[3] + 1) if b[5] == "+" else (b[4] + 1)
                is_collinear = False
            aln_q0, aln_q1 = (q_len - ins_q1, q_len - ins_q0) if rec.is_reverse else (ins_q0, ins_q1)
            mfl, mmq = min(a[1] - a[0], b[1] - b[0]), min(a[6], b[6])
            if is_collinear:
                if not done_col and mfl >= col_fl and mmq >= col_mq:
                    events.append((ref_1, aln_q0, aln_q1, ins_len, host_delta, "sa_split", mfl, mmq, a[2]))
                    done_col = True
                continue
            if not done_cmp and (min_insert_bp <= ins_len <= 100_000):
                if same_col:
                    sv_type = "deletion" if host_delta < -25 else ("duplication" if host_delta > 30 else "large_insert")
                else:
                    sv_type = "translocation" if a[2] != b[2] else "inversion"
                a_flank = "L" if a[5] == "+" else "R"
                events.append((ref_1, aln_q0, aln_q1, ins_len, host_delta, "sa_complex", mfl, mmq, a[2], sv_type, b[2], b_ref_1, a_flank))
                done_cmp = True
    return events


def _screen_lr_candidates_against_donors(cand_fa, donor_fa, platform="ont", threads=4):
    """Pre-screens soft-clip, non-collinear SA, and unmapped LR candidates against `donor_fa` using minimap2.

    Uses `-c` for true base-level PAF match counts and merges non-overlapping query spans per
    `(qname, target)` so circularly split viral hits combine across the origin; accepts candidates
    with >=80 merged match bases (each HSP >=60 bp, >=78% id for HiFi / >=70% id for ONT).
    """
    from . import denovo

    cand_p = Path(cand_fa)
    donor_p = Path(donor_fa)
    if not cand_p.exists() or cand_p.stat().st_size == 0 or not donor_p.exists():
        return set(), {}
    mm2_bin = shutil.which("minimap2")
    if mm2_bin is None:
        return set(), {}
    is_hifi = str(platform or "").strip().lower() == "hifi"
    min_id = 0.78 if is_hifi else 0.70
    mmi_suffix = ".hifi.mmi" if is_hifi else ".ont.mmi"
    target_p = donor_p
    donor_mtime = donor_p.stat().st_mtime
    for cand_mmi in (donor_p.with_suffix(mmi_suffix), Path(f"{donor_p}{mmi_suffix}")):
        if cand_mmi.exists() and cand_mmi.stat().st_size > 0 and cand_mmi.stat().st_mtime >= donor_mtime:
            target_p = cand_mmi
            break
    cmd = (
        [mm2_bin, "-x", "map-hifi", "-c", "--secondary=no", "-t", str(max(1, threads)), str(target_p), str(cand_p)]
        if is_hifi
        else [mm2_bin, "-x", "map-ont", "-k", "13", "-w", "5", "-c", "--secondary=no", "-t", str(max(1, threads)), str(target_p), str(cand_p)]
    )
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    grouped = defaultdict(list)
    try:
        for line in proc.stdout:
            cols = line.split("\t")
            if len(cols) < 11:
                continue
            try:
                qname, tname = cols[0], cols[5]
                qstart, qend = int(cols[2]) + 1, int(cols[3])
                nmatch, alnlen = int(cols[9]), int(cols[10])
            except ValueError:
                continue
            if alnlen < 60 or (nmatch / alnlen) < min_id:
                continue
            grouped[(qname, tname)].append((min(qstart, qend), max(qstart, qend), nmatch, alnlen))
        _, err = proc.communicate(timeout=1800)
    except Exception:
        proc.kill()
        proc.wait()
        raise
    if proc.returncode != 0:
        err_tail = (err or "").strip()[-300:]
        print(f"wallaby.longread: donor candidate pre-screen minimap2 rc={proc.returncode}: {err_tail}", file=sys.stderr, flush=True)
        return set(), {}
    accepted = set()
    top_hit = {}
    for (qname, tname), hsps in grouped.items():
        intervals = denovo._merge_intervals([(a, b) for a, b, _, _ in hsps])
        merged_aln = sum(hi - lo + 1 for lo, hi in intervals)
        if merged_aln < 80:
            continue
        chosen = []
        merged_match = 0
        for lo, hi, nm, _ in sorted(hsps, key=lambda x: x[2], reverse=True):
            hlen = max(1, hi - lo + 1)
            ov = sum(max(0, min(hi, chi) - max(lo, clo) + 1) for clo, chi in chosen)
            if ov <= 0.25 * hlen:
                chosen.append((lo, hi))
                merged_match += nm
        if merged_match >= 80:
            accepted.add(qname)
            prev = top_hit.get(qname)
            if prev is None or merged_match > prev[1]:
                top_hit[qname] = (tname, merged_match, merged_aln)
    return accepted, top_hit


def _find_large_insertions(rec, min_insert_bp, min_flank_bp):
    """Finds uninterrupted single-read `host-insert-host` events encoded as large CIGAR `I` ops."""
    ops = rec.cigartuples or ()
    ref_pos = rec.reference_start
    q_pos = 0
    aligned_before = 0
    total_aligned = sum(length for op, length in ops if op in (0, 7, 8))
    events = []
    q_len = len(rec.query_sequence or "")
    for op, length in ops:
        if op == 1 and length >= min_insert_bp:
            left_flank = aligned_before
            right_flank = total_aligned - aligned_before
            if (
                left_flank >= min_flank_bp
                and right_flank >= min_flank_bp
                and left_flank >= 50
                and right_flank >= 50
                and q_pos >= 50
                and (q_len - (q_pos + length)) >= 50
            ):
                events.append((ref_pos + 1, q_pos, q_pos + length, length, 0, "cigar_i", min(left_flank, right_flank), rec.mapping_quality))
        if op in (0, 7, 8):
            aligned_before += length
        if op in (0, 7, 8, 2, 3):
            ref_pos += length
        if op in (0, 7, 8, 1, 4):
            q_pos += length
    return events


def _local_bam_depth(bam, chrom, pos, window=20, min_ins_bp=50, min_clip_bp=100):
    """Returns `(ref_span, alt_span)` at 1-based `(chrom, pos)` (or `None` on I/O error).

    `ref_span` counts strictly uninterrupted primary reads crossing `[pos-window, pos+window]` with
    no large CIGAR `I`, `SA` edge, or large soft-clip near `pos`; `alt_span` counts reads carrying
    variant evidence near `pos`.
    """
    try:
        p = int(pos)
        p0 = p - 1
        req_s = max(0, p0 - window)
        req_e = p0 + window + 1
        near = max(35, window)
        ref_span = alt_span = 0
        for r in bam.fetch(chrom, req_s, req_e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            if r.mapping_quality < 20:
                continue
            end = r.reference_end or 0
            rstart = r.reference_start
            ops = r.cigartuples or ()
            is_alt = False
            if r.has_tag("SA") and (abs(end - p) <= near or abs(rstart - p) <= near):
                is_alt = True
            elif ops:
                if ops[0][0] == 4 and ops[0][1] >= min_clip_bp and abs(rstart - p) <= near:
                    is_alt = True
                elif len(ops) > 1 and ops[-1][0] == 4 and ops[-1][1] >= min_clip_bp and abs(end - p) <= near:
                    is_alt = True
                if not is_alt:
                    rp = rstart
                    for op, length in ops:
                        if op == 1 and length >= min_ins_bp and abs(rp - p0) <= near:
                            is_alt = True
                            break
                        if op in (0, 2, 3, 7, 8):
                            rp += length
            if is_alt:
                alt_span += 1
            elif rstart <= req_s and end >= req_e:
                ref_span += 1
        return ref_span, alt_span
    except (ValueError, OSError):
        return None


_MODE_PRIORITY = {"cigar_i": 0, "sa_split": 0, "sa_complex": 1, "soft_clip": 2}


def _cluster_lr_events(events_by_chrom, cluster_gap=200):
    """Single mode-aware clustering loop preferring `cigar_i`/`sa_split` > `sa_complex` > `soft_clip_pair` > `soft_clip`."""
    clusters = []
    drops = defaultdict(int)
    for chrom in sorted(events_by_chrom):
        deduped = []
        seen_rc = defaultdict(list)
        ordered = sorted(events_by_chrom[chrom], key=lambda x: (_MODE_PRIORITY.get(x["mode"], 9), -x["ins_len"], x["pos"]))
        for ev in ordered:
            side = ev.get("side") if ev["mode"] == "soft_clip" else ""
            if any(abs(ev["pos"] - p) <= cluster_gap and (not s or s == side) for p, s in seen_rc[(ev["name"], chrom)]):
                drops["same_read_dedup"] += 1
                continue
            seen_rc[(ev["name"], chrom)].append((ev["pos"], side))
            if ev.get("mode") == "sa_complex" and ev.get("mate_chr") == chrom and ev.get("mate_pos"):
                seen_rc[(ev["name"], chrom)].append((int(ev["mate_pos"]), ""))
            deduped.append(ev)
        if not deduped:
            continue
        deduped.sort(key=lambda it: it["pos"])
        run = [deduped[0]]
        for ev in deduped[1:] + [None]:
            if ev is not None and ev["pos"] - run[-1]["pos"] <= cluster_gap:
                run.append(ev)
                continue
            best_pri = min(_MODE_PRIORITY.get(it["mode"], 9) for it in run)
            if best_pri == 0:
                kept = [it for it in run if _MODE_PRIORITY.get(it["mode"], 9) == 0]
                shadowed = len(run) - len(kept)
                if shadowed:
                    drops["shadowed_by_collinear"] += shadowed
                clusters.append((chrom, kept))
            elif best_pri == 1:
                kept = [it for it in run if _MODE_PRIORITY.get(it["mode"], 9) == 1]
                shadowed = len(run) - len(kept)
                if shadowed:
                    drops["shadowed_by_sa_complex"] += shadowed
                clusters.append((chrom, kept))
            elif best_pri == 2:
                by_side = defaultdict(list)
                for it in run:
                    by_side[it.get("side") or ""].append(it)
                for side in sorted(by_side):
                    clusters.append((chrom, by_side[side]))
            else:
                clusters.append((chrom, run))
            run = [ev] if ev is not None else []
    return clusters, dict(drops)


_SCREEN_V5_CONTIG_NAMES_CACHE = None


def _screen_v5_contig_names():
    """Lazily loads canonical contig names from `screen_v5/donors.json` when present."""
    global _SCREEN_V5_CONTIG_NAMES_CACHE
    if _SCREEN_V5_CONTIG_NAMES_CACHE is not None:
        return _SCREEN_V5_CONTIG_NAMES_CACHE
    names = set()
    p = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "screen_v5" / "donors.json"
    if p.exists():
        try:
            entries = json.loads(p.read_text(encoding="utf-8"))
            for e in entries:
                if isinstance(e, dict) and e.get("name"):
                    names.add(str(e["name"]))
        except (OSError, ValueError, TypeError):
            pass
    _SCREEN_V5_CONTIG_NAMES_CACHE = frozenset(names)
    return _SCREEN_V5_CONTIG_NAMES_CACHE


def _normalize_lr_target(tgt):
    """Strips MMseqs2 kingdom prefixes when the underlying ID exists in `screen_v5/donors.json`."""
    if not tgt:
        return tgt
    from .ageing import strip_donor_prefix
    s = str(tgt)
    stripped = strip_donor_prefix(s)
    if stripped == s:
        stripped = s.split("|", 1)[1] if s.startswith("SENTINEL_") and "|" in s else None
    if stripped and stripped in _screen_v5_contig_names():
        return stripped
    return s


_DONOR_FAMILY_CACHE = None
_FAMILY_KEYWORDS = (
    ("hepadnaviridae", ("hepatitis b", "hbv", "wmhbv")),
    ("papillomaviridae", ("papillomavirus", "hpv")),
    ("lentivirus", ("immunodeficiency", "hiv-1", "hiv1", "hiv-2", "hiv2")),
    ("herpesviridae", ("herpesvirus", "kshv", "ebv", "cmv", "hhv-")),
    ("adenoviridae", ("adenovirus", "hadv")),
    ("polyomaviridae", ("polyomavirus", "sv40", "bkpyv", "jcpyv")),
    ("piggybac", ("piggybac",)),
)


def _donor_family_group(tgt):
    """Maps a donor accession to a broad viral/element family group from `screen_v5/donors.json`."""
    global _DONOR_FAMILY_CACHE
    if _DONOR_FAMILY_CACHE is None:
        fmap = {}
        p = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "screen_v5" / "donors.json"
        if p.exists():
            try:
                for e in json.loads(p.read_text(encoding="utf-8")):
                    if not isinstance(e, dict) or not e.get("name"):
                        continue
                    parts = [str(e.get("label") or "")]
                    info = e.get("info") or {}
                    if isinstance(info, dict):
                        parts.extend(str(v) for v in info.values() if v)
                    blob = " ".join(parts).lower()
                    for fam, kws in _FAMILY_KEYWORDS:
                        if any(kw in blob for kw in kws):
                            fmap[str(e["name"])] = fam
                            break
            except (OSError, ValueError, TypeError):
                pass
        _DONOR_FAMILY_CACHE = fmap
    if not tgt:
        return None
    norm = _normalize_lr_target(tgt)
    return _DONOR_FAMILY_CACHE.get(norm) or _DONOR_FAMILY_CACHE.get(str(tgt))


def _link_paired_soft_clips(calls, max_gap=25000):
    """Links opposing R+L non-HUMAN_SELF| soft_clip calls sharing a (read_name, chrom) within `max_gap` bp.

    Prevents a single doubly soft-clipped read (e.g. donor—host—donor) from splitting into two separate
    P4 single-junction transfers under sibling donor accessions. Unifies onto the stronger cluster
    (ranked by classification, read support, bitscore, insert length), keeps read counts synced, preserves
    the losing clip's own donor breakpoint in `entry["_paired_sc"]`, and clears `single_junction` without
    mislabeling the inter-clip host gap as a TSD.
    """
    sc_idx = [
        i for i, e in enumerate(calls)
        if e.get("mode") == "soft_clip"
        and (e.get("meth") or {}).get("clip_side") in ("R", "L")
        and not str((e.get("classification") or {}).get("target") or "").startswith("HUMAN_SELF|")
    ]
    if len(sc_idx) < 2:
        return calls
    by_rc = defaultdict(list)
    for i in sc_idx:
        e = calls[i]
        ids = e.get("lr_read_ids") or [r[0] for r in e.get("long_reads") or () if r and r[0]]
        for rid in ids:
            if rid:
                by_rc[(rid, e.get("chr"))].append(i)
    merged_into = {}

    def _root(x):
        while x in merged_into:
            x = merged_into[x]
        return x

    def _score(e):
        h = e.get("classification") or {}
        has_cls = 1 if h.get("target") else 0
        n_sp = int((e.get("meth") or {}).get("n_span") or len(e.get("lr_read_ids") or ()) or len(e.get("long_reads") or ()) or 1)
        return (has_cls, n_sp, float(h.get("bits") or 0.0), int(e.get("ins_len") or 0))

    for (_rid, _chrom), idxs in by_rc.items():
        if len(idxs) < 2:
            continue
        uniq = sorted({_root(i) for i in idxs})
        for a_pos in range(len(uniq)):
            i = _root(uniq[a_pos])
            if i in merged_into:
                continue
            for b_pos in range(a_pos + 1, len(uniq)):
                j = _root(uniq[b_pos])
                if j == i or j in merged_into:
                    continue
                ei, ej = calls[i], calls[j]
                if ei.get("_paired_sc") or ej.get("_paired_sc"):
                    continue
                si, sj = (ei.get("meth") or {}).get("clip_side"), (ej.get("meth") or {}).get("clip_side")
                if si == sj:
                    continue
                if abs(int(ei["pos"]) - int(ej["pos"])) > max_gap:
                    continue
                wi, li = (i, j) if _score(ei) >= _score(ej) else (j, i)
                win, lose = calls[wi], calls[li]
                win_m = win.setdefault("meth", {})
                lose_m = lose.get("meth") or {}
                lose_hit = lose.get("classification") or {}
                win_n_span = int(win_m.get("n_span") or len(win.get("lr_read_ids") or ()) or len(win.get("long_reads") or ()) or 1)
                lose_n_span = int(lose_m.get("n_span") or len(lose.get("lr_read_ids") or ()) or len(lose.get("long_reads") or ()) or 1)
                win_tgt = _normalize_lr_target((win.get("classification") or {}).get("target"))
                lose_tgt = _normalize_lr_target(lose_hit.get("target"))
                from .loci import donor_canon
                from .results import _load_donor_aliases
                aliases = _load_donor_aliases()
                win_fam = _donor_family_group(win_tgt)
                lose_fam = _donor_family_group(lose_tgt)
                same_donor = bool(win_tgt and lose_tgt) and (
                    win_tgt == lose_tgt
                    or donor_canon(win_tgt, aliases) == donor_canon(lose_tgt, aliases)
                    or (win_fam is not None and win_fam == lose_fam)
                )
                if not same_donor:
                    continue
                win["_paired_sc"] = {
                    "pos": int(lose["pos"]),
                    "side": lose_m.get("clip_side"),
                    "ins_len": int(lose.get("ins_len") or 0),
                    "n_span": lose_n_span,
                    "min_flank": int(lose_m.get("min_flank") or win_m.get("min_flank") or 0),
                    "classification": dict(lose_hit) if lose_hit else None,
                }
                win_ids = list(dict.fromkeys([
                    *(win.get("lr_read_ids") or [r[0] for r in win.get("long_reads") or () if r and r[0]]),
                    *(lose.get("lr_read_ids") or [r[0] for r in lose.get("long_reads") or () if r and r[0]]),
                ]))
                seen_lr = {}
                for row in (*(win.get("long_reads") or ()), *(lose.get("long_reads") or ())):
                    if row and row[0] and row[0] not in seen_lr:
                        seen_lr[row[0]] = row
                if seen_lr:
                    win["long_reads"] = list(seen_lr.values())
                if win_ids:
                    win["lr_read_ids"] = win_ids
                # Keep win_m["n_span"] (and n_duplex/n_simplex_q20) anchored to win's own breakpoint site
                # so n_span stays aligned with local_depth/ref_span/alt_span and bps[0]["reads"].
                win_m["n_span"] = win_n_span
                if win_m.get("junction_type") == "single_junction" and win_n_span >= 2 and lose_n_span >= 2:
                    win_m["junction_type"] = "paired_soft_clip"
                win["host_delta"] = abs(int(win["pos"]) - int(lose["pos"]))
                win["observed_tsd_bp"] = 0
                merged_into[li] = wi
                i = wi
    return [e for idx, e in enumerate(calls) if idx not in merged_into]


def _mmseqs_split_mem(split_memory_limit=None):
    """Picks a cgroup-safe `--split-memory-limit` for `mmseqs easy-search`.

    MMseqs2 reads host `/proc/meminfo` (e.g. 50 GB WSL2) instead of the container cgroup cap,
    which causes OOM / swap-thrashing without an explicit limit. Nucleotide `--search-type 3`
    needs >= 9G (`4^15 * 8 B = 8 GiB` k-mer index + 1 GB reserve), and real `762 MB`
    `wallaby_nt_v2` succeeds cleanly at `10G` (`~8.84 GiB` peak RSS, inside 14 GB `lr_mem` /
    44 GB container cap). Defaults to `min(10G, max(1G, floor(cgroup_gb - 2)))`.
    """
    if split_memory_limit:
        return str(split_memory_limit)
    env_lim = os.environ.get("WALLABY_MMSEQS_SPLIT_MEM", "").strip()
    if env_lim:
        return env_lim
    try:
        from .scheduler import read_cgroup_memory
        cg = read_cgroup_memory()
        if cg and cg.get("limit_gb"):
            cap_gb = min(10, max(1, int(float(cg["limit_gb"]) - 2.0)))
            return f"{cap_gb}G"
    except Exception:
        pass
    return "10G"


def _classify_lr_inserts(calls, mmseqs_db, threads=4, split_memory_limit=None, platform=None, cancelled=None):
    """Optional MMseqs2 easy-search classification of inserted long-read sequences against `wallaby_nt_v2`."""
    import tempfile
    from . import denovo
    db_p = Path(mmseqs_db)
    if not db_p.exists() and not Path(f"{db_p}.dbtype").exists():
        return {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}
    with tempfile.TemporaryDirectory(prefix="wallaby-lrmm-") as td:
        qfa = Path(td) / "inserts.fa"
        tsv = Path(td) / "hits.tsv"
        tmp = Path(td) / "tmp"
        wrote = 0
        with open(qfa, "w", encoding="utf-8") as fh:
            for i, c in enumerate(calls):
                seq = c.get("_ins_seq") or ""
                if len(seq) >= 50:
                    fh.write(f">lr_{i}\n{seq}\n")
                    wrote += 1
        if not wrote:
            return {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}
        mmseqs_bin = shutil.which("mmseqs")
        if mmseqs_bin is None:
            raise RuntimeError(
                f"mmseqs binary not found on PATH while mmseqs_db={db_p} was requested "
                f"to classify {wrote} long-read insert(s); install mmseqs2 in the engine image."
            )
        split_mem = _mmseqs_split_mem(split_memory_limit)
        cmd = [
            mmseqs_bin, "easy-search", str(qfa), str(db_p), str(tsv), str(tmp),
            "--search-type", "3", "--threads", str(max(1, threads)),
            "--split-memory-limit", split_mem,
            "--format-output", "query,target,pident,alnlen,evalue,bits,qstart,qend,qlen,tstart,tend",
        ]
        if cancelled is not None and cancelled.is_set():
            raise RuntimeError("mmseqs easy-search cancelled")
        try:
            if cancelled is None:
                res = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
                rc, out_s, err_s = res.returncode, res.stdout, res.stderr
            else:
                proc = subprocess.Popen(
                    cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True,
                )
                deadline = time.monotonic() + 1800.0
                while proc.poll() is None:
                    if cancelled.is_set():
                        from .stages import stop as stop_processes
                        stop_processes([proc])
                        proc.communicate()
                        raise RuntimeError("mmseqs easy-search cancelled")
                    if time.monotonic() >= deadline:
                        from .stages import stop as stop_processes
                        stop_processes([proc])
                        proc.communicate()
                        msg = (
                            f"mmseqs easy-search timed out after 1800s on {wrote} "
                            f"long-read insert(s) against {db_p} (split_memory_limit={split_mem})"
                        )
                        print(f"wallaby.longread: {msg}", file=sys.stderr, flush=True)
                        raise RuntimeError(msg)
                    time.sleep(0.25)
                out_s, err_s = proc.communicate()
                rc = proc.returncode
            if rc != 0 or not tsv.exists():
                err_tail = (err_s or out_s or "").strip()[-400:]
                msg = (
                    f"mmseqs easy-search failed (rc={rc}, tsv_exists={tsv.exists()}, "
                    f"inserts={wrote}, split_memory_limit={split_mem}): {err_tail}"
                )
                print(f"wallaby.longread: {msg}", file=sys.stderr, flush=True)
                raise RuntimeError(msg)
        except FileNotFoundError as exc:
            raise RuntimeError(f"mmseqs binary failed to execute for {db_p}: {exc}") from exc
        except subprocess.TimeoutExpired as exc:
            msg = (
                f"mmseqs easy-search timed out after {exc.timeout}s on {wrote} "
                f"long-read insert(s) against {db_p} (split_memory_limit={split_mem})"
            )
            print(f"wallaby.longread: {msg}", file=sys.stderr, flush=True)
            raise RuntimeError(msg) from exc
        except OSError as exc:
            msg = f"mmseqs easy-search OS error on {db_p}: {exc}"
            print(f"wallaby.longread: {msg}", file=sys.stderr, flush=True)
            raise RuntimeError(msg) from exc
        min_pident = 75.0 if str(platform or "").strip().lower() == "ont" else 85.0
        hits = denovo.parse_mmseqs_tsv(
            tsv, min_pident=min_pident, min_alnlen=50, min_bits=75.0, max_evalue=1e-10, human_margin=25.0, min_qcov=0.50
        )
        h_te_som = g_mei = 0
        for i, c in enumerate(calls):
            hit = hits.get(f"lr_{i}")
            if not hit:
                continue
            tgt = hit["target"]
            if not tgt.startswith("HUMAN_SELF|"):
                ins_seq = c.get("_ins_seq") or ""
                if ins_seq:
                    q_ints = hit.get("q_intervals")
                    if q_ints:
                        aln_slice = "".join(ins_seq[max(0, lo - 1):min(len(ins_seq), hi)] for lo, hi in q_ints) or ins_seq
                    else:
                        qs, qe = hit.get("qstart"), hit.get("qend")
                        if isinstance(qs, int) and isinstance(qe, int) and qs > 0 and qe > 0:
                            lo, hi = min(qs, qe) - 1, max(qs, qe)
                            aln_slice = ins_seq[max(0, lo):min(len(ins_seq), hi)] or ins_seq
                        else:
                            aln_slice = ins_seq
                    if denovo._is_low_complexity(aln_slice):
                        continue
                    if len(ins_seq) <= 300 and denovo._is_low_complexity(ins_seq):
                        continue
            c["classification"] = hit
            meth = c.get("meth") or {}
            ref_sp = meth.get("ref_span")
            alt_sp = meth.get("alt_span")
            depth = (ref_sp + alt_sp) if (ref_sp is not None and alt_sp is not None) else c.get("local_depth")
            n_span = meth.get("n_span", 0)
            is_low_vaf = (depth is not None and depth >= 12 and (n_span / depth) < 0.20)
            if tgt.startswith("HUMAN_SELF|"):
                if re.search(r"(?:L1HS|L1PA1|AluY|SVA_|HERV-?K)", tgt, re.I):
                    if is_low_vaf:
                        h_te_som += 1
                    elif depth is not None and depth >= 8 and (n_span / depth) >= 0.25:
                        g_mei += 1
        # Negative-control alarms are counted strictly from standalone_loci in ageing.py (VAF-unbiased, no 2x double-count)
        return {"human_te_somatic_k": h_te_som, "germline_mei_hits": g_mei, "neg_ctrl_k": 0}


def call_insertions_from_bam(
    bam_path,
    min_insert_bp=50,
    min_flank_bp=200,
    min_mapq=20,
    min_q=20.0,
    cpg_islands=None,
    hic_map=None,
    sample="longread",
    max_long_reads=10,
    cluster_gap=200,
    mmseqs_db=None,
    threads=4,
    platform="ont",
    mei_truth_bed=None,
    donor_fa=None,
    on_progress=None,
    cancelled=None,
):
    """Scans an aligned HiFi/ONT BAM for `host-insert-host` reads (CIGAR `I` + collinear `SA`), optional
    donor-screened soft-clips / complex SA gaps / unmapped reads, and 5mC CpG tags."""
    import pysam
    import tempfile
    from . import denovo

    all_events = defaultdict(list)
    modbase_seen = False
    total_q20_bp = 0
    total_span_bp = 0.0
    n_q20_reads = 0
    n_low_complexity_dropped = 0
    scanned = 0
    bam_size = Path(bam_path).stat().st_size if (on_progress is not None and Path(bam_path).exists()) else 0
    span_flank_bp = max(500, int(min_flank_bp))
    is_ont = str(platform or "").strip().lower() == "ont"
    sec_max_err = 0.12 if str(platform or "").strip().lower() == "hifi" else 0.15
    cand_min_q = 12.0 if is_ont else float(min_q)
    donor_screen_enabled = bool(donor_fa and Path(donor_fa).exists())
    cand_tmp = tempfile.TemporaryDirectory(prefix="wallaby-lrsc-") if donor_screen_enabled else None
    cands_fa = (Path(cand_tmp.name) / "cands.fa") if cand_tmp is not None else None
    cands_meta_p = (Path(cand_tmp.name) / "cands.meta.jsonl") if cand_tmp is not None else None
    cand_counts = {"u": 0, "sc": 0, "sa": 0}
    donor_unmapped_qnames = []
    donor_screen_unmapped = 0
    try:
        fa_fh = open(cands_fa, "w", encoding="utf-8") if cands_fa is not None else None
        meta_fh = open(cands_meta_p, "w", encoding="utf-8") if cands_meta_p is not None else None

        def _emit_cand(prefix, cseq, meta):
            nonlocal n_low_complexity_dropped
            if _is_lr_low_complexity(cseq):
                n_low_complexity_dropped += 1
                return
            cid = f"{prefix}_{cand_counts[prefix]}"
            cand_counts[prefix] += 1
            fa_fh.write(f">{cid}\n{cseq[:25000]}\n")
            meta_fh.write(json.dumps({"id": cid, **meta}) + "\n")

        try:
            with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                ref_lengths = dict(zip(bam.references, bam.lengths))
                for rec in bam.fetch(until_eof=True):
                    if cancelled is not None and (scanned & 1023) == 0 and cancelled.is_set():
                        raise RuntimeError("long-read calling cancelled")
                    scanned += 1
                    if on_progress is not None and bam_size > 0 and (scanned & 2047) == 0:
                        try:
                            off = bam.tell() >> 16
                            on_progress(round(min(80.0, 80.0 * off / bam_size), 1), f"scanning BAM ({_fmt_reads(n_q20_reads)} Q20 reads)")
                        except Exception:
                            pass
                    seq = rec.query_sequence
                    if not seq:
                        continue
                    rlen = len(seq)
                    if rec.is_unmapped:
                        if fa_fh is not None and rlen >= 150 and not rec.is_secondary and not rec.is_supplementary:
                            mq_u = _mean_phred(rec)
                            _, _, dx_u = _extract_tags(rec)
                            if dx_u or mq_u is None or mq_u >= cand_min_q:
                                _emit_cand("u", seq, {"kind": "unm", "name": rec.query_name})
                        continue
                    is_primary = not rec.is_secondary and not rec.is_supplementary
                    is_supp = rec.is_supplementary and not rec.is_secondary
                    is_sec = rec.is_secondary and not rec.is_supplementary
                    if is_primary or is_supp:
                        if rec.mapping_quality < min_mapq:
                            continue
                    elif not is_sec:
                        continue
                    mean_q = _mean_phred(rec)
                    mm, ml, dx = _extract_tags(rec)
                    if is_primary and mm is not None and ml is not None:
                        modbase_seen = True
                    # Stream soft-clip & non-collinear SA candidates before the strict Q20 gate (ONT Q12+)
                    sa_both = None
                    want_cand = is_primary and fa_fh is not None and (dx or mean_q is None or mean_q >= cand_min_q)
                    want_q20 = dx or mean_q is None or mean_q >= min_q
                    if is_primary and rec.has_tag("SA") and (want_cand or want_q20):
                        sa_both = _find_sa_events(
                            rec, min_insert_bp, min_flank_bp, min_mapq,
                            mode="both" if want_cand else "collinear",
                            max_bridge=3,
                            collinear_min_flank=max(500, min_flank_bp),
                            collinear_min_mapq=max(30, min_mapq),
                        )
                    if want_cand:
                        ops = rec.cigartuples or ()
                        total_aln = sum(length for op, length in ops if op in (0, 7, 8))
                        strand_c = "-" if rec.is_reverse else "+"
                        mq_round = round(mean_q, 1) if mean_q is not None else None
                        if total_aln >= min_flank_bp and ops:
                            if ops[0][0] == 4 and ops[0][1] >= 100 and rec.reference_start is not None:
                                clen = ops[0][1]
                                _emit_cand("sc", seq[:clen], {
                                    "kind": "sc", "name": rec.query_name,
                                    "chr": rec.reference_name, "pos": rec.reference_start + 1,
                                    "rlen": rlen, "strand": strand_c, "dx": dx, "mean_q": mq_round,
                                    "q0": 0, "q1": clen, "ins_len": clen, "side": "R",
                                    "min_flank": total_aln, "min_mapq": rec.mapping_quality,
                                })
                            if len(ops) > 1 and ops[-1][0] == 4 and ops[-1][1] >= 100 and rec.reference_end is not None:
                                clen = ops[-1][1]
                                cq0 = rlen - clen
                                _emit_cand("sc", seq[cq0:rlen], {
                                    "kind": "sc", "name": rec.query_name,
                                    "chr": rec.reference_name, "pos": rec.reference_end,
                                    "rlen": rlen, "strand": strand_c, "dx": dx, "mean_q": mq_round,
                                    "q0": cq0, "q1": rlen, "ins_len": clen, "side": "L",
                                    "min_flank": total_aln, "min_mapq": rec.mapping_quality,
                                })
                        if sa_both:
                            for ev in sa_both:
                                if ev[5] != "sa_complex":
                                    continue
                                ref_1, iq0, iq1, ilen, hdelta, _, mfl, mmq, ev_chr, sv_type, m_chr, m_pos = ev[:12]
                                a_flank = ev[12] if len(ev) > 12 else "L"
                                cseq = seq[iq0:iq1]
                                if len(cseq) < min_insert_bp:
                                    continue
                                _emit_cand("sa", cseq, {
                                    "kind": "sa", "name": rec.query_name,
                                    "chr": ev_chr, "pos": ref_1, "rlen": rlen, "strand": strand_c,
                                    "dx": dx, "mean_q": mq_round, "q0": iq0, "q1": iq1, "ins_len": ilen,
                                    "host_delta": hdelta, "min_flank": mfl, "min_mapq": mmq,
                                    "side": a_flank,
                                    "sv_type": sv_type, "mate_chr": m_chr, "mate_pos": m_pos,
                                })
                    if not want_q20:
                        continue
                    if is_primary:
                        total_q20_bp += rlen
                        n_q20_reads += 1
                        total_span_bp += rlen * read_span_factor(rlen, flank_bp=span_flank_bp)
                        events = _find_large_insertions(rec, min_insert_bp, min_flank_bp)
                        if sa_both:
                            events.extend(ev for ev in sa_both if ev[5] == "sa_split")
                    elif is_supp:
                        events = _find_large_insertions(rec, min_insert_bp, min_flank_bp)
                    else:
                        if not rec.has_tag("NM"):
                            continue
                        cand = _find_large_insertions(rec, min_insert_bp, max(500, min_flank_bp))
                        if not cand:
                            continue
                        aligned_bases = sum(length for op, length in (rec.cigartuples or ()) if op in (0, 7, 8))
                        if aligned_bases <= 0:
                            continue
                        nm = int(rec.get_tag("NM"))
                        events = [ev for ev in cand if (max(0, nm - ev[3]) / aligned_bases) <= sec_max_err]
                    if not events:
                        continue
                    cpg_hits = extract_5mc_cpg_positions(seq, mm, ml, is_reverse=rec.is_reverse, prob_threshold=None) if (mm and ml) else []
                    cpg_bins = encode_cpg_bins(cpg_hits, rlen, n_bins=32) if cpg_hits else ""
                    strand = "-" if rec.is_reverse else "+"
                    ins_spans = [(q0, q1) for _, q0, q1, *_ in events]
                    for ev in events:
                        ref_1, ins_q0, ins_q1, ins_len, host_delta, mode, min_fl, min_mq, *rest = ev
                        ev_chrom = rest[0] if rest else rec.reference_name
                        chrom_len = ref_lengths.get(ev_chrom)
                        if chrom_len is None or ref_1 < 1 or ref_1 > chrom_len:
                            continue
                        ins_seq = seq[ins_q0:ins_q1][:25000]
                        if _is_lr_low_complexity(ins_seq):
                            n_low_complexity_dropped += 1
                            continue
                        host_probs = [p for pos, p in cpg_hits if not any(a <= pos < b for a, b in ins_spans)]
                        ins_probs = [p for pos, p in cpg_hits if ins_q0 <= pos < ins_q1]
                        cgi_masked = _overlaps_cgi(ev_chrom, max(0, ref_1 - 500), ref_1 + 500, cpg_islands) or is_cpg_island(seq[max(0, ins_q0 - 250):ins_q1 + 250])
                        all_events[ev_chrom].append({
                            "name": rec.query_name,
                            "chr": ev_chrom,
                            "pos": ref_1,
                            "read_len": rlen,
                            "strand": strand,
                            "dx": dx,
                            "mean_q": round(mean_q, 1) if mean_q is not None else None,
                            "ins_q0": ins_q0,
                            "ins_q1": ins_q1,
                            "ins_len": ins_len,
                            "ins_seq": ins_seq,
                            "left_tail": seq[max(0, ins_q0 - 30):ins_q0].upper(),
                            "right_head": seq[ins_q1:ins_q1 + 30].upper(),
                            "host_delta": host_delta,
                            "mode": mode,
                            "min_flank": min_fl,
                            "min_mapq": min_mq,
                            "host_probs": host_probs,
                            "ins_probs": ins_probs,
                            "cgi_masked": cgi_masked,
                            "cpg_bins": cpg_bins,
                        })
        finally:
            if fa_fh is not None:
                fa_fh.close()
            if meta_fh is not None:
                meta_fh.close()

        n_cand_fa = sum(cand_counts.values())
        # Pre-screen streamed soft-clip / complex SA / unmapped candidates against donors.fa
        surviving_cands = []
        if donor_screen_enabled and n_cand_fa > 0:
            if on_progress is not None:
                try:
                    on_progress(82.0, f"screening {n_cand_fa:,} clip/SA/unmapped candidates vs donors")
                except Exception:
                    pass
            accepted_ids, _ = _screen_lr_candidates_against_donors(cands_fa, donor_fa, platform=platform, threads=threads)
            if accepted_ids:
                surviving_seqs = {}
                cur_id = None
                cur_parts = []
                with open(cands_fa, encoding="utf-8") as fh:
                    for line in fh:
                        if line.startswith(">"):
                            if cur_id is not None:
                                surviving_seqs[cur_id] = "".join(cur_parts)
                            rid = line[1:].strip().split()[0]
                            cur_id = rid if (rid in accepted_ids and not rid.startswith("u_")) else None
                            cur_parts = []
                        elif cur_id is not None:
                            cur_parts.append(line.strip())
                    if cur_id is not None:
                        surviving_seqs[cur_id] = "".join(cur_parts)
                with open(cands_meta_p, encoding="utf-8") as fh:
                    for line in fh:
                        meta = json.loads(line)
                        cid = meta["id"]
                        if cid not in accepted_ids:
                            continue
                        if meta["kind"] == "unm":
                            donor_screen_unmapped += 1
                            if len(donor_unmapped_qnames) < 500:
                                donor_unmapped_qnames.append(meta["name"])
                            continue
                        ev_seq = surviving_seqs.get(cid, "")
                        if not ev_seq:
                            continue
                        ev_chr = meta["chr"]
                        surviving_cands.append({
                            "name": meta["name"],
                            "chr": ev_chr,
                            "pos": meta["pos"],
                            "read_len": meta["rlen"],
                            "strand": meta["strand"],
                            "dx": meta["dx"],
                            "mean_q": meta["mean_q"],
                            "ins_q0": meta["q0"],
                            "ins_q1": meta["q1"],
                            "ins_len": meta["ins_len"],
                            "ins_seq": ev_seq,
                            "left_tail": "",
                            "right_head": "",
                            "host_delta": int(meta.get("host_delta", 0)),
                            "mode": "soft_clip" if meta["kind"] == "sc" else "sa_complex",
                            "side": meta.get("side"),
                            "sv_type": meta.get("sv_type"),
                            "mate_chr": meta.get("mate_chr"),
                            "mate_pos": meta.get("mate_pos"),
                            "min_flank": meta["min_flank"],
                            "min_mapq": meta["min_mapq"],
                            "host_probs": [],
                            "ins_probs": [],
                            "cgi_masked": _overlaps_cgi(ev_chr, max(0, meta["pos"] - 500), meta["pos"] + 500, cpg_islands),
                            "cpg_bins": "",
                        })
        for ev in surviving_cands:
            all_events[ev["chr"]].append(ev)
    finally:
        if cand_tmp is not None:
            cand_tmp.cleanup()

    clusters, drop_reasons = _cluster_lr_events(all_events, cluster_gap=cluster_gap)
    if n_low_complexity_dropped:
        drop_reasons["low_complexity"] = n_low_complexity_dropped

    calls = []
    by_transfer = {}
    regions = []
    standalone_loci = []
    has_bai = Path(f"{bam_path}.bai").exists() or Path(str(bam_path) + ".bai").exists()
    bam_depth = pysam.AlignmentFile(str(bam_path), "rb") if has_bai else None
    try:
        for idx, (chrom, items) in enumerate(clusters, 1):
            positions = sorted(int(it["pos"]) for it in items)
            lengths = [int(it["ins_len"]) for it in items]
            mid_pos = positions[len(positions) // 2]
            med_ins_len = int(round(statistics.median(lengths)))
            stdev_pos = round(statistics.pstdev(positions), 1) if len(positions) > 1 else 0.0
            stdev_len = round(statistics.pstdev(lengths), 1) if len(lengths) > 1 else 0.0
            med_delta = sorted(int(it["host_delta"]) for it in items)[len(items) // 2]
            depth_pair = _local_bam_depth(bam_depth, chrom, mid_pos) if bam_depth is not None else None
            if depth_pair is not None:
                ref_span, alt_span = depth_pair
                local_depth = ref_span + alt_span
            else:
                ref_span = alt_span = local_depth = None
            n_duplex = sum(it["dx"] for it in items)
            n_simplex_q20 = len(items) - n_duplex
            all_host = [p for it in items for p in it["host_probs"]]
            all_ins = [p for it in items for p in it["ins_probs"]]
            cgi_masked = any(it["cgi_masked"] for it in items)
            n_cpg = len(all_host) + len(all_ins)
            host_pct = round(100.0 * sum(all_host) / len(all_host), 1) if all_host else None
            ins_pct = round(100.0 * sum(all_ins) / len(all_ins), 1) if all_ins else None
            if not modbase_seen or cgi_masked or not all_host or len(all_ins) < 5:
                meth_ok = None
            else:
                meth_ok = abs(host_pct - ins_pct) <= 25.0
            rep_item = min(items, key=lambda it: (_MODE_PRIORITY.get(it["mode"], 9), abs(it["ins_len"] - med_ins_len)))
            meth = {
                "n_span": len(items),
                "n_simplex_q20": n_simplex_q20,
                "n_duplex": n_duplex,
                "host_pct": host_pct,
                "ins_pct": ins_pct,
                "n_cpg": n_cpg,
                "ok": meth_ok,
                "cgi_masked": cgi_masked,
                "modbase_available": modbase_seen,
                "min_flank": max(it["min_flank"] for it in items),
                "min_mapq": max(it["min_mapq"] for it in items),
                "ref_span": ref_span,
                "alt_span": alt_span,
                "local_depth": local_depth,
                "stdev_pos": stdev_pos,
                "stdev_len": stdev_len,
                "platform": platform,
            }
            if rep_item["mode"] == "soft_clip":
                meth["junction_type"] = "single_junction"
                meth["clip_side"] = rep_item.get("side") or "L"
            elif rep_item["mode"] == "sa_complex":
                sv_t = rep_item.get("sv_type") or "complex"
                meth["sv_type"] = sv_t
                if sv_t == "translocation":
                    meth["junction_type"] = "single_junction"
                    meth["clip_side"] = rep_item.get("side") or "L"
                elif sv_t == "inversion":
                    meth["clip_side"] = rep_item.get("side") or "L"
                if rep_item.get("mate_chr") and rep_item["mate_chr"] != chrom:
                    meth["mate_chrom"] = rep_item["mate_chr"]
                    meth["mate_pos"] = rep_item.get("mate_pos")
            all_read_ids = list(dict.fromkeys(it["name"] for it in items if it.get("name")))
            long_reads = [
                [
                    it["name"],
                    it["read_len"],
                    [0, it["ins_q0"], it["strand"]],
                    [it["ins_q0"], it["ins_q1"], it["strand"], 0],
                    [it["ins_q1"], it["read_len"], it["strand"]],
                    it["dx"],
                    it["cpg_bins"],
                ]
                for it in items[:max_long_reads]
            ]
            key = f"{chrom}:{mid_pos}"
            entry = {
                "sample": sample, "chr": chrom, "pos": mid_pos, "local_depth": local_depth,
                "ins_len": med_ins_len, "stdev_pos": stdev_pos, "stdev_len": stdev_len,
                "mode": rep_item["mode"],
                "host_delta": med_delta, "observed_tsd_bp": med_delta,
                "meth": meth, "long_reads": long_reads, "lr_read_ids": all_read_ids,
                "_ins_seq": rep_item["ins_seq"],
                "_left_tail": rep_item["left_tail"],
                "_right_head": rep_item["right_head"],
            }
            if hic_map and key in hic_map:
                entry["hic"] = score_hic_cis_support(**hic_map[key])
            calls.append(entry)
            regions.append([chrom, max(1, mid_pos - 500), mid_pos + 500])
    finally:
        if bam_depth is not None:
            bam_depth.close()

    if on_progress is not None:
        try:
            on_progress(88.0, f"clustering {len(clusters)} loci")
            if mmseqs_db:
                on_progress(90.0, "classifying inserts (MMseqs2)")
        except Exception:
            pass
    if cancelled is not None and cancelled.is_set():
        raise RuntimeError("long-read calling cancelled")
    mmseqs_active = bool(mmseqs_db and (Path(mmseqs_db).exists() or Path(f"{mmseqs_db}.dbtype").exists()))
    cls_summary = _classify_lr_inserts(calls, mmseqs_db, threads=threads, platform=platform, cancelled=cancelled) if mmseqs_db else {"human_te_somatic_k": 0, "germline_mei_hits": 0, "neg_ctrl_k": 0}
    n_human_self_calls = 0
    n_unclassified_calls = 0
    if mmseqs_active:
        kept_calls = []
        for entry in calls:
            hit = entry.get("classification")
            if not hit or not hit.get("target"):
                n_unclassified_calls += 1
                continue
            if str(hit["target"]).startswith("HUMAN_SELF|"):
                n_human_self_calls += 1
                continue
            kept_calls.append(entry)
        calls = kept_calls
    calls = _link_paired_soft_clips(calls)
    persisted_calls = []
    for idx, entry in enumerate(calls, 1):
        ins_seq = entry.pop("_ins_seq", "")
        left_tail = entry.pop("_left_tail", "")
        right_head = entry.pop("_right_head", "")
        paired_sc = entry.pop("_paired_sc", None)
        hit = entry.get("classification")
        host_delta = int(entry.get("host_delta", 0))
        left_rec = max(1, int(entry["pos"]) - 1)
        right_rec = max(1, left_rec - host_delta + 1)
        if hit and entry.get("mode") == "cigar_i" and host_delta == 0:
            tsd_bp, tsd_side = _infer_cigar_tsd(ins_seq, left_tail, right_head, hit)
            if tsd_bp > 0:
                host_delta = tsd_bp
                if tsd_side == "R":
                    right_rec = max(1, left_rec - host_delta + 1)
                elif tsd_side == "L":
                    left_rec = right_rec + host_delta - 1
        if paired_sc:
            p1, p2 = int(entry["pos"]), int(paired_sc["pos"])
            left_rec, right_rec = min(p1, p2), max(p1, p2)
            host_delta = right_rec - left_rec
            observed_tsd_bp = 0
        else:
            observed_tsd_bp = (left_rec - right_rec + 1) if entry.get("mode") in ("cigar_i", "sa_split") else 0
        entry["host_delta"] = host_delta
        entry["observed_tsd_bp"] = observed_tsd_bp
        entry["meth"]["host_delta"] = host_delta
        persisted_calls.append(entry)
        if hit and not hit["target"].startswith("HUMAN_SELF|"):
            tgt = _normalize_lr_target(hit["target"])
            entry["meth"]["target"] = tgt
            d_start, d_end = int(hit.get("tstart", 1)), int(hit.get("tend", entry["ins_len"]))
            qs, qe = hit.get("qstart"), hit.get("qend")
            q_fwd = (qs <= qe) if (isinstance(qs, int) and isinstance(qe, int)) else True
            orient = "+" if (q_fwd == (d_start <= d_end)) else "-"
            d_left, d_right = (d_start, d_end) if q_fwd else (d_end, d_start)
            n_sp = entry["meth"]["n_span"]
            n_mol = max(n_sp, len(entry.get("lr_read_ids") or ())) if paired_sc else n_sp
            reach = [entry["meth"]["min_flank"], entry["ins_len"]]
            mode = entry.get("mode")
            if mode == "soft_clip" and paired_sc:
                clip_side = entry["meth"].get("clip_side") or "L"
                p_side = paired_sc.get("side") or ("R" if clip_side == "L" else "L")
                p_len = int(paired_sc.get("ins_len") or 0)
                p_sp = int(paired_sc.get("n_span") or n_sp)
                p_flank = int(paired_sc.get("min_flank") or entry["meth"]["min_flank"])
                p_hit = paired_sc.get("classification") or {}
                bps = [{
                    "recipient": int(entry["pos"]), "flank": clip_side, "orientation": orient,
                    "donor_chrom": tgt, "donor": d_left if clip_side == "L" else d_right,
                    "reads": n_sp, "split": n_sp, "clipped": 0,
                    "fragments": n_sp, "microhomology": 0, "reach": reach,
                }]
                if p_hit.get("target") and not str(p_hit["target"]).startswith("HUMAN_SELF|"):
                    p_tgt = _normalize_lr_target(p_hit["target"])
                    pd_s, pd_e = int(p_hit.get("tstart", 1)), int(p_hit.get("tend", p_len or entry["ins_len"]))
                    pqs, pqe = p_hit.get("qstart"), p_hit.get("qend")
                    pq_fwd = (pqs <= pqe) if (isinstance(pqs, int) and isinstance(pqe, int)) else True
                    p_orient = "+" if (pq_fwd == (pd_s <= pd_e)) else "-"
                    pd_l, pd_r = (pd_s, pd_e) if pq_fwd else (pd_e, pd_s)
                    bps.append({
                        "recipient": int(paired_sc["pos"]), "flank": p_side, "orientation": p_orient,
                        "donor_chrom": p_tgt, "donor": pd_l if p_side == "L" else pd_r,
                        "reads": p_sp, "split": p_sp, "clipped": 0,
                        "fragments": p_sp, "microhomology": 0, "reach": [p_flank, p_len],
                    })
            elif mode == "soft_clip":
                clip_side = entry["meth"].get("clip_side") or "L"
                bps = [{
                    "recipient": int(entry["pos"]), "flank": clip_side, "orientation": orient,
                    "donor_chrom": tgt, "donor": d_left if clip_side == "L" else d_right,
                    "reads": n_sp, "split": n_sp, "clipped": 0,
                    "fragments": n_sp, "microhomology": 0, "reach": reach,
                }]
            elif mode == "sa_complex" and (
                entry["meth"].get("sv_type") in ("translocation", "inversion")
                or abs(host_delta) > 25_000
                or (entry["chr"] in ("chrM", "MT") and abs(host_delta) > 2_000)
            ):
                flank = entry["meth"].get("clip_side") or "L"
                donor_pos = d_left if flank == "L" else d_right
                left_rec = right_rec = int(entry["pos"])
                bps = [{
                    "recipient": left_rec, "flank": flank, "orientation": orient,
                    "donor_chrom": tgt, "donor": donor_pos,
                    "reads": n_sp, "split": n_sp, "clipped": 0,
                    "fragments": n_sp, "microhomology": 0, "reach": reach,
                }]
            else:
                bps = [
                    {
                        "recipient": left_rec, "flank": "L", "orientation": orient,
                        "donor_chrom": tgt, "donor": d_left, "reads": n_sp, "split": n_sp, "clipped": 0,
                        "fragments": n_sp, "microhomology": 0, "reach": reach,
                    },
                    {
                        "recipient": right_rec, "flank": "R", "orientation": orient,
                        "donor_chrom": tgt, "donor": d_right, "reads": n_sp, "split": n_sp, "clipped": 0,
                        "fragments": n_sp, "microhomology": 0, "reach": reach,
                    },
                ]
            standalone_loci.append({
                "id": idx,
                "sample": sample,
                "key": f"{sample}:lr{idx}",
                "chr": entry["chr"],
                "start": max(1, min(left_rec, right_rec) - 50),
                "stop": max(left_rec, right_rec) + 50,
                "reads": n_mol,
                "pairs": n_mol,
                "fragments": n_mol,
                "types": ["longread"],
                "kinds": {"longread": n_mol},
                "split": n_mol,
                "discordant": 0,
                "shared": 0,
                "unique": n_mol,
                "viruses": {tgt: n_mol},
                "donor": [min(d_start, d_end), max(d_start, d_end)],
                "score": float(5 * n_mol),
                "confidence": "high" if n_mol >= 2 else "medium",
                "observed_tsd_bp": observed_tsd_bp,
                "breakpoints": bps,
                "detail": [],
                "source": "longread",
                "meth": entry["meth"],
                "long_reads": entry["long_reads"],
                **({"lr_read_ids": entry["lr_read_ids"]} if entry.get("lr_read_ids") else {}),
            })

    # by_transfer is built only after classification: with MMseqs2 active, HUMAN_SELF| and unclassified inserts never
    # reach short-read transfers; every entry names its own long-read sample so rerank can refuse cross-sample attachment.
    for entry in calls:
        hit = entry.get("classification")
        if mmseqs_active and (not hit or str(hit.get("target") or "").startswith("HUMAN_SELF|") or not hit.get("target")):
            continue
        val = {"lr_sample": sample, "meth": entry["meth"], "long_reads": entry["long_reads"]}
        if hit and hit.get("target"):
            val["target"] = _normalize_lr_target(hit["target"])
        if "hic" in entry:
            val["hic"] = entry["hic"]
        by_transfer[f"{entry['chr']}:{entry['pos']}"] = val

    truth_sites = _load_mei_truth_bed(mei_truth_bed) if mei_truth_bed else {}
    mei_recall = _compute_mei_recall(calls, truth_sites) if truth_sites else None
    if mmseqs_active:
        calls = persisted_calls
        regions = [[loc["chr"], max(1, int(loc["start"]) - 500), int(loc["stop"]) + 500] for loc in standalone_loci]

    span_factor = round(total_span_bp / total_q20_bp, 4) if total_q20_bp > 0 else 0.0
    mean_q20_read_len = round(total_q20_bp / n_q20_reads, 1) if n_q20_reads > 0 else 0.0
    # HiFi single-molecule diploid cell-genomes scaled by insert-spanning geometry factor;
    # ONT stays strictly 0.0 until duplex BAMs or calibrated simplex calling exist.
    n_eff_lr = compute_n_eff_lr(total_span_bp, platform=platform)
    summary = {
        "platform": platform,
        "modbase_available": modbase_seen,
        "n_q20_reads": n_q20_reads,
        "total_q20_bp": total_q20_bp,
        "n_eff_lr": n_eff_lr,
        "span_geometry_factor": span_factor,
        "mean_q20_read_len": mean_q20_read_len,
        "germline_mei_recall": mei_recall,
        "human_te_somatic_k": cls_summary["human_te_somatic_k"],
        "germline_mei_hits": cls_summary["germline_mei_hits"],
        "neg_ctrl_k": cls_summary["neg_ctrl_k"],
    }
    if mmseqs_active:
        summary["human_self_calls"] = n_human_self_calls
        summary["unclassified_calls"] = n_unclassified_calls
    if drop_reasons:
        summary["drop_reasons"] = drop_reasons
    if donor_screen_enabled:
        summary["donor_prescreen"] = Path(donor_fa).name
        summary["donor_screen_candidates"] = n_cand_fa
        summary["donor_screen_unmapped"] = donor_screen_unmapped
    if on_progress is not None:
        try:
            on_progress(100.0, "calling complete")
        except Exception:
            pass
    out = {"sample": sample, "calls": calls, "by_transfer": by_transfer, "regions": regions, "standalone_loci": standalone_loci, "summary": summary}
    if donor_unmapped_qnames:
        out["donor_unmapped_qnames"] = donor_unmapped_qnames
    return out


def slice_roi_bam(in_bam, out_bam, regions, pad=5000, extra_qnames=None):
    """Extracts only candidate ROI windows (and optional unmapped donor read names) into a compact sorted/indexed BAM for `D:\\wallaby_archive`."""
    import pysam

    out_path = Path(out_bam)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_unsorted = out_path.with_suffix(".unsorted.tmp.bam")
    sorted_tmp = out_path.with_suffix(".sorted.tmp.bam")
    seen = set()
    want_q = set(extra_qnames) if extra_qnames else set()
    try:
        with pysam.AlignmentFile(str(in_bam), "rb") as src:
            # Clamp & merge overlapping intervals per chromosome; skip invalid/empty windows
            by_chrom = defaultdict(list)
            for chrom, start, end in regions:
                if chrom not in src.references:
                    continue
                chrom_len = src.get_reference_length(chrom)
                s0 = max(0, int(start) - pad)
                e0 = min(chrom_len, int(end) + pad)
                if s0 >= e0:
                    continue
                by_chrom[chrom].append((s0, e0))
            with pysam.AlignmentFile(str(tmp_unsorted), "wb", template=src) as dst:
                for chrom, ivs in by_chrom.items():
                    ivs.sort()
                    merged = [ivs[0]]
                    for s0, e0 in ivs[1:]:
                        ps, pe = merged[-1]
                        if s0 <= pe:
                            merged[-1] = (ps, max(pe, e0))
                        else:
                            merged.append((s0, e0))
                    for s0, e0 in merged:
                        for rec in src.fetch(chrom, s0, e0):
                            rk = (rec.query_name, rec.reference_start, rec.flag)
                            if rk in seen:
                                continue
                            seen.add(rk)
                            dst.write(rec)
                if want_q:
                    try:
                        for rec in src.fetch("*"):
                            if rec.query_name in want_q:
                                rk = (rec.query_name, rec.reference_start, rec.flag)
                                if rk not in seen:
                                    seen.add(rk)
                                    dst.write(rec)
                    except (ValueError, OSError):
                        pass
        pysam.sort("-o", str(sorted_tmp), str(tmp_unsorted))
        sorted_tmp.replace(out_path)
        pysam.index(str(out_path))
    finally:
        tmp_unsorted.unlink(missing_ok=True)
        sorted_tmp.unlink(missing_ok=True)
    return out_path
