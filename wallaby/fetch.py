"""Gets a sample's reads onto local disk.

Runs from the European Nucleotide Archive are downloaded as the gzipped FASTQ it already holds, in several
parallel pieces and checked against its checksums. That avoids converting SRA files to FASTQ here, which
is the slow part of sra-tools. Runs the archive does not hold are fetched with sra-tools instead.
"""
import asyncio
import hashlib
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

# NCBI's open copy of the SRA: four names for the same bucket (aria2 allows 16 connections to each name, and one connection gets about 0.5 MB/s from a far continent)
SRA = ("https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}", "https://s3.amazonaws.com/sra-pub-run-odp/sra/{0}/{0}",
       "https://sra-pub-run-odp.s3.us-east-1.amazonaws.com/sra/{0}/{0}", "https://s3.us-east-1.amazonaws.com/sra-pub-run-odp/sra/{0}/{0}")
SRA_TOOLS = ("aria2c", "vdb-validate", "fasterq-dump", "pigz")
STREAM_TOOLS = ("aria2c", "fastq-dump", "sra-stat")  # to fetch an SRA file and stream it through a scan: no converted copy is ever on disk
SRA_PEAK = 12  # the plain FASTQ and the temporary parts of the conversion take up to this many times the size of the SRA file (3 to 7 times each)
FASTQ = re.compile(r"\.f(?:ast)?q(?:\.gz)?$")
FIRST = re.compile(r"(?:_R1|_1)(?:_001)?\.f(?:ast)?q")
SECOND = re.compile(r"(?:_R2|_2)(?:_001)?\.f(?:ast)?q")
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv")
ENA_ANY = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
           "&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes,submitted_ftp,submitted_md5,submitted_bytes&format=tsv")


def parse_report(text, accession):
    """The paired files of a run from ENA's file report: [(url, md5, bytes)] for _1 and _2, or [] if there are none."""
    lines = [line.split("\t") for line in text.strip().splitlines()]
    if len(lines) < 2:
        return []
    header, row = lines[0], dict(zip(lines[0], lines[1]))
    if row.get("run_accession") != accession or not row.get("fastq_ftp"):
        return []
    files = zip(row["fastq_ftp"].split(";"), row["fastq_md5"].split(";"), row["fastq_bytes"].split(";"))
    mates = {}
    for url, md5, size in files:
        for number in "12":
            if url.endswith(f"_{number}.fastq.gz"):
                mates[number] = ("https://" + url, md5, int(size or 0))
    return [mates["1"], mates["2"]] if len(mates) == 2 else []


def md5_of(path, block=1 << 24):
    digest = hashlib.md5()
    with open(path, "rb") as file:
        while chunk := file.read(block):
            digest.update(chunk)
    return digest.hexdigest()


DOWNLOAD_LIMIT_FILES = (Path("/wallaby/outputs/.download_limit_kbps"), Path("outputs/.download_limit_kbps"))
DOWNLOAD_LIMIT_POLL_S = 5.0
ARIA_TRANSIENT_CODES = frozenset({1, 2, 6, 7, 19, 22, 24, 28, 29})
ARIA_RETRY_ATTEMPTS = 8
ARIA_RETRY_WAIT_S = 15.0
_UNSET = object()


def _download_limit_kbps():
    """Optional live download cap in integer KB/s per aria2c process from outputs/.download_limit_kbps."""
    for candidate in DOWNLOAD_LIMIT_FILES:
        try:
            raw = candidate.read_text(encoding="utf-8").strip()
            if raw.isdigit() and int(raw) > 0:
                return int(raw)
        except OSError:
            pass
    return None


def _download_limit_args(limit_kbps=_UNSET):
    """aria2c limit flag for the given (or live file) KB/s cap."""
    limit = _download_limit_kbps() if limit_kbps is _UNSET else limit_kbps
    return ["--max-overall-download-limit", f"{limit}K"] if limit else []


def _with_download_limit(command, limit_kbps, max_conn=None):
    """Copy of an aria2c command with live download limit applied and sockets capped while throttled or retrying."""
    out = []
    i = 0
    n = len(command)
    while i < n:
        tok = command[i]
        if tok == "--max-overall-download-limit":
            i += 2
            continue
        if tok.startswith("--max-overall-download-limit="):
            i += 1
            continue
        if tok in ("-x", "-s") and i + 1 < n and str(command[i + 1]).isdigit():
            cap = int(command[i + 1])
            if limit_kbps:
                cap = min(cap, 4 if tok == "-x" else 8)
            if max_conn is not None:
                cap = min(cap, max_conn)
            out.extend((tok, str(cap)))
            i += 2
            continue
        out.append(tok)
        i += 1
    if limit_kbps:
        flag = _download_limit_args(limit_kbps)
        if "-d" in out:
            at = out.index("-d")
            out[at:at] = flag
        else:
            out.extend(flag)
    return out


def aria_command(url, folder, connections=8):
    """aria2c command for one file, in `connections` pieces. A download that was cut off carries on where it stopped."""
    return ["aria2c", "-x", str(connections), "-s", str(connections), "-k", "8M", "--disable-ipv6=true", "--file-allocation=none",
            "--auto-file-renaming=false", "--allow-overwrite=true", "--continue=true", "--max-tries=10", "--retry-wait=10",
            "--timeout=60", "--connect-timeout=30", "--console-log-level=warn", "--summary-interval=0",
            *_download_limit_args(), "-d", str(folder), "-o", url.rsplit("/", 1)[1], url]


async def _reap_process(process, comm=None):
    """Ensure a child process is terminated and reaped on cancellation or error."""
    if process.returncode is None:
        try:
            process.terminate()
        except ProcessLookupError:
            pass
        try:
            if comm is not None:
                await asyncio.wait_for(asyncio.shield(comm), timeout=5.0)
            else:
                await asyncio.wait_for(process.wait(), timeout=5.0)
        except BaseException:
            try:
                process.kill()
            except ProcessLookupError:
                pass
            try:
                await (comm if comm is not None else process.wait())
            except BaseException:
                pass
    elif comm is not None and not comm.done():
        try:
            await comm
        except BaseException:
            pass


async def run(command, folder):
    if command[0] != "aria2c":
        process = await asyncio.create_subprocess_exec(*command, cwd=folder, stdout=asyncio.subprocess.PIPE,
                                                       stderr=asyncio.subprocess.STDOUT)
        try:
            output, _ = await process.communicate()
        except BaseException:
            await _reap_process(process)
            raise
        if process.returncode:
            raise RuntimeError(f"{command[0]} failed (exit {process.returncode}): {output.decode(errors='replace')[-600:]}")
        return
    attempt = 0
    while True:
        cur = _download_limit_kbps()
        max_conn = 1 if attempt >= 4 else (2 if attempt >= 2 else None)
        cmd = _with_download_limit(command, cur, max_conn=max_conn)
        process = await asyncio.create_subprocess_exec(*cmd, cwd=folder, stdout=asyncio.subprocess.PIPE,
                                                       stderr=asyncio.subprocess.STDOUT)
        comm = asyncio.create_task(process.communicate())
        restarted = False
        try:
            while not comm.done():
                await asyncio.wait({comm}, timeout=DOWNLOAD_LIMIT_POLL_S)
                if not comm.done() and _download_limit_kbps() != cur:
                    process.terminate()
                    try:
                        await asyncio.wait_for(asyncio.shield(comm), timeout=10.0)
                    except asyncio.TimeoutError:
                        process.kill()
                        await comm
                    restarted = True
                    break
        except BaseException:
            await _reap_process(process, comm)
            raise
        if restarted:
            continue
        output, _ = await comm
        if process.returncode:
            if process.returncode in ARIA_TRANSIENT_CODES and attempt + 1 < ARIA_RETRY_ATTEMPTS:
                attempt += 1
                wait_s = min(120.0, ARIA_RETRY_WAIT_S * attempt)
                target = cmd[cmd.index("-o") + 1] if "-o" in cmd and cmd.index("-o") + 1 < len(cmd) else cmd[-1]
                print(f"  aria2c exit {process.returncode} on {target}; resuming (attempt {attempt + 1}/{ARIA_RETRY_ATTEMPTS}) in {wait_s:.0f}s",
                      file=sys.stderr, flush=True)
                await asyncio.sleep(wait_s)
                continue
            exhausted = f" after {attempt + 1} attempts" if attempt else ""
            raise RuntimeError(f"{command[0]} failed (exit {process.returncode}){exhausted}: {output.decode(errors='replace')[-600:]}")
        return


def transient(error):
    """Whether asking again may help: the server or the line failed, rather than the request being wrong."""
    if isinstance(error, urllib.error.HTTPError):
        return error.code >= 500 or error.code == 429
    return isinstance(error, (urllib.error.URLError, TimeoutError, ConnectionError))


LONGREAD_EXTS = (".sra", ".bam", ".cram", ".fastq", ".fq", ".fastq.gz", ".fq.gz")


async def _ena_report(url_template, parser, accession, attempts=4):
    """Fetches and parses an ENA portal TSV file report with transient retry/backoff."""
    def _read_ena():
        with urllib.request.urlopen(url_template.format(accession), timeout=60) as response:
            return response.read().decode()

    for attempt in range(attempts):
        try:
            text = await asyncio.to_thread(_read_ena)
            return parser(text, accession)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            if attempt == attempts - 1 or not transient(error):
                raise
            await asyncio.sleep(2 ** (attempt + 1))


async def file_report(accession, attempts=4):
    """The paired FASTQ files that ENA holds for a run, [(url, md5, bytes)] for mates 1 and 2, or [] if it holds none."""
    return await _ena_report(ENA, parse_report, accession, attempts=attempts)


def head(url, timeout=30):
    """(status, length) of a file on the server, asked for with HEAD so that nothing is downloaded."""
    request = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.status, int(response.headers.get("Content-Length", -1))


async def check_file(url, size, attempts=3):
    """None when the archive serves the file at its listed size, or else what is wrong (HEAD request, nothing downloaded).

    A refusal or a timeout is asked again after a pause, since the archive gives both when it is busy and then gives way.
    """
    problem = ""
    for attempt in range(attempts):
        try:
            status, length = await asyncio.to_thread(head, url)
        except Exception as error:  # a timeout, a reset, a refusal that urllib raises
            problem = str(error) or type(error).__name__
        else:
            if status == 200 and length == size:
                return None
            problem = f"the server answered {status} and {length:,} bytes, the archive lists {size:,}"
            if status not in (403, 408, 429, 500, 502, 503, 504):
                break
        if attempt < attempts - 1:
            await asyncio.sleep(2 * (attempt + 1))
    return problem


async def fetch_file(url, md5, size, folder, connections):
    """One file from ENA, in pieces, checked against its checksum; retries cleanly with 1 stream on MD5 mismatch."""
    path = Path(folder) / url.rsplit("/", 1)[1]
    ctrl = Path(f"{path}.aria2")
    expected = size if size and size > 0 else None
    for attempt in range(3):
        use_conns = connections if attempt == 0 else 1
        if not file_complete(path, expected=expected):
            await run(aria_command(url, folder, use_conns), folder)
        if not file_complete(path, expected=expected):
            if attempt + 1 < 3:
                print(
                    f"  Incomplete/sparse download on {path.name} (attempt {attempt + 1}/3); "
                    f"removing file+.aria2 and retrying single-stream",
                    file=sys.stderr, flush=True,
                )
                path.unlink(missing_ok=True)
                ctrl.unlink(missing_ok=True)
                continue
            raise RuntimeError(
                f"{path.name} is incomplete, sparse, or still has a .aria2 file after download"
                + (f" (expected {expected:,} bytes)" if expected else "")
            )
        if not md5:
            return path
        got = await asyncio.to_thread(md5_of, path)
        if got == md5:
            return path
        sz = path.stat().st_size if path.exists() else 0
        print(
            f"  MD5 mismatch on {path.name} (attempt {attempt + 1}/3, size={sz:,}, expected={md5}, got={got}); "
            f"removing file+.aria2 and retrying single-stream",
            file=sys.stderr, flush=True,
        )
        path.unlink(missing_ok=True)
        ctrl.unlink(missing_ok=True)
        if attempt == 1:
            await asyncio.sleep(10.0)
    raise RuntimeError(f"{path.name} still fails its checksum after 3 attempts")


def parse_report_any(text, accession):
    """Primary downloadable file(s) of a long-read run from ENA: prefers submitted .bam/.cram, else fastq.gz."""
    lines = [line.split("\t") for line in text.strip().splitlines()]
    if len(lines) < 2:
        return []
    row = dict(zip(lines[0], lines[1]))
    if row.get("run_accession") != accession:
        return []

    def _unpack(u_col, m_col, b_col):
        us = [x.strip() for x in (row.get(u_col) or "").split(";") if x.strip()]
        ms = [x.strip() for x in (row.get(m_col) or "").split(";")]
        bs = [x.strip() for x in (row.get(b_col) or "").split(";")]
        out = []
        for i, u in enumerate(us):
            md5 = ms[i] if i < len(ms) else ""
            sz = int(bs[i]) if i < len(bs) and bs[i].isdigit() else 0
            url = u if u.startswith(("http://", "https://")) else f"https://{u}"
            out.append((url, md5, sz))
        return out

    bams = [e for e in _unpack("submitted_ftp", "submitted_md5", "submitted_bytes") if e[0].lower().endswith((".bam", ".cram"))]
    if bams:
        return bams
    fqs = _unpack("fastq_ftp", "fastq_md5", "fastq_bytes")
    return fqs


async def file_report_any(accession, attempts=4):
    """ENA file report preferring submitted BAM/CRAM, else FASTQ (supports single-end long reads)."""
    return await _ena_report(ENA_ANY, parse_report_any, accession, attempts=attempts)


def select_single_ena_file(files, accession):
    """Validates that ENA returned at most one long-read file; returns that `(url, md5, bytes)` tuple or None."""
    if not files:
        return None
    if len(files) > 1:
        names = ", ".join(Path(u).name for u, _, _ in files)
        raise RuntimeError(f"{accession}: expected a single long-read file from ENA, got {len(files)} files ({names})")
    return files[0]


async def fetch_longread(accession, folder, connections=8, expected=None):
    """Downloads a long-read run (preferring NCBI S3 .sra, else ENA BAM/CRAM or FASTQ, else prefetch)."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    sra_path = folder / f"{accession}.sra"
    aria2_path = folder / f"{accession}.sra.aria2"
    if sra_path.exists() and sra_path.stat().st_size == 0 and not aria2_path.exists():
        sra_path.unlink(missing_ok=True)
    if expected is None:
        expected = await sra_bytes(accession)
    if expected > 0:
        return await download_sra(accession, folder, validate=False, expected=expected)
    if file_complete(sra_path, unlink_sparse=False):
        return sra_path
    single = select_single_ena_file(await file_report_any(accession), accession)
    if single is not None:
        url, md5, size = single
        return await fetch_file(url, md5, size, folder, max(1, connections))
    await run(["prefetch", accession, "--max-size", "200G", "-O", str(folder)], folder)
    for cand in (folder / accession / f"{accession}.sra", folder / f"{accession}.sra"):
        if cand.exists() and cand.stat().st_size > 0:
            return cand
    found = sorted(
        p for p in folder.rglob("*")
        if p.is_file() and p.name.lower().endswith(LONGREAD_EXTS) and p.stat().st_size > 0
    )
    if found:
        return found[0]
    raise RuntimeError(f"{accession}: no downloadable long-read file found")


async def fetch_run(accession, folder, connections=8, files=None):
    """(mate 1 path, mate 2 path) of a run, downloaded into `folder`. `files` is ENA's report for it, if already known."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = await file_report(accession) if files is None else files
    if files:  # fetch paired mates sequentially to avoid ENA multi-socket throttling
        mate_conns = min(4, max(2, connections // 2))
        fetched = []
        for url, md5, size in files:
            fetched.append(await fetch_file(url, md5, size, folder, mate_conns))
        return tuple(fetched)
    await run(["prefetch", accession, "--max-size", "200G", "-O", str(folder)], folder)
    await run(["fasterq-dump", "--split-files", "--threads", str(connections), "-O", str(folder), str(folder / accession)],
              folder)
    return folder / f"{accession}_1.fastq", folder / f"{accession}_2.fastq"


def downloaded_bytes(folder):
    """Returns `(completed_bytes, total_bytes_or_0)` for active downloads in `folder`.

    Parses aria2 v1 `.aria2` control bitfields (big-endian: version 2B, ext 4B, infohash_len 4B,
    infohash, piece_len 4B, total_len 8B, upload_len 8B, bitfield_len 4B, bitfield) when present;
    falls back to file `st_size`.
    """
    import struct
    folder = Path(folder)
    if not folder.exists():
        return 0, 0
    done_total = 0
    exp_total = 0
    seen_data = set()
    for ctrl in sorted(folder.glob("*.aria2")):
        data_name = ctrl.name[:-len(".aria2")]
        seen_data.add(data_name)
        try:
            raw = ctrl.read_bytes()
            if len(raw) < 34:
                raise ValueError("short aria2 ctrl")
            off = 6
            ih_len = struct.unpack_from(">I", raw, off)[0]
            off += 4 + ih_len
            if off + 24 > len(raw):
                raise ValueError("truncated aria2 header")
            piece_len = struct.unpack_from(">I", raw, off)[0]
            total_len = struct.unpack_from(">Q", raw, off + 4)[0]
            bf_len = struct.unpack_from(">I", raw, off + 20)[0]
            bf = raw[off + 24:off + 24 + bf_len]
            if total_len > 0 and piece_len > 0 and bf:
                n_pieces = (total_len + piece_len - 1) // piece_len
                done_b = 0
                for pi in range(n_pieces):
                    byte_i = pi >> 3
                    if byte_i >= len(bf):
                        break
                    if bf[byte_i] & (0x80 >> (pi & 7)):
                        p_sz = min(piece_len, total_len - pi * piece_len)
                        done_b += p_sz
                done_total += min(done_b, total_len)
                exp_total += total_len
                continue
        except (OSError, ValueError, struct.error):
            pass
        df = folder / data_name
        if df.exists():
            try:
                done_total += df.stat().st_size
            except OSError:
                pass
    for f in folder.iterdir():
        if f.is_file() and f.name not in seen_data and not f.name.endswith(".aria2"):
            try:
                sz = f.stat().st_size
                done_total += sz
                exp_total += sz
            except OSError:
                pass
    return done_total, exp_total


async def sra_bytes(accession, attempts=3):
    """Bytes of the run's SRA file in NCBI's open copy, or 0 when it has none (HEAD request with transient retry)."""
    url = SRA[0].format(accession)
    for attempt in range(attempts):
        try:
            status, length = await asyncio.to_thread(head, url)
            return length if status == 200 and length > 0 else 0
        except (OSError, urllib.error.URLError, ValueError, TimeoutError) as error:
            if attempt == attempts - 1 or not transient(error):
                return 0
            await asyncio.sleep(2 ** attempt)
    return 0


def sra_usable():
    """Whether the tools that fetch and convert an SRA file are here."""
    return all(shutil.which(each) for each in SRA_TOOLS)


def probe(url, size, seconds=15, patience=20):
    """Bytes a second that one connection gets from the middle of a file, reading for up to `seconds`; 0 when it cannot read at all."""
    start = max(0, size // 2)
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + 32_000_000}"})
    began, got = time.monotonic(), 0
    try:
        with urllib.request.urlopen(request, timeout=patience) as response:
            while time.monotonic() - began < seconds:
                block = response.read(1 << 16)
                if not block:
                    break
                got += len(block)
    except (OSError, urllib.error.URLError, ValueError, TimeoutError):
        pass
    return got / max(1e-3, time.monotonic() - began)


async def ena_is_slow(files, floor=1.5e6):
    """Whether the European archive gives one connection under `floor` bytes a second from here (it gave 100 KB/s to a PC in Australia)."""
    url, _, size = files[0]
    return await asyncio.to_thread(probe, url, size) < floor


@dataclass
class Streamed:
    """An SRA file that is downloaded and waits to be turned into reads as the scan reads them (wallaby.stream), not into files."""
    sra: Path


def stream_usable():
    """Whether the programs that fetch an SRA file and stream it through a scan are here."""
    return all(shutil.which(each) for each in STREAM_TOOLS)


def file_complete(path, expected=None, *, unlink_sparse=True):
    """True when `path` exists, has no `.aria2`, is non-empty, matches `expected` bytes (when >0), and is non-sparse.
    When `unlink_sparse` is True, removes sparse placeholder files whose allocated blocks cover < 99% of size."""
    path = Path(path)
    if not path.exists() or Path(f"{path}.aria2").exists():
        return False
    try:
        st = path.stat()
    except OSError:
        return False
    if st.st_size <= 0:
        return False
    if expected is not None and expected > 0 and st.st_size != expected:
        return False
    blocks = getattr(st, "st_blocks", None)
    check_size = expected if (expected is not None and expected > 0) else st.st_size
    non_sparse = (blocks is None) or (blocks * 512 >= check_size * 0.99)
    if not non_sparse:
        if unlink_sparse:
            path.unlink(missing_ok=True)
        return False
    return True


def sra_complete(accession, folder, expected=None):
    """True when `<folder>/<accession>.sra` exists, has no `.aria2`, matches `expected` bytes, and is non-sparse."""
    if not expected or expected <= 0:
        return False
    return file_complete(Path(folder) / f"{accession}.sra", expected=expected)


async def download_sra(accession, folder, validate=True, expected=None):
    """The SRA file of a run in NCBI's open copy, fetched in 32 pieces into `folder`, and its path. A file that is there whole is not fetched
    again, which is how a download that was cut off, or made ahead of the run, is carried on. `validate` also reads all of it once with
    vdb-validate, which takes about 100 seconds a gigabyte: a scan that converts it (wallaby.stream) checks every block as it reads it instead."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    sra = folder / f"{accession}.sra"
    if expected is None:
        expected = await sra_bytes(accession)
    if not sra_complete(accession, folder, expected=expected) and not (expected == 0 and file_complete(sra, unlink_sparse=False)):
        await run(["aria2c", "-x", "8", "-s", "32", "-k", "8M", "--disable-ipv6=true", "--file-allocation=none", "--auto-file-renaming=false", "--allow-overwrite=true",
                   "--continue=true", "--max-tries=10", "--retry-wait=5", "--timeout=60", "--connect-timeout=30", "--console-log-level=warn",
                   "--summary-interval=0", *_download_limit_args(), "-d", str(folder), "-o", sra.name, *[url.format(accession) for url in SRA]], folder)
        if not file_complete(sra, expected=expected if expected > 0 else None):
            detail = f" (expected {expected:,} bytes)" if expected > 0 else ""
            raise RuntimeError(f"{sra.name} is incomplete, sparse, or still has a .aria2 file after download{detail}")
    if validate:
        await run(["vdb-validate", str(sra)], folder)
    return sra


async def fetch_run_sra(accession, folder, threads=6):
    """(mate 1 path, mate 2 path) of a run, as gzipped FASTQ made from NCBI's SRA file: fetched in 48 pieces, checked, converted and compressed.

    The SRA file is smaller than the FASTQ the European archive holds (a third less) and NCBI's copy is often the faster of the two, but the
    conversion needs room for the plain FASTQ and its temporary parts (SRA_PEAK times the SRA file) until it is done. Read names are
    `ACCESSION.spot/1` and `/2`. A scan that starts with the gate does better to stream the file instead (download_sra and wallaby.stream).
    """
    folder = Path(folder)
    sra = await download_sra(accession, folder)
    temporary = folder / "temporary"
    # the default buffer sizes: asking for larger ones made fasterq-dump 25 times slower
    await run(["fasterq-dump", str(sra), "--split-3", "--skip-technical", "--threads", str(threads), "--mem", "512MB", "-t", str(temporary),
               "-O", str(folder), "--seq-defline", "@$ac.$si/$ri", "--qual-defline", "+", "--force"], folder)
    shutil.rmtree(temporary, ignore_errors=True)
    sra.unlink(missing_ok=True)
    Path(f"{sra}.aria2").unlink(missing_ok=True)
    mates = [folder / f"{accession}_{number}.fastq" for number in (1, 2)]
    if not all(each.exists() for each in mates):
        raise RuntimeError(f"{accession} is not a paired run: the conversion made {sorted(each.name for each in folder.glob('*.fastq'))}")
    (folder / f"{accession}.fastq").unlink(missing_ok=True)  # the reads whose mate is missing
    for each in mates:
        await run(["pigz", "-p", str(threads), "-3", "-f", str(each)], folder)
    return tuple(each.with_name(each.name + ".gz") for each in mates)


async def unpack(archive, folder):
    """(mate 1 path, mate 2 path) from a tar.gz that holds a pair of FASTQ files."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    await run(["tar", "-xzf", str(archive), "-C", str(folder)], folder)
    found = sorted(each for each in folder.rglob("*") if each.is_file() and FASTQ.search(each.name))
    first = [each for each in found if FIRST.search(each.name)]
    second = [each for each in found if SECOND.search(each.name)]
    if len(first) != 1 or len(second) != 1:
        raise RuntimeError(f"{archive} should hold one file for each mate, found {[each.name for each in found]}")
    return first[0], second[0]
