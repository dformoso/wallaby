"""Checks what is asked of the archive, without asking it: the file lists it gives, and the checks of its files."""
import asyncio
import urllib.error
from pathlib import Path

import pytest

from wallaby import fetch

REAL_SLEEP = asyncio.sleep  # the pauses between asks are skipped in these tests; the patched name would call itself
REPORT = ("run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\n"
          "SRR1\tftp.x/vol1/SRR1/SRR1.fastq.gz;ftp.x/vol1/SRR1/SRR1_1.fastq.gz;ftp.x/vol1/SRR1/SRR1_2.fastq.gz\ta;b;c\t10;20;30\n")


def test_the_pair_is_taken_from_a_list_that_also_holds_the_unpaired_reads():
    assert fetch.parse_report(REPORT, "SRR1") == [("https://ftp.x/vol1/SRR1/SRR1_1.fastq.gz", "b", 20), ("https://ftp.x/vol1/SRR1/SRR1_2.fastq.gz", "c", 30)]


def test_a_run_without_a_pair_or_with_another_name_has_no_files():
    single = "run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\nSRR1\tftp.x/SRR1.fastq.gz\ta\t10\n"
    assert fetch.parse_report(single, "SRR1") == [] and fetch.parse_report(REPORT, "SRR2") == [] and fetch.parse_report("", "SRR1") == []


def test_a_busy_archive_is_asked_again_and_a_missing_file_is_not(monkeypatch):
    answers = iter([(403, 0), (200, 20)])
    monkeypatch.setattr(fetch, "head", lambda url, timeout=30: next(answers))
    monkeypatch.setattr(fetch.asyncio, "sleep", lambda seconds: REAL_SLEEP(0))
    assert asyncio.run(fetch.check_file("https://x/f", 20)) is None
    calls = []
    monkeypatch.setattr(fetch, "head", lambda url, timeout=30: calls.append(1) or (404, 0))
    assert "404" in asyncio.run(fetch.check_file("https://x/f", 20)) and len(calls) == 1


def test_a_file_of_another_size_is_reported_with_both_sizes(monkeypatch):
    monkeypatch.setattr(fetch, "head", lambda url, timeout=30: (200, 21))
    problem = asyncio.run(fetch.check_file("https://x/f", 20))
    assert "21" in problem and "20" in problem


def test_a_timeout_is_tried_three_times_then_reported(monkeypatch):
    calls = []

    def timeout(url, timeout=30):
        calls.append(1)
        raise TimeoutError("timed out")

    monkeypatch.setattr(fetch, "head", timeout)
    monkeypatch.setattr(fetch.asyncio, "sleep", lambda seconds: REAL_SLEEP(0))
    assert asyncio.run(fetch.check_file("https://x/f", 20)) == "timed out" and len(calls) == 3


def test_transient_errors_are_told_from_wrong_requests():
    import urllib.error
    assert fetch.transient(urllib.error.HTTPError("u", 503, "m", {}, None)) and fetch.transient(TimeoutError())
    assert not fetch.transient(urllib.error.HTTPError("u", 404, "m", {}, None))


def fake_tools(monkeypatch, made=None, unpaired=False):
    """Stands in for aria2c, vdb-validate, fasterq-dump and pigz: records each command and leaves the files they would leave."""
    seen = made if made is not None else []

    async def fake(command, folder):
        seen.append(command)
        folder = Path(folder)
        if command[0] == "aria2c":
            out_file = folder / command[command.index("-o") + 1]
            out_file.write_text("sra")
            Path(f"{out_file}.aria2").unlink(missing_ok=True)
        elif command[0] == "fasterq-dump":
            accession = Path(command[1]).stem
            (folder / "temporary").mkdir(exist_ok=True)
            (folder / "temporary" / "part").write_text("temporary")
            for name in ([f"{accession}.fastq"] if unpaired else [f"{accession}_1.fastq", f"{accession}_2.fastq", f"{accession}.fastq"]):
                (folder / name).write_text("@x/1\nA\n+\nI\n")
        elif command[0] == "pigz":
            target = Path(command[-1])
            target.with_name(target.name + ".gz").write_bytes(b"gz")
            target.unlink()

    async def no_size(accession):
        return 0  # the size of the file in NCBI's copy is not asked

    monkeypatch.setattr(fetch, "run", fake)
    monkeypatch.setattr(fetch, "sra_bytes", no_size)
    return seen


def test_an_sra_file_that_is_there_whole_is_not_fetched_again_and_one_that_is_not_is_carried_on(tmp_path, monkeypatch):
    seen = fake_tools(monkeypatch)

    async def size(accession):
        return 3

    monkeypatch.setattr(fetch, "sra_bytes", size)
    folder = tmp_path / "reads"
    folder.mkdir()
    (folder / "SRR5.sra").write_text("sra")  # three bytes: the whole file, as it was fetched ahead of the run
    assert asyncio.run(fetch.download_sra("SRR5", folder, validate=False)) == folder / "SRR5.sra"
    assert seen == []  # nothing was fetched and nothing was validated
    (folder / "SRR5.sra.aria2").write_text("control")  # aria2 has not finished: it carries on where it stopped
    asyncio.run(fetch.download_sra("SRR5", folder, validate=True))
    assert [command[0] for command in seen] == ["aria2c", "vdb-validate"]
    (folder / "SRR5.sra").write_text("sr")  # a file of another size than the archive's is fetched again
    (folder / "SRR5.sra.aria2").unlink(missing_ok=True)
    seen.clear()
    asyncio.run(fetch.download_sra("SRR5", folder, validate=False))
    assert [command[0] for command in seen] == ["aria2c"]


def test_a_run_is_fetched_as_an_sra_file_converted_and_compressed(tmp_path, monkeypatch):
    seen = fake_tools(monkeypatch)
    mates = asyncio.run(fetch.fetch_run_sra("SRR1", tmp_path / "reads", threads=4))
    assert [each.name for each in mates] == ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"] and all(each.exists() for each in mates)
    assert [command[0] for command in seen] == ["aria2c", "vdb-validate", "fasterq-dump", "pigz", "pigz"]
    assert [url for url in seen[0] if url.startswith("https://")] == [url.format("SRR1") for url in fetch.SRA]  # four names of one bucket: 32 pieces
    assert seen[0][seen[0].index("-x") + 1] == "8"
    assert seen[0][seen[0].index("-s") + 1] == "32"
    assert "--disable-ipv6=true" in seen[0]
    assert "--disable-ipv6=true" in fetch.aria_command("https://x/a.fq.gz", tmp_path)
    assert "--bufsize" not in seen[2] and "--curcache" not in seen[2]  # larger buffers made fasterq-dump 25 times slower
    left = sorted(each.name for each in (tmp_path / "reads").iterdir())
    assert left == ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"]  # the SRA file, the temporary parts, the plain text and the unpaired reads are gone


def test_a_run_that_is_not_paired_is_refused_with_what_was_made(tmp_path, monkeypatch):
    fake_tools(monkeypatch, unpaired=True)
    with pytest.raises(RuntimeError, match="not a paired run"):
        asyncio.run(fetch.fetch_run_sra("SRR2", tmp_path / "reads"))


def test_the_european_archive_is_slow_when_one_connection_gets_under_a_megabyte_and_a_half(monkeypatch):
    monkeypatch.setattr(fetch, "probe", lambda url, size: 100_000.0)
    assert asyncio.run(fetch.ena_is_slow([("https://example.org/a_1.fastq.gz", "x", 10**9)]))
    monkeypatch.setattr(fetch, "probe", lambda url, size: 9_000_000.0)
    assert not asyncio.run(fetch.ena_is_slow([("https://example.org/a_1.fastq.gz", "x", 10**9)]))


def test_the_size_of_an_sra_file_is_asked_with_head_and_is_zero_when_there_is_none(monkeypatch):
    monkeypatch.setattr(fetch, "head", lambda url, timeout=30: (200, 5_000_000))
    assert asyncio.run(fetch.sra_bytes("SRR3")) == 5_000_000

    def missing(url, timeout=30):
        raise urllib.error.HTTPError(url, 404, "not found", {}, None)

    monkeypatch.setattr(fetch, "head", missing)
    assert asyncio.run(fetch.sra_bytes("SRR4")) == 0


def test_download_limit_file_and_command_rewriting(tmp_path, monkeypatch):
    limit_file = tmp_path / ".download_limit_kbps"
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_FILES", (limit_file,))
    assert fetch._download_limit_kbps() is None
    assert fetch._download_limit_args() == []
    limit_file.write_text("0\n", encoding="utf-8")
    assert fetch._download_limit_kbps() is None
    limit_file.write_text("abc\n", encoding="utf-8")
    assert fetch._download_limit_kbps() is None
    limit_file.write_text("1041\n", encoding="utf-8")
    assert fetch._download_limit_kbps() == 1041
    assert fetch._download_limit_args() == ["--max-overall-download-limit", "1041K"]
    assert fetch._download_limit_args(None) == []

    base = ["aria2c", "-x", "16", "-s", "64", "-k", "8M", "--continue=true", "-d", "/tmp/d", "-o", "a.sra", "https://x/a.sra"]
    capped = fetch._with_download_limit(base, 1041)
    assert capped[capped.index("-x") + 1] == "4"
    assert capped[capped.index("-s") + 1] == "8"
    assert capped[capped.index("-k") + 1] == "8M"
    assert capped[capped.index("--max-overall-download-limit") + 1] == "1041K"
    assert capped.index("--max-overall-download-limit") < capped.index("-d")

    uncapped = fetch._with_download_limit([*capped[:7], "--max-overall-download-limit=500K", *capped[7:]], None)
    assert "--max-overall-download-limit" not in uncapped
    assert not any(tok.startswith("--max-overall-download-limit=") for tok in uncapped)
    base_uncapped = fetch._with_download_limit(base, None)
    assert base_uncapped[base_uncapped.index("-x") + 1] == "16"
    assert base_uncapped[base_uncapped.index("-s") + 1] == "64"


def test_run_restarts_aria2c_when_download_limit_changes(tmp_path, monkeypatch):
    limit_file = tmp_path / ".download_limit_kbps"
    limit_file.write_text("1041\n", encoding="utf-8")
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_FILES", (limit_file,))
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_POLL_S", 0.05)

    calls = []

    class FakeProc:
        def __init__(self, idx, cmd):
            self.idx = idx
            self.cmd = cmd
            self.terminated = False
            self.killed = False
            self.returncode = None
            self._done = asyncio.Event()

        async def communicate(self):
            if self.idx == 0:
                # Flip the live cap while first download is active, then wait for terminate()
                await REAL_SLEEP(0.08)
                limit_file.unlink()
                await self._done.wait()
                return b"", None
            self.returncode = 0
            return b"", None

        def terminate(self):
            self.terminated = True
            self.returncode = -15
            self._done.set()

        def kill(self):
            self.killed = True
            self.returncode = -9
            self._done.set()

    async def fake_exec(*cmd, cwd=None, stdout=None, stderr=None):
        proc = FakeProc(len(calls), list(cmd))
        calls.append(proc)
        return proc

    monkeypatch.setattr(fetch.asyncio, "create_subprocess_exec", fake_exec)
    cmd = ["aria2c", "-x", "16", "-s", "64", "-k", "8M", "--continue=true", "-d", str(tmp_path), "-o", "a.sra", "https://x/a.sra"]
    asyncio.run(fetch.run(cmd, tmp_path))
    assert len(calls) == 2
    assert calls[0].terminated and not calls[0].killed
    assert "--max-overall-download-limit" in calls[0].cmd
    assert calls[0].cmd[calls[0].cmd.index("--max-overall-download-limit") + 1] == "1041K"
    assert calls[0].cmd[calls[0].cmd.index("-x") + 1] == "4"
    assert "--max-overall-download-limit" not in calls[1].cmd
    assert calls[1].cmd[calls[1].cmd.index("-x") + 1] == "16"
    assert calls[1].cmd[calls[1].cmd.index("-s") + 1] == "64"


def test_parse_report_handles_empty_fastq_bytes():
    rep = ("run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\n"
           "SRR1\tftp.x/SRR1_1.fastq.gz;ftp.x/SRR1_2.fastq.gz\ta;b\t;123\n")
    assert fetch.parse_report(rep, "SRR1") == [
        ("https://ftp.x/SRR1_1.fastq.gz", "a", 0),
        ("https://ftp.x/SRR1_2.fastq.gz", "b", 123),
    ]


def test_run_retries_transient_aria2c_exit_and_fails_fast_on_non_transient(tmp_path, monkeypatch):
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_FILES", (tmp_path / "missing_limit",))
    monkeypatch.setattr(fetch, "ARIA_RETRY_WAIT_S", 0.0)
    monkeypatch.setattr(fetch.asyncio, "sleep", lambda seconds: REAL_SLEEP(0))

    def make_exec(codes):
        seen = []

        class FakeProc:
            def __init__(self, code):
                self.returncode = code

            async def communicate(self):
                return f"exit {self.returncode}".encode(), None

        async def fake_exec(*cmd, cwd=None, stdout=None, stderr=None):
            seen.append(list(cmd))
            return FakeProc(codes[len(seen) - 1])

        return fake_exec, seen

    exec_ok, seen_ok = make_exec([1, 1, 0])
    monkeypatch.setattr(fetch.asyncio, "create_subprocess_exec", exec_ok)
    cmd = ["aria2c", "-x", "4", "-s", "8", "--continue=true", "-d", str(tmp_path), "-o", "SRR1.sra", "https://x/SRR1.sra"]
    asyncio.run(fetch.run(cmd, tmp_path))
    assert len(seen_ok) == 3

    exec_404, seen_404 = make_exec([3])
    monkeypatch.setattr(fetch.asyncio, "create_subprocess_exec", exec_404)
    with pytest.raises(RuntimeError, match="exit 3"):
        asyncio.run(fetch.run(cmd, tmp_path))
    assert len(seen_404) == 1


def test_run_steps_down_aria2c_connections_on_retries(tmp_path, monkeypatch):
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_FILES", (tmp_path / "missing_limit",))
    monkeypatch.setattr(fetch, "ARIA_RETRY_WAIT_S", 0.0)
    monkeypatch.setattr(fetch.asyncio, "sleep", lambda seconds: REAL_SLEEP(0))

    base = ["aria2c", "-x", "16", "-s", "64", "--continue=true", "-d", str(tmp_path), "-o", "SRR2.sra", "https://x/SRR2.sra"]
    capped2 = fetch._with_download_limit(base, 1041, max_conn=2)
    assert (capped2[capped2.index("-x") + 1], capped2[capped2.index("-s") + 1]) == ("2", "2")
    capped1 = fetch._with_download_limit(base, None, max_conn=1)
    assert (capped1[capped1.index("-x") + 1], capped1[capped1.index("-s") + 1]) == ("1", "1")

    seen = []
    codes = [1, 1, 1, 1, 1, 0]

    class FakeProc:
        def __init__(self, code):
            self.returncode = code

        async def communicate(self):
            return f"exit {self.returncode}".encode(), None

    async def fake_exec(*cmd, cwd=None, stdout=None, stderr=None):
        seen.append(list(cmd))
        return FakeProc(codes[len(seen) - 1])

    monkeypatch.setattr(fetch.asyncio, "create_subprocess_exec", fake_exec)
    asyncio.run(fetch.run(base, tmp_path))
    pairs = [(c[c.index("-x") + 1], c[c.index("-s") + 1]) for c in seen]
    assert pairs == [("16", "64"), ("16", "64"), ("2", "2"), ("2", "2"), ("1", "1"), ("1", "1")]


def test_l8_6_space_hold_cancellation_fetch_reap_and_urlopen_context(tmp_path, monkeypatch):
    from wallaby.scheduler import Space

    # 1. Cancelling a waiter inside Space.hold() auto-skips its turn so later turns never deadlock
    async def check_space():
        space = Space(gigabytes=10, samples=1)
        got_turn2 = asyncio.Event()

        async def waiter(turn):
            async with space.hold(turn, 5):
                if turn == 2:
                    got_turn2.set()

        t1 = asyncio.create_task(waiter(1))
        t2 = asyncio.create_task(waiter(2))
        await REAL_SLEEP(0.02)
        t1.cancel()
        with pytest.raises(asyncio.CancelledError):
            await t1
        await space.skip(0)
        await asyncio.wait_for(t2, timeout=2.0)
        assert got_turn2.is_set()

    asyncio.run(check_space())

    # 2. Cancelling fetch.run() terminates and reaps the child process cleanly (both non-aria2c and aria2c)
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_FILES", (tmp_path / "missing_limit",))
    monkeypatch.setattr(fetch, "DOWNLOAD_LIMIT_POLL_S", 0.05)

    for cmd in (["fasterq-dump", "SRR1"], ["aria2c", "-x", "4", "-s", "4", "-d", str(tmp_path), "-o", "a.sra", "https://x/a.sra"]):
        procs = []

        class HangingProc:
            def __init__(self):
                self.returncode = None
                self.terminated = False
                self.waited = False
                self._done = asyncio.Event()

            async def communicate(self):
                await self._done.wait()
                return b"", None

            async def wait(self):
                await self._done.wait()
                self.waited = True
                return self.returncode

            def terminate(self):
                self.terminated = True
                self.returncode = -15
                self._done.set()

            def kill(self):
                self.returncode = -9
                self._done.set()

        async def fake_exec(*_c, cwd=None, stdout=None, stderr=None):
            p = HangingProc()
            procs.append(p)
            return p

        monkeypatch.setattr(fetch.asyncio, "create_subprocess_exec", fake_exec)

        async def cancel_run():
            task = asyncio.create_task(fetch.run(cmd, tmp_path))
            await REAL_SLEEP(0.03)
            task.cancel()
            with pytest.raises(asyncio.CancelledError):
                await task

        asyncio.run(cancel_run())
        assert len(procs) == 1 and procs[0].terminated and procs[0].returncode == -15

    # 3. file_report closes urlopen via context manager
    closed = []

    class FakeResp:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            closed.append(True)

        def read(self):
            return b"run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\nSRR1\tftp.x/SRR1_1.fastq.gz;ftp.x/SRR1_2.fastq.gz\tm1;m2\t10;20\n"

    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **kw: FakeResp())
    got = asyncio.run(fetch.file_report("SRR1"))
    assert len(got) == 2 and closed == [True]



def test_fetch_run_downloads_ena_mates_sequentially(tmp_path, monkeypatch):
    active = 0
    max_active = 0
    conns = []
    order = []

    async def fake_fetch_file(url, md5, size, folder, connections):
        nonlocal active, max_active
        active += 1
        max_active = max(max_active, active)
        conns.append(connections)
        order.append(url.rsplit("/", 1)[1])
        await REAL_SLEEP(0.02)
        active -= 1
        return Path(folder) / url.rsplit("/", 1)[1]

    monkeypatch.setattr(fetch, "fetch_file", fake_fetch_file)
    files = [("https://ftp.sra.ebi.ac.uk/SRR9_1.fastq.gz", "a", 10), ("https://ftp.sra.ebi.ac.uk/SRR9_2.fastq.gz", "b", 12)]
    m1, m2 = asyncio.run(fetch.fetch_run("SRR9", tmp_path, connections=16, files=files))
    assert (m1.name, m2.name) == ("SRR9_1.fastq.gz", "SRR9_2.fastq.gz")
    assert order == ["SRR9_1.fastq.gz", "SRR9_2.fastq.gz"]
    assert max_active == 1
    assert conns == [4, 4]

    conns.clear()
    asyncio.run(fetch.fetch_run("SRR9", tmp_path, connections=2, files=files))
    assert conns == [2, 2]


def test_l10_11_fetch_file_allows_blank_md5_and_zero_size(tmp_path, monkeypatch):
    seen = []

    async def fake_run(cmd, folder):
        seen.append(cmd)
        (Path(folder) / "test.bam").write_bytes(b"BAMDATA12345")

    monkeypatch.setattr(fetch, "run", fake_run)
    # 1. Existing valid file with blank md5 and matching size must NOT be unlinked or re-downloaded
    p = tmp_path / "test.bam"
    p.write_bytes(b"BAMDATA12345")
    got = asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/test.bam", "", 12, tmp_path, 4))
    assert got == p and p.exists() and seen == []

    # 2. Blank md5 AND size == 0 keeps non-empty file without unlinking
    got2 = asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/test.bam", "", 0, tmp_path, 4))
    assert got2 == p and p.exists() and seen == []

    # 3. Missing file with blank md5 and size == 0 downloads once and succeeds
    p.unlink()
    got3 = asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/test.bam", "", 0, tmp_path, 4))
    assert got3 == p and p.exists() and len(seen) == 1

    # 4. Non-empty wrong md5 still triggers re-download and raises after 2 failures
    seen.clear()
    with pytest.raises(RuntimeError, match="checksum"):
        asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/test.bam", "deadbeef", 12, tmp_path, 4))
    assert not p.exists()


def test_h1_sra_complete_and_fetch_longread_ena_connections(tmp_path, monkeypatch):
    from types import SimpleNamespace

    # 1. sra_complete: checks existence, no .aria2, exact size, and non-sparse st_blocks (unlinking sparse fakes)
    folder = tmp_path / "dl"
    folder.mkdir()
    sra = folder / "SRR_H1.sra"
    assert fetch.sra_complete("SRR_H1", folder, expected=10) is False
    sra.write_bytes(b"0123456789")
    assert fetch.sra_complete("SRR_H1", folder, expected=0) is False
    assert fetch.sra_complete("SRR_H1", folder, expected=9) is False
    assert fetch.sra_complete("SRR_H1", folder, expected=10) is True
    ctrl = folder / "SRR_H1.sra.aria2"
    ctrl.write_bytes(b"c")
    assert fetch.sra_complete("SRR_H1", folder, expected=10) is False
    ctrl.unlink()

    # Sparse placeholder (st_size matches expected, but st_blocks * 512 < expected * 0.99) -> unlinked & False
    orig_stat = Path.stat
    def fake_sparse_stat(self, *a, **kw):
        if self == sra:
            return SimpleNamespace(st_size=10_000_000, st_blocks=16)
        return orig_stat(self, *a, **kw)
    monkeypatch.setattr(Path, "stat", fake_sparse_stat)
    assert fetch.sra_complete("SRR_H1", folder, expected=10_000_000) is False
    assert not sra.exists()
    monkeypatch.undo()

    # 2. fetch_longread ENA fallback passes max(1, connections) without min(4, ...) clamp
    got_conns = []
    async def no_sra(_acc):
        return 0
    async def fake_ena(_acc):
        return [("https://ftp.sra.ebi.ac.uk/SRR_LR.bam", "", 100)]
    async def spy_fetch_file(url, md5, size, dest, conns):
        got_conns.append(conns)
        p = Path(dest) / "SRR_LR.bam"
        p.write_bytes(b"bam")
        return p
    monkeypatch.setattr(fetch, "sra_bytes", no_sra)
    monkeypatch.setattr(fetch, "file_report_any", fake_ena)
    monkeypatch.setattr(fetch, "fetch_file", spy_fetch_file)
    asyncio.run(fetch.fetch_longread("SRR_LR", tmp_path / "lr", connections=8))
    assert got_conns == [8]

    # 3. 0-byte stale local .sra (no .aria2) with sra_bytes==0 is unlinked and falls through to ENA
    stale_dir = tmp_path / "lr_stale"
    stale_dir.mkdir()
    stale_sra = stale_dir / "ERR_ENA_ONLY.sra"
    stale_sra.write_bytes(b"")
    ena_hits = []
    async def spy_ena_stale(_acc):
        ena_hits.append(_acc)
        return [("https://ftp.sra.ebi.ac.uk/ERR_ENA_ONLY.fastq.gz", "", 42)]
    async def fail_dl_sra(*_args, **_kwargs):
        raise AssertionError("should not invoke download_sra when sra_bytes()==0")
    monkeypatch.setattr(fetch, "download_sra", fail_dl_sra)
    monkeypatch.setattr(fetch, "file_report_any", spy_ena_stale)
    monkeypatch.setattr(fetch, "fetch_file", spy_fetch_file)
    asyncio.run(fetch.fetch_longread("ERR_ENA_ONLY", stale_dir))
    assert ena_hits == ["ERR_ENA_ONLY"]
    assert not stale_sra.exists()

    # 4. Complete non-empty local .sra is reused when sra_bytes()==0 and ENA is empty (both fetch_longread and download_sra)
    monkeypatch.undo()
    complete_dir = tmp_path / "lr_complete"
    complete_dir.mkdir()
    complete_sra = complete_dir / "SRR_VALID.sra"
    complete_sra.write_bytes(b"valid-sra-bytes" * 64)
    async def no_sra_2(_acc):
        return 0
    async def empty_ena(_acc):
        return []
    async def fail_run(*_args, **_kwargs):
        raise AssertionError("should not run aria2c or prefetch on complete local .sra")
    monkeypatch.setattr(fetch, "sra_bytes", no_sra_2)
    monkeypatch.setattr(fetch, "file_report_any", empty_ena)
    monkeypatch.setattr(fetch, "run", fail_run)
    assert asyncio.run(fetch.fetch_longread("SRR_VALID", complete_dir)) == complete_sra
    assert asyncio.run(fetch.download_sra("SRR_VALID", complete_dir, validate=False)) == complete_sra


def test_fetch_file_unlinks_aria2_and_retries_single_stream_on_md5_mismatch(tmp_path, monkeypatch):
    import hashlib
    good_data = b"GOOD_FASTQ_PAYLOAD"
    good_md5 = hashlib.md5(good_data).hexdigest()
    conns_seen = []
    aria2_present_at_retry = []

    async def fake_run(cmd, folder):
        x_val = int(cmd[cmd.index("-x") + 1])
        conns_seen.append(x_val)
        p = Path(folder) / "SRR_MD5_1.fastq.gz"
        ctrl = Path(f"{p}.aria2")
        aria2_present_at_retry.append(ctrl.exists())
        if len(conns_seen) == 1:
            p.write_bytes(b"CORRUPT_FASTQ_DATA")
            ctrl.write_bytes(b"stale-ctrl")
        else:
            p.write_bytes(good_data)
            ctrl.unlink(missing_ok=True)

    monkeypatch.setattr(fetch, "run", fake_run)
    got = asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/SRR_MD5_1.fastq.gz", good_md5, len(good_data), tmp_path, 4))
    assert got.read_bytes() == good_data
    assert conns_seen == [4, 1]
    assert aria2_present_at_retry == [False, False]


def test_download_sra_rechecks_completeness_after_aria2c_exit_zero(tmp_path, monkeypatch):
    async def exp(_acc):
        return 100

    async def fake_trunc(cmd, folder):
        (Path(folder) / "SRR_TRUNC.sra").write_bytes(b"short")

    monkeypatch.setattr(fetch, "sra_bytes", exp)
    monkeypatch.setattr(fetch, "run", fake_trunc)
    with pytest.raises(RuntimeError, match="incomplete, sparse"):
        asyncio.run(fetch.download_sra("SRR_TRUNC", tmp_path, validate=False))


def test_fetch_longread_prefetch_ignores_sidecars_and_sra_bytes_retries(tmp_path, monkeypatch):
    # sra_bytes retries transient TimeoutError before succeeding
    calls = []

    def flaky_head(url, timeout=30):
        calls.append(1)
        if len(calls) == 1:
            raise TimeoutError("hiccup")
        return (200, 12345)

    monkeypatch.setattr(fetch, "head", flaky_head)
    monkeypatch.setattr(fetch.asyncio, "sleep", lambda _s: REAL_SLEEP(0))
    assert asyncio.run(fetch.sra_bytes("SRR_RETRY")) == 12345 and len(calls) == 2

    # fetch_longread prefetch ignores .vdbcache/.xml/logs and picks valid read file only
    async def no_sra(_acc):
        return 0

    async def no_ena(_acc):
        return []

    async def fake_prefetch(cmd, folder):
        sub = Path(folder) / "SRR_PF"
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "AAA.vdbcache").write_bytes(b"cache")
        (sub / "meta.xml").write_text("<x/>")
        (sub / "notes.txt").write_text("log")

    monkeypatch.setattr(fetch, "sra_bytes", no_sra)
    monkeypatch.setattr(fetch, "file_report_any", no_ena)
    monkeypatch.setattr(fetch, "run", fake_prefetch)
    with pytest.raises(RuntimeError, match="no downloadable long-read file"):
        asyncio.run(fetch.fetch_longread("SRR_PF", tmp_path / "pf1"))

    async def fake_prefetch_ok(cmd, folder):
        sub = Path(folder) / "SRR_PF2"
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "AAA.vdbcache").write_bytes(b"cache")
        (sub / "reads.fastq.gz").write_bytes(b"fq")

    monkeypatch.setattr(fetch, "run", fake_prefetch_ok)
    got = asyncio.run(fetch.fetch_longread("SRR_PF2", tmp_path / "pf2"))
    assert got.name == "reads.fastq.gz"


def test_l2_fetch_file_blank_md5_completeness_and_lr_paired_guard(tmp_path, monkeypatch):
    # 1. Blank MD5 with truncated file or lingering .aria2 must fail instead of returning partial file
    async def fake_trunc_with_aria2(cmd, folder):
        p = Path(folder) / "R1.fastq.gz"
        p.write_bytes(b"abc")
        Path(f"{p}.aria2").write_bytes(b"ctrl")

    monkeypatch.setattr(fetch, "run", fake_trunc_with_aria2)
    with pytest.raises(RuntimeError, match="incomplete, sparse"):
        asyncio.run(fetch.fetch_file("https://ftp.sra.ebi.ac.uk/R1.fastq.gz", "", 100, tmp_path, 4))

    # 2. fetch_longread must raise on unexpected multi-file ENA report instead of dropping mate 2
    async def no_sra(_acc):
        return 0

    async def paired_ena(_acc):
        return [
            ("https://ftp.sra.ebi.ac.uk/SRR_P_1.fastq.gz", "", 10),
            ("https://ftp.sra.ebi.ac.uk/SRR_P_2.fastq.gz", "", 12),
        ]

    monkeypatch.setattr(fetch, "sra_bytes", no_sra)
    monkeypatch.setattr(fetch, "file_report_any", paired_ena)
    with pytest.raises(RuntimeError, match="expected a single long-read file"):
        asyncio.run(fetch.fetch_longread("SRR_P", tmp_path / "lr_p"))


def test_l10_fetch_longread_reuses_local_sra_before_ena_and_avoids_dup_head(tmp_path, monkeypatch):
    """L10-S1 / L10-A3: complete non-sparse local .sra wins over ENA fallback when sra_bytes()==0, with <=1 HEAD call."""
    d = tmp_path / "lr_local"
    d.mkdir()
    sra = d / "SRR123.sra"
    sra.write_bytes(b"X" * 4096)
    heads = []

    async def zero_sra(_acc):
        heads.append(_acc)
        return 0

    async def fail_ena(_acc):
        raise AssertionError("file_report_any must not be called when complete local .sra exists")

    async def fail_fetch(*_a, **_kw):
        raise AssertionError("fetch_file must not be called when complete local .sra exists")

    monkeypatch.setattr(fetch, "sra_bytes", zero_sra)
    monkeypatch.setattr(fetch, "file_report_any", fail_ena)
    monkeypatch.setattr(fetch, "fetch_file", fail_fetch)
    assert asyncio.run(fetch.fetch_longread("SRR123", d)) == sra
    assert heads == ["SRR123"]
    # Explicit expected=0 skips HEAD entirely
    heads.clear()
    assert asyncio.run(fetch.fetch_longread("SRR123", d, expected=0)) == sra
    assert heads == []





