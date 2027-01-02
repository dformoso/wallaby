"""Streams a made-up SRA file through two named pipes (wallaby.stream) and checks that every spot comes out once, in order, and that anything
that goes wrong is caught and leaves nothing behind. fastq-dump and sra-stat are replaced by small programs (tests/fake_sra.py).
"""
import asyncio
import threading
import time

import pytest

import fake_sra
from wallaby import stream
from wallaby.stages import StageError

ACCESSION = "SRRFAKE"


@pytest.fixture
def tools(tmp_path, monkeypatch):
    fake_sra.install(tmp_path / "bin", monkeypatch)
    monkeypatch.setattr(stream, "MIN_SLICE_SPOTS", 10)
    monkeypatch.setattr(stream, "SLICE_BYTES", 100 * (4 * fake_sra.LENGTH + 70))  # a slice of 100 spots: a spot's two reads of LENGTH bases are 2 x 2 x LENGTH bytes of text, and 70 for the names
    monkeypatch.setattr(stream, "SLICE_RETRY_BACKOFF", (0.0, 0.0))
    return tmp_path


def reader(path, sink, delay=0.0):
    """What the gate does with a pipe: reads it to the end."""
    with open(path, "rb") as file:
        while block := file.read(4096 if delay else 1 << 16):
            sink.append(block)
            if delay:
                time.sleep(delay)


def start_readers(feed, delay=0.0):
    sinks = [[], []]
    threads = [threading.Thread(target=reader, args=(feed.mates[number], sinks[number], delay), daemon=True) for number in (0, 1)]
    for each in threads:
        each.start()
    return sinks, threads


async def stream_all(sra, tmp_path, threads=3, delay=0.0, slices=None):
    """Opens a feed, reads both pipes to their end, and returns (feed, texts, counts or the error)."""
    feed = await stream.Feed.open(sra, tmp_path / "feed")
    sinks, readers = start_readers(feed, delay)
    outcome = None
    try:
        await feed.start(threads)
        if slices is not None:
            slices.append(sorted(each.name for each in feed.folder.glob("s*")))
        outcome = await feed.finish()
    except StageError as error:
        outcome = error
        await feed.abort()
    for each in readers:
        await asyncio.to_thread(each.join, 30)
    return feed, [b"".join(each).decode() for each in sinks], outcome


def test_the_slice_plan_covers_the_file_exactly_and_ends_open():
    for spots, bases in ((1, 60), (999, 60_000), (6_370_274, 1_911_082_200), (50_000_000, 15_000_000_000)):
        ranges = stream.plan(spots, bases)
        assert ranges[0][0] == 1 and ranges[-1][1] is None
        for (first, last), (following, _) in zip(ranges, ranges[1:]):
            assert last == following - 1  # no spot is skipped and none is taken twice
        assert ranges[-1][0] <= spots
    sizes = [last - first + 1 for first, last in stream.plan(6_370_274, 1_911_082_200)[:-1]]
    assert 300_000 < sizes[0] < 450_000  # about 250 MB of plain FASTQ for 2 x 150 base reads


def test_every_spot_comes_out_once_in_order_and_the_slices_are_gone(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, singles=[7, 500, 501])
    feed, texts, counts = asyncio.run(stream_all(sra, tools))
    assert counts == {"pairs": 997, "singles": 3, "spots": 1000, "dropped": 0}
    for mate in (1, 2):
        assert texts[mate - 1] == fake_sra.expected(ACCESSION, 1000, mate, skip={7, 500, 501})
    assert not list(feed.folder.glob("s*"))  # every slice was deleted as it went through
    assert len(feed.ranges) >= 8  # it was cut into many slices
    feed.close()
    assert not feed.folder.exists()


def test_a_slice_that_fails_stops_the_stream_and_the_reader_is_told(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, fail_from=450)
    feed, texts, outcome = asyncio.run(stream_all(sra, tools))
    assert isinstance(outcome, StageError) and "fastq-dump failed on spots" in str(outcome) and "cannot decode" in str(outcome)
    assert "fastq-dump failed" in feed.problem()
    for text in texts:  # the pipes carry what came before, then a line that is no record, so that a reader fails and does not take it for the end
        assert stream.POISON.decode() in text
        assert text.endswith(stream.POISON.decode())
    assert not feed.folder.exists() and not feed._processes  # nothing is left: no files, no decoders


def test_fatal_slice_signal_fails_fast_with_exit_code(tools, monkeypatch):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=200)
    real_exec = asyncio.create_subprocess_exec
    calls = {"n": 0}

    class _CrashProc:
        returncode = -11

        async def communicate(self):
            return b"", b""

        def terminate(self):
            pass

        def kill(self):
            pass

    async def crash_exec(*cmd, **kwargs):
        if cmd and cmd[0] == "fastq-dump":
            calls["n"] += 1
            return _CrashProc()
        return await real_exec(*cmd, **kwargs)

    monkeypatch.setattr(asyncio, "create_subprocess_exec", crash_exec)
    feed, _texts, outcome = asyncio.run(stream_all(sra, tools, threads=1))
    assert calls["n"] == 1
    assert isinstance(outcome, StageError) and "exit code -11" in str(outcome)


def test_transient_slice_failure_recovers_on_retry(tools, monkeypatch):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, singles=[7, 500, 501])
    real_exec = asyncio.create_subprocess_exec
    attempts = {"s3": 0}

    class _FailProc:
        returncode = 3

        async def communicate(self):
            return b"", b"RC(rcFS,rcFile,rcReading,rcNoObj,rcUnknown)"

        def terminate(self):
            pass

        def kill(self):
            pass

    async def flaky_exec(*cmd, **kwargs):
        if cmd and cmd[0] == "fastq-dump" and "-O" in cmd:
            out_dir = cmd[cmd.index("-O") + 1]
            if out_dir.endswith("/s3") or out_dir.endswith("\\s3"):
                attempts["s3"] += 1
                if attempts["s3"] <= 2:
                    return _FailProc()
        return await real_exec(*cmd, **kwargs)

    monkeypatch.setattr(asyncio, "create_subprocess_exec", flaky_exec)
    feed, texts, counts = asyncio.run(stream_all(sra, tools))
    assert attempts["s3"] == 3
    assert counts == {"pairs": 997, "singles": 3, "spots": 1000, "dropped": 0}
    for mate in (1, 2):
        assert texts[mate - 1] == fake_sra.expected(ACCESSION, 1000, mate, skip={7, 500, 501})
    feed.close()


def test_a_file_that_holds_more_spots_than_it_says_is_caught(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, claimed=950)
    _, texts, outcome = asyncio.run(stream_all(sra, tools))
    assert isinstance(outcome, StageError) and "1,000 spots were read" in str(outcome) and "950" in str(outcome)
    assert texts[0] == fake_sra.expected(ACCESSION, 1000, 1)  # the last slice has no end, so no spot was lost: only the claim was wrong


def test_a_file_that_holds_fewer_spots_than_it_says_is_caught(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, claimed=1100)
    _, _, outcome = asyncio.run(stream_all(sra, tools))
    assert isinstance(outcome, StageError) and "1,000 spots were read" in str(outcome)


def test_spots_that_were_said_to_be_written_and_did_not_come_out_are_caught(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, drop=2)
    _, _, outcome = asyncio.run(stream_all(sra, tools))
    assert isinstance(outcome, StageError) and "were written, but" in str(outcome)


def test_decoding_stays_a_few_slices_ahead_of_a_slow_reader(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=3000)

    async def watch():
        feed = await stream.Feed.open(sra, tools / "feed")
        sinks, readers = start_readers(feed, delay=0.02)
        most = 0
        await feed.start(2)
        while not all(each.done() for each in feed._writers):
            most = max(most, len(list(feed.folder.glob("s*"))))
            await asyncio.sleep(0.005)
        counts = await feed.finish()
        for each in readers:
            each.join(30)
        return feed, most, counts, [b"".join(each).decode() for each in sinks]

    feed, most, counts, texts = asyncio.run(watch())
    assert counts["pairs"] == 3000 and texts[0] == fake_sra.expected(ACCESSION, 3000, 1)
    assert len(feed.ranges) > 20 and most <= 2 + stream.SPARE + 1  # two decoders and the spare ones, and a slice being deleted
    feed.close()


def test_stopping_before_the_reader_has_opened_the_pipes_does_not_hang(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000)

    async def abandon():
        feed = await stream.Feed.open(sra, tools / "feed")
        first = await feed.start(3)
        assert all(each.exists() for each in first)  # the first slice is there for a first look, and nobody has opened a pipe
        await asyncio.wait_for(feed.abort(), 30)
        return feed

    feed = asyncio.run(abandon())
    assert not feed.folder.exists() and not feed._processes
    assert all(each.done() for each in feed._writers)  # the writers that waited for a reader were set free and ended


def test_the_reader_leaving_early_ends_the_stream_without_a_hang(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=3000)

    async def leave():
        feed = await stream.Feed.open(sra, tools / "feed")
        done = threading.Event()

        def take_a_little(path):
            with open(path, "rb") as file:
                file.read(1000)  # and close, as a gate that fails would
            done.set()

        side = threading.Thread(target=reader, args=(feed.mates[1], []), daemon=True)
        threading.Thread(target=take_a_little, args=(feed.mates[0],), daemon=True).start()
        side.start()
        await feed.start(2)
        done.wait(10)
        await asyncio.sleep(0.5)
        problem = feed.problem()
        await asyncio.wait_for(feed.abort(), 30)
        return feed, problem

    feed, problem = asyncio.run(leave())
    assert problem and "stopped before the end" in problem
    assert not feed.folder.exists() and not feed._processes


def test_a_run_whose_spots_are_all_single_reads_is_refused_as_not_paired(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=40, singles=list(range(1, 41)))
    _, _, outcome = asyncio.run(stream_all(sra, tools))
    assert isinstance(outcome, StageError) and "not a paired run" in str(outcome)


def test_an_aligned_run_gets_its_references_once_before_any_decoder_starts(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=1000, refs=["NC_1.1", "NC_2.1"], local_refs=["NC_9.1"])
    feed, texts, counts = asyncio.run(stream_all(sra, tools))
    assert feed.references == 2 and counts["pairs"] == 1000  # the two remote references; the one held locally is not fetched
    assert (tools / "reads" / "NC_1.1").exists() and (tools / "reads" / "NC_2.1").exists() and not (tools / "reads" / "NC_9.1").exists()
    assert texts[0] == fake_sra.expected(ACCESSION, 1000, 1)
    assert not (tools / "reads" / "references.txt").exists()  # the list of what to fetch is not left behind


def test_references_that_are_there_whole_are_not_fetched_again_and_a_cut_off_one_is(tools):
    reads = tools / "reads"
    sra = fake_sra.make_sra(reads, ACCESSION, spots=300, refs=["NC_1.1", "NC_2.1", "NC_3.1"])
    (reads / "NC_1.1").write_text("whole")
    (reads / "NC_2.1").write_text("cut off")
    (reads / "NC_2.1.aria2").write_text("aria2 has not finished this one")
    fetched = asyncio.run(stream.fetch_references([("NC_1.1", "https://x/NC_1.1"), ("NC_2.1", "https://x/NC_2.1"), ("NC_3.1", "https://x/NC_3.1")], reads))
    assert fetched == 2 and (reads / "NC_1.1").read_text() == "whole" and (reads / "NC_2.1").read_text() == "reference"
    assert asyncio.run(stream.fetch_references([("NC_1.1", "https://x/NC_1.1")], reads)) == 0
    assert asyncio.run(stream.fetch_references([], reads)) == 0


def test_a_run_whose_references_cannot_be_fetched_is_refused_before_decoding(tools, monkeypatch):
    from wallaby import fetch
    monkeypatch.setattr(fetch, "ARIA_RETRY_WAIT_S", 0.0)
    monkeypatch.setattr(fetch, "ARIA_RETRY_ATTEMPTS", 2)
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=300, refs=["NC_1.1"], refs_unreachable=True)
    with pytest.raises(StageError, match="reference sequences .* could not be fetched"):
        asyncio.run(stream.Feed.open(sra, tools / "feed"))


def test_decoding_an_aligned_run_fails_loudly_without_its_references(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=300, refs=["NC_1.1"])

    async def without():
        spots, bases, references = await stream.stats(sra)  # open() would fetch them: this is a feed that was made without
        feed = stream.Feed(sra, spots, bases, tools / "feed")
        sinks, readers = start_readers(feed)
        try:
            await feed.start(2)
            await feed.finish()
        except StageError as error:
            await feed.abort()
            return error
        finally:
            for each in readers:
                each.join(30)

    error = asyncio.run(without())
    assert "Error reading reference" in str(error) and "fastq-dump failed" in str(error)


def test_a_file_that_sra_stat_cannot_read_is_refused_before_anything_starts(tools):
    sra = fake_sra.make_sra(tools / "reads", ACCESSION, spots=40, stat_fails=True)
    with pytest.raises(StageError, match="sra-stat could not say"):
        asyncio.run(stream.Feed.open(sra, tools / "feed"))


def test_l8_17_dispatch_releases_permits_on_failed_early_return(tmp_path):
    async def check():
        feed = stream.Feed(tmp_path / "dummy.sra", 100, 10000, tmp_path / "feed")
        feed.ranges = [(1, 50), (51, 100)]
        feed._permits = asyncio.Semaphore(1)
        feed._workers = asyncio.Semaphore(1)
        feed._failed.set()
        await feed._dispatch()
        assert feed._permits._value == 1 and feed._workers._value == 1
        feed.close()

    asyncio.run(check())


def test_slices_folder_falls_back_when_shm_too_small(tmp_path, monkeypatch):
    from collections import namedtuple
    from pathlib import Path

    Usage = namedtuple("Usage", "total used free")
    monkeypatch.setattr(stream.Path, "is_dir", lambda self: True)
    monkeypatch.setattr(stream.os, "access", lambda p, m: True)

    # Docker default 64 MB /dev/shm -> must fall back to <work>/feed
    monkeypatch.setattr(stream.shutil, "disk_usage", lambda p: Usage(64 << 20, 0, 64 << 20))
    assert stream.slices_folder(tmp_path) == tmp_path / "feed"

    # Adequate 8 GiB /dev/shm -> uses /dev/shm
    monkeypatch.setattr(stream.shutil, "disk_usage", lambda p: Usage(8 << 30, 0, 8 << 30))
    assert stream.slices_folder(tmp_path) == Path("/dev/shm")

    # OSError probing /dev/shm -> falls back safely
    def _boom(p):
        raise OSError("no access")
    monkeypatch.setattr(stream.shutil, "disk_usage", _boom)
    assert stream.slices_folder(tmp_path) == tmp_path / "feed"


def test_l10_stats_stops_subprocess_on_cancel(tmp_path, monkeypatch):
    """L10-S3: cancelling stream.stats() calls stop_processes([process]) before re-raising."""
    stopped = []

    class _FakeProc:
        returncode = None

        async def communicate(self):
            await asyncio.sleep(5.0)
            return b"", b""

    proc = _FakeProc()

    async def _fake_exec(*_a, **_kw):
        return proc

    monkeypatch.setattr(stream.asyncio, "create_subprocess_exec", _fake_exec)
    monkeypatch.setattr(stream, "stop_processes", lambda procs: stopped.extend(procs))

    async def _cancel():
        t = asyncio.create_task(stream.stats(tmp_path / "x.sra"))
        await asyncio.sleep(0.02)
        t.cancel()
        with pytest.raises(asyncio.CancelledError):
            await t

    asyncio.run(_cancel())
    assert stopped == [proc]


