"""Checks that a chain of piped programs reports each program's own result."""
import asyncio

import pytest

from wallaby.stages import StageError, run_chain


def test_a_chain_passes_data_along_and_reports_each_stage(tmp_path):
    out = tmp_path / "out.txt"
    stages = asyncio.run(run_chain([["printf", "b\\na\\nc\\n"], ["sort"], ["tee", out]], tmp_path / "log", "test"))
    assert [stage.name for stage in stages] == ["printf", "sort", "tee"]
    assert all(stage.code == 0 for stage in stages)
    assert out.read_text() == "a\nb\nc\n"
    assert all(stage.cpu_seconds >= 0 and stage.memory_mb > 0 for stage in stages)


def test_the_program_that_fails_is_named_and_the_others_are_stopped(tmp_path):
    with pytest.raises(StageError, match="sh failed with exit code 3"):
        asyncio.run(run_chain([["sleep", "30"], ["sh", "-c", "echo broken >&2; exit 3"]], tmp_path / "log", "test"))
    assert "broken" in (tmp_path / "log").read_text()


def test_a_missing_program_is_an_error_naming_it(tmp_path):
    with pytest.raises(StageError, match="could not start no-such-program"):
        asyncio.run(run_chain([["cat", "/dev/null"], ["no-such-program"]], tmp_path / "log", "test"))


def test_two_stages_with_the_same_program_keep_their_places(tmp_path):
    stages = asyncio.run(run_chain([["printf", "x\\n"], ["cat"], ["cat"]], tmp_path / "log", "test"))
    assert [stage.name for stage in stages] == ["printf", "cat", "cat"]


def test_cancelling_stops_the_programs(tmp_path):
    import os

    async def scenario():
        task = asyncio.ensure_future(run_chain([["sleep", "30"], ["cat"]], tmp_path / "log", "test"))
        await asyncio.sleep(0.5)
        task.cancel()
        try:
            await task
        except asyncio.CancelledError:
            return True

    started = __import__("time").monotonic()
    assert asyncio.run(scenario())
    assert __import__("time").monotonic() - started < 10, "the sleeping program should have been killed, not waited for"
    assert not [name for name in os.listdir("/proc") if name.isdigit() and "sleep" in open(f"/proc/{name}/cmdline", "rb").read().decode(errors="ignore")]


def test_space_hands_out_disk_in_order_and_gets_it_back():
    from wallaby.scheduler import Space

    async def scenario():
        space = Space(10, samples=3)
        events = []

        async def sample(number, gigabytes, seconds):
            async with space.hold(number, gigabytes):
                events.append(("start", number))
                await asyncio.sleep(seconds)
            events.append(("end", number))

        # the first takes 6 GB for a while, the second wants 6 more (no room), the third wants 3 but must wait its turn
        await asyncio.gather(sample(0, 6, 0.3), sample(1, 6, 0.1), sample(2, 3, 0.1))
        return events

    events = asyncio.run(scenario())
    assert [number for kind, number in events if kind == "start"] == [0, 1, 2]
    assert events.index(("end", 0)) < events.index(("start", 1))  # 6 + 6 does not fit in 10


def test_a_skipped_sample_does_not_hold_up_the_ones_after_it():
    from wallaby.scheduler import Space

    async def scenario():
        space = Space(10, samples=2)
        await space.skip(0)
        async with space.hold(1, 4):
            async with space.hold(2, 4):
                return space.free

    assert asyncio.run(scenario()) == 2


def test_a_sample_bigger_than_the_disk_budget_waits_for_the_disk_to_itself():
    from wallaby.scheduler import Space

    async def scenario():
        space = Space(10, samples=3)
        order = []

        async def sample(number, gigabytes):
            async with space.hold(number, gigabytes):
                order.append(number)
                await asyncio.sleep(0.1)

        await asyncio.gather(sample(0, 4), sample(1, 50), sample(2, 1))
        return order

    assert asyncio.run(scenario()) == [0, 1, 2]


def test_a_large_request_is_not_overtaken_for_ever_by_small_ones():
    """Two scans of 3 GB hold 6 of 8 GB; an alignment that needs 7 GB asks; then more scans ask. The alignment goes next, not after all of them."""
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(4, 8)
        order = []

        async def scan(number):
            async with budget.reserve("scan", least=1, memory_gb=3):
                order.append(f"scan {number}")
                await asyncio.sleep(0.05)

        async def alignment():
            async with budget.reserve("recipient", least=1, memory_gb=7):
                order.append("recipient")
                await asyncio.sleep(0.01)

        first = [asyncio.create_task(scan(number)) for number in (0, 1)]
        await asyncio.sleep(0.01)
        big = asyncio.create_task(alignment())
        await asyncio.sleep(0.01)
        later = [asyncio.create_task(scan(number)) for number in range(2, 8)]
        await asyncio.gather(*first, big, *later)
        return order

    order = asyncio.run(scenario())
    assert order[:3] == ["scan 0", "scan 1", "recipient"]  # the six that came after it wait their turn
    assert sorted(order[3:]) == [f"scan {number}" for number in range(2, 8)]


def test_a_job_that_gives_up_waiting_does_not_hold_up_those_behind_it():
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(2, 4)
        done = []

        async def holder():
            async with budget.reserve("holder", least=1, memory_gb=4):
                await asyncio.sleep(0.1)

        async def waiter(name, memory):
            async with budget.reserve(name, least=1, memory_gb=memory):
                done.append(name)

        held = asyncio.create_task(holder())
        await asyncio.sleep(0.01)
        head = asyncio.create_task(waiter("head", 4))
        await asyncio.sleep(0.01)
        behind = asyncio.create_task(waiter("behind", 1))
        await asyncio.sleep(0.01)
        head.cancel()
        await asyncio.gather(held, head, behind, return_exceptions=True)
        return done, budget.free_memory, list(budget.queue)

    done, free, queue = asyncio.run(scenario())
    assert done == ["behind"] and abs(free - 4) < 1e-6 and not queue


def test_budget_can_grant_the_whole_memory_more_than_once():
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(4, 3.3)
        for _ in range(50):
            async with budget.reserve("job", least=1, memory_gb=1.1):
                pass
            async with budget.reserve("job", least=1, memory_gb=2.2):
                async with budget.reserve("job", least=1, memory_gb=1.1):
                    pass
        return budget.free_memory

    assert abs(asyncio.run(scenario()) - 3.3) < 1e-6


def test_index_size_gb_ignores_minimap2_mmi(tmp_path):
    from wallaby.pipeline import Index

    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    idx = Index(fa, tmp_path / "cache", "bwa")
    idx.folder.mkdir(parents=True)
    idx.prefix.write_bytes(b"x" * 1_000_000)
    (idx.folder / "ref.fa.bwt").write_bytes(b"b" * 5_000_000)
    (idx.folder / "ref.sr.mmi").write_bytes(b"m" * 10_000_000)
    (idx.folder / "ref.sr.mmi.done").write_text("ok\n", encoding="utf-8")
    (idx.folder / "ref.sr.mmi.tmp").write_bytes(b"t" * 2_000_000)
    (idx.folder / "ref.fa.fai").write_text("chr1\t4\t6\t4\t5\n", encoding="utf-8")
    (idx.folder / "index.log").write_text("done\n", encoding="utf-8")
    assert abs(idx.size_gb() - 0.005) < 1e-9


def test_budget_backfills_light_jobs_when_head_is_blocked_by_active_archive():
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(32, 24)
        events = []

        async def archive():
            async with budget.reserve("archive", least=16, most=24, memory_gb=14):
                events.append("archive-start")
                await asyncio.sleep(0.08)
                events.append("archive-end")

        async def recipient():
            async with budget.reserve("recipient", least=4, most=32, memory_gb=12):
                events.append("recipient")

        async def scan():
            async with budget.reserve("scan", least=4, most=10, memory_gb=3):
                events.append("scan-start")
                await asyncio.sleep(0.01)
                events.append("scan-end")

        a = asyncio.create_task(archive())
        await asyncio.sleep(0.01)
        r = asyncio.create_task(recipient())
        await asyncio.sleep(0.01)
        s = asyncio.create_task(scan())
        await asyncio.gather(a, r, s)
        return events, budget.free_threads, budget.free_memory, list(budget.active), list(budget.queue)

    events, free_t, free_m, active, queue = asyncio.run(scenario())
    assert events == ["archive-start", "scan-start", "scan-end", "archive-end", "recipient"]
    assert free_t == 32 and abs(free_m - 24) < 1e-6 and not active and not queue


def test_budget_does_not_backfill_past_head_when_head_can_fit_alongside_archive():
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(32, 29)
        events = []

        async def archive():
            async with budget.reserve("archive", least=16, most=16, memory_gb=14):
                await asyncio.sleep(0.12)

        async def scan1():
            async with budget.reserve("scan", least=10, most=10, memory_gb=9):
                events.append("scan1-start")
                await asyncio.sleep(0.05)
                events.append("scan1-end")

        async def recipient():
            async with budget.reserve("recipient", least=4, most=32, memory_gb=7):
                events.append("recipient")

        async def scan2():
            async with budget.reserve("scan", least=4, most=10, memory_gb=3):
                events.append("scan2")

        a = asyncio.create_task(archive())
        s1 = asyncio.create_task(scan1())
        await asyncio.sleep(0.01)
        r = asyncio.create_task(recipient())
        await asyncio.sleep(0.01)
        s2 = asyncio.create_task(scan2())
        await asyncio.gather(a, s1, r, s2)
        return events

    events = asyncio.run(scenario())
    assert events == ["scan1-start", "scan1-end", "recipient", "scan2"]


def test_read_cgroup_memory_parses_anon_shmem_fallback_and_uncapped(tmp_path):
    from wallaby.scheduler import read_cgroup_memory

    # Uncapped ("max") returns None
    (tmp_path / "memory.max").write_text("max\n", encoding="utf-8")
    assert read_cgroup_memory(tmp_path) is None

    # Normal cgroup v2 with anon + shmem + events
    (tmp_path / "memory.max").write_text("35000000000\n", encoding="utf-8")
    (tmp_path / "memory.stat").write_text("anon 12000000000\nfile 8000000000\nshmem 3000000000\n", encoding="utf-8")
    (tmp_path / "memory.events").write_text("low 0\nhigh 2\nmax 5\noom 0\n", encoding="utf-8")
    got = read_cgroup_memory(tmp_path)
    assert got == {"limit_gb": 35.0, "used_gb": 15.0, "anon_gb": 12.0, "max_events": 5, "high_events": 2}

    # Missing anon falls back to memory.current
    (tmp_path / "memory.stat").write_text("file 8000000000\n", encoding="utf-8")
    (tmp_path / "memory.current").write_text("19000000000\n", encoding="utf-8")
    assert read_cgroup_memory(tmp_path)["used_gb"] == 19.0


def test_budget_live_cgroup_headroom_and_no_deadlock_on_first_job():
    from wallaby.scheduler import Budget

    state = {"limit_gb": 35.0, "used_gb": 29.0, "max_events": 0, "high_events": 0}
    events = []

    async def scenario():
        budget = Budget(32, 33, memory_probe=lambda: dict(state), headroom_gb=4.5, pressure_poll_s=0.02)

        async def first():
            # Even though live used_gb + 10 > 30.5, the 1st job must start (no deadlock).
            async with budget.reserve("archive", least=4, most=20, memory_gb=10):
                events.append("first-start")
                await asyncio.sleep(0.05)
                state["used_gb"] = 18.0  # frees enough headroom for second()
                await asyncio.sleep(0.05)
                events.append("first-end")

        async def second():
            async with budget.reserve("scan", least=4, most=10, memory_gb=8):
                events.append("second-start")
                await asyncio.sleep(0.01)

        await asyncio.gather(asyncio.create_task(first()), asyncio.create_task(second()))

    asyncio.run(scenario())
    assert events == ["first-start", "second-start", "first-end"]


def test_budget_pressure_cooldown_backs_off_second_admission():
    from wallaby.scheduler import Budget

    now = [100.0]
    state = {"limit_gb": 35.0, "used_gb": 10.0, "max_events": 0, "high_events": 0}
    started = []

    async def scenario():
        budget = Budget(
            32, 33, clock=lambda: now[0], memory_probe=lambda: dict(state),
            headroom_gb=4.5, pressure_cooldown_s=10.0, pressure_poll_s=0.02,
        )

        async def job1():
            async with budget.reserve("archive", least=4, most=16, memory_gb=10):
                started.append(("job1", now[0]))
                state["max_events"] = 1  # triggers pressure cooldown until t=110
                await asyncio.sleep(0.08)

        async def job2():
            await asyncio.sleep(0.01)
            async with budget.reserve("scan", least=4, most=10, memory_gb=8):
                started.append(("job2", now[0]))

        async def ticker():
            await asyncio.sleep(0.04)
            assert len(started) == 1, "second job must wait during pressure cooldown"
            now[0] = 111.0  # advance past cooldown

        await asyncio.gather(job1(), job2(), ticker())

    asyncio.run(scenario())
    assert started == [("job1", 100.0), ("job2", 111.0)]


def test_budget_self_calibrates_observed_peak_from_solo_runs():
    from wallaby.scheduler import Budget

    state = {"limit_gb": 35.0, "used_gb": 5.0, "max_events": 0, "high_events": 0}

    async def scenario():
        budget = Budget(32, 33, memory_probe=lambda: dict(state), headroom_gb=4.5, pressure_poll_s=0.02)
        async with budget.reserve("archive", least=4, most=16, memory_gb=10):
            state["used_gb"] = 19.0  # delta = 14 GB > requested 10 GB
        assert abs(budget._observed_gb["archive"] - 14.0) < 1e-6
        assert abs(budget.effective_memory_gb("archive", 10.0) - 14.0) < 1e-6

    asyncio.run(scenario())


def test_budget_queue_aware_thread_sharing():
    from wallaby.scheduler import Budget

    async def scenario():
        budget = Budget(32, 33, memory_probe=None)
        # Alone: archive takes its full most=28 threads
        async with budget.reserve("archive", least=16, most=28, memory_gb=16) as solo_t:
            assert solo_t == 28

        # With a compatible scan already queued: archive yields 10 threads -> 22 + 10
        granted = {}
        gate_q = asyncio.Event()

        async def holder():
            async with budget.reserve("tmp", least=1, most=32, memory_gb=1):
                await gate_q.wait()

        h_task = asyncio.create_task(holder())
        await asyncio.sleep(0.01)

        async def arch():
            async with budget.reserve("archive", least=16, most=28, memory_gb=16) as g:
                granted["archive"] = g
                await asyncio.sleep(0.05)

        async def scn():
            await asyncio.sleep(0.005)
            async with budget.reserve("scan", least=4, most=10, memory_gb=9) as g:
                granted["scan"] = g

        a_task = asyncio.create_task(arch())
        s_task = asyncio.create_task(scn())
        await asyncio.sleep(0.02)
        gate_q.set()
        await asyncio.gather(h_task, a_task, s_task)
        return granted

    assert asyncio.run(scenario()) == {"archive": 22, "scan": 10}


def test_budget_backfills_light_jobs_when_human_align_is_active():
    from wallaby.scheduler import ARCHIVE_JOB_KINDS, Budget

    assert {"archive", "human-align", "save-cram"} <= ARCHIVE_JOB_KINDS

    async def scenario():
        budget = Budget(32, 24, memory_probe=None)
        events = []

        async def halign():
            async with budget.reserve("human-align", least=16, most=24, memory_gb=14):
                events.append("ha-start")
                await asyncio.sleep(0.08)
                events.append("ha-end")

        async def recipient():
            async with budget.reserve("recipient", least=4, most=32, memory_gb=12):
                events.append("recipient")

        async def scan():
            async with budget.reserve("scan", least=4, most=10, memory_gb=3):
                events.append("scan-start")
                await asyncio.sleep(0.01)
                events.append("scan-end")

        a = asyncio.create_task(halign())
        await asyncio.sleep(0.01)
        r = asyncio.create_task(recipient())
        await asyncio.sleep(0.01)
        s = asyncio.create_task(scan())
        await asyncio.gather(a, r, s)
        return events

    assert asyncio.run(scenario()) == ["ha-start", "scan-start", "scan-end", "ha-end", "recipient"]


def test_budget_splits_two_concurrent_heavy_jobs_16_and_16():
    from wallaby.scheduler import ARCHIVE_JOB_KINDS, Budget

    assert "longread" in ARCHIVE_JOB_KINDS

    async def pair_threads(label1, mem1, label2, mem2):
        budget = Budget(32, 43, memory_probe=None)
        granted = {}
        hold = asyncio.Event()

        async def holder():
            async with budget.reserve("tmp", least=1, most=32, memory_gb=1):
                await hold.wait()

        h = asyncio.create_task(holder())
        await asyncio.sleep(0.01)

        async def job(key, label, mem):
            async with budget.reserve(label, least=16, most=28, memory_gb=mem) as g:
                granted[key] = g
                await asyncio.sleep(0.05)

        t1 = asyncio.create_task(job("j1", label1, mem1))
        await asyncio.sleep(0.005)
        t2 = asyncio.create_task(job("j2", label2, mem2))
        await asyncio.sleep(0.02)
        hold.set()
        await asyncio.gather(h, t1, t2)
        return granted

    assert asyncio.run(pair_threads("human-align", 16, "human-align", 16)) == {"j1": 16, "j2": 16}
    assert asyncio.run(pair_threads("human-align", 16, "longread", 14)) == {"j1": 16, "j2": 16}
    assert asyncio.run(pair_threads("longread", 14, "human-align", 16)) == {"j1": 16, "j2": 16}


def test_budget_ignores_shmem_burst_in_observed_gb_and_resolves_cgroup(tmp_path):
    from wallaby.scheduler import Budget, read_cgroup_memory

    cg = tmp_path / "cg"
    cg.mkdir()
    (cg / "memory.max").write_text(str(40_000_000_000))
    (cg / "memory.stat").write_text("anon 2000000000\nshmem 5000000000\n")
    (cg / "memory.events").write_text("high 0\nmax 0\n")
    got = read_cgroup_memory(str(cg))
    assert got["used_gb"] == pytest.approx(7.0)
    assert got["anon_gb"] == pytest.approx(2.0)

    # Simulate a huge shmem spike while anon stays flat: _observed_gb must NOT ratchet up
    snaps = iter([
        {"limit_gb": 40.0, "used_gb": 2.0, "anon_gb": 2.0, "max_events": 0, "high_events": 0},
        {"limit_gb": 40.0, "used_gb": 8.0, "anon_gb": 2.2, "max_events": 0, "high_events": 0},
    ])
    budget = Budget(8, 30, memory_probe=lambda: next(snaps))

    async def _run():
        async with budget.reserve("scan", "S1", least=2, memory_gb=3.0):
            pass

    asyncio.run(_run())
    assert "scan" not in budget._observed_gb

