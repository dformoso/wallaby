"""Runs the engine on small simulated data and checks how it behaves when things go wrong: a second run, reads that do not
pair, files that are missing, downloads and disk, a worker that dies, a page that cannot be written.

Needs the engine's tools, so it runs in the engine container and is skipped elsewhere.
"""
import asyncio
import gzip
import json
import os
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from wallaby import datasets, fetch, pipeline, simulate
from wallaby.pipeline import Run, Settings, make_pool
from wallaby.scheduler import Budget
from wallaby.stages import StageError

pytest.importorskip("pysam")
pytestmark = pytest.mark.skipif(not all(shutil.which(each) for each in ("fastp", "bwa-mem2", "samtools")),
                                reason="needs the engine's tools")


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    folder = tmp_path_factory.mktemp("sim") / "data"
    simulate.main([str(folder), "--recipient-mbp", "2", "--samples", "3", "--pairs", "40000", "--sites", "4", "--seed", "5"])
    return folder


def settings_for(tmp_path, **more):
    values = dict(threads=8, memory_gb=12, work=tmp_path / "work", out=tmp_path / "out", disk_gb=100)
    values.update(more)
    return Settings(**values)


async def go(dataset, settings, **hooks):
    budget = Budget(settings.threads, settings.memory_gb)
    pool = make_pool(settings.threads)
    run = Run(dataset, settings, budget, pool)
    try:
        await run.go(on_change=hooks.get("on_change"))
    finally:
        pool.shutdown(wait=False, cancel_futures=True)
    return run


def run_of(dataset, settings, **hooks):
    return asyncio.run(go(dataset, settings, **hooks))


def jobs(run, name):
    return [each for each in run.budget.jobs if each["job"] == name]


def test_a_second_run_with_the_same_settings_repeats_nothing(data, tmp_path):
    dataset = datasets.from_simulation(data)
    first = run_of(dataset, settings_for(tmp_path))
    assert not first.failures and len(first.results) == 3 and len(jobs(first, "scan")) == 3
    second = run_of(dataset, settings_for(tmp_path))
    assert not second.failures and len(second.results) == 3
    assert not jobs(second, "scan") and not jobs(second, "recipient") and not jobs(second, "evidence")
    assert not jobs(second, "index donor") and not jobs(second, "index recipient")  # the indexes were kept too
    assert all(each.get("reused") for each in second.status.values())
    assert {name: len(each["loci"]) for name, each in first.results.items()} == {name: len(each["loci"]) for name, each in second.results.items()}


def test_a_change_in_the_settings_repeats_only_what_it_touches(data, tmp_path):
    dataset = datasets.from_simulation(data)
    first = run_of(dataset, settings_for(tmp_path))
    again = run_of(dataset, settings_for(tmp_path, calling=replace(pipeline.Calling(), min_reads=4)))
    assert not jobs(again, "scan") and not jobs(again, "recipient")  # the reads are not scanned again
    assert len(jobs(again, "evidence")) == 3  # the loci are found again with the new rule
    # what a scan counted of the whole sample is read from the same report when the scan is reused (it once came from the first look at 200,000 pairs)
    assert {name: each["quality"]["sequenced"] for name, each in again.results.items()} == \
        {name: each["quality"]["sequenced"] for name, each in first.results.items()}


def test_a_change_of_aligner_score_realigns_to_the_recipient_only(data, tmp_path):
    dataset = datasets.from_simulation(data)
    run_of(dataset, settings_for(tmp_path))
    again = run_of(dataset, settings_for(tmp_path, recipient_score=25))
    assert not jobs(again, "scan") and len(jobs(again, "recipient")) == 3


def test_reads_that_do_not_pair_fail_that_sample_with_a_reason(data, tmp_path):
    names = tmp_path / "names"
    names.mkdir()
    for mate in ("R1", "R2"):
        with gzip.open(data / f"sample_01_{mate}.fastq.gz", "rt") as source, gzip.open(names / f"bad_{mate}.fastq.gz", "wt") as out:
            for number, line in enumerate(source):
                if number % 4 == 0:
                    line = f"@{mate}-{number // 4}\n"  # the two mates of a pair no longer share a name
                out.write(line)
    dataset = datasets.from_simulation(data)
    bad = datasets.Sample("bad", fastq=(names / "bad_R1.fastq.gz", names / "bad_R2.fastq.gz"))
    for gate, words in (("off", "not part of a pair"), ("on", "not in step")):  # the classic scan finds it in the alignment, the gate at the start
        run = run_of(replace(dataset, samples=(bad, dataset.samples[0])), settings_for(tmp_path / gate, gate=gate))
        assert words in run.failures["bad"], run.failures["bad"]
        assert "bad" not in run.results and dataset.samples[0].name in run.results


def test_files_of_unequal_length_fail_that_sample(data, tmp_path):
    short = tmp_path / "short"
    short.mkdir()
    with gzip.open(data / "sample_01_R1.fastq.gz", "rt") as source, gzip.open(short / "r1.fastq.gz", "wt") as out:
        out.writelines(line for number, line in enumerate(source) if number < 4 * 30000)
    unequal = datasets.Sample("unequal", fastq=(short / "r1.fastq.gz", data / "sample_01_R2.fastq.gz"))
    for gate, words in (("off", "same number of reads"), ("on", "not two halves of the same pairs")):
        run = run_of(replace(datasets.from_simulation(data), samples=(unequal,)), settings_for(tmp_path / gate, gate=gate))
        assert words in run.failures["unequal"], run.failures["unequal"]


def test_missing_files_are_a_failure_of_that_sample_only(data, tmp_path):
    dataset = datasets.from_simulation(data)
    gone = datasets.Sample("gone", fastq=(tmp_path / "nothing_R1.fastq.gz", tmp_path / "nothing_R2.fastq.gz"))
    run = run_of(replace(dataset, samples=(gone, *dataset.samples[:1])), settings_for(tmp_path))
    assert "missing read files" in run.failures["gone"] and len(run.results) == 1


def test_a_genome_that_is_not_fasta_stops_the_run_before_anything_is_done(data, tmp_path):
    broken = tmp_path / "genome.fa"
    broken.write_text("this is not a genome\n")
    with pytest.raises(StageError, match="does not look like a FASTA"):
        run_of(replace(datasets.from_simulation(data), recipient=broken), settings_for(tmp_path))


def test_an_empty_dataset_and_too_little_memory_are_refused(data, tmp_path):
    with pytest.raises(StageError, match="lists no samples"):
        run_of(replace(datasets.from_simulation(data), samples=()), settings_for(tmp_path))
    with pytest.raises(StageError, match="a scan needs"):
        run_of(datasets.from_simulation(data), settings_for(tmp_path, memory_gb=2))


def test_settings_that_cannot_work_are_refused():
    for bad in ({"threads": 0}, {"downloads": 0}, {"memory_gb": 0}, {"samples_in_flight": -1}):
        with pytest.raises(ValueError):
            Settings(**{"threads": 4, "memory_gb": 8, "work": Path("w"), "out": Path("o"), **bad})


def test_a_report_that_cannot_be_made_does_not_fail_the_sample(data, tmp_path):
    def broken(name, result):
        raise OSError("disk full")

    run = run_of(datasets.from_simulation(data), settings_for(tmp_path), on_change=broken)
    assert not run.failures and len(run.results) == 3


class Kill:
    """Stands for pipeline.analyse, but its worker dies the first time (as when the system kills it for memory)."""

    def __init__(self, marker):
        self.marker = marker

    def __call__(self, *arguments):
        if not self.marker.exists():
            self.marker.write_text("x")
            os._exit(9)
        return pipeline_analyse(*arguments)


pipeline_analyse = pipeline.analyse


def test_a_worker_that_dies_is_replaced_and_the_work_tried_again(data, tmp_path, monkeypatch):
    monkeypatch.setattr(pipeline, "analyse", Kill(tmp_path / "died"))
    run = run_of(replace(datasets.from_simulation(data), samples=datasets.from_simulation(data).samples[:2]), settings_for(tmp_path))
    assert not run.failures and len(run.results) == 2


def fake_archive(monkeypatch, data, size_gb, seconds=0.3):
    """Makes the archive's three runs the simulated files, fetched in a moment, and records what happens when."""
    mates = {f"SRR{number}": (data / f"sample_0{number}_R1.fastq.gz", data / f"sample_0{number}_R2.fastq.gz") for number in (1, 2, 3)}
    events = []

    async def report(accession, attempts=4):
        return [(f"https://archive/{accession}_{mate}.fastq.gz", "md5", int(size_gb * 1e9 / 2)) for mate in (1, 2)]

    async def fetch_run(accession, folder, connections=8, files=None):
        events.append(("fetch", accession, asyncio.get_running_loop().time()))
        await asyncio.sleep(seconds)
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        copies = []
        for source in mates[accession]:
            copies.append(shutil.copy(source, folder / source.name))
        return tuple(copies)

    monkeypatch.setattr(fetch, "file_report", report)
    monkeypatch.setattr(fetch, "fetch_run", fetch_run)
    return [datasets.Sample(accession, accession=accession) for accession in mates], events


def test_downloads_follow_the_list_and_the_reads_are_deleted_after_the_scan(data, tmp_path, monkeypatch):
    samples, events = fake_archive(monkeypatch, data, size_gb=1)
    seen = []

    def watch(name, result):
        seen.append(((tmp_path / "work" / "samples" / data.name / name / "reads").exists(), name))

    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path), on_change=watch)
    assert not run.failures and len(run.results) == 3
    assert [accession for _, accession, _ in events] == ["SRR1", "SRR2", "SRR3"]
    assert not any(present for present, _ in seen), "the reads of a scanned sample are deleted"
    assert [each["sample"] for each in jobs(run, "download")] == ["SRR1", "SRR2", "SRR3"]
    assert all(each["gb"] == pytest.approx(1.02) for each in jobs(run, "download"))


def test_the_disk_budget_holds_the_next_download_back_until_room_is_free(data, tmp_path, monkeypatch):
    samples, _ = fake_archive(monkeypatch, data, size_gb=1)
    tight = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path / "tight", disk_gb=1.5))
    downloads, scans = jobs(tight, "download"), {each["sample"]: each for each in jobs(tight, "scan")}
    assert not tight.failures
    for earlier, later in zip(downloads, downloads[1:]):  # room for one sample's reads: the next waits for the scan to end
        assert later["start"] >= scans[earlier["sample"]]["end"] - 1e-3
    roomy = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path / "roomy", disk_gb=50))
    downloads, scans = jobs(roomy, "download"), {each["sample"]: each for each in jobs(roomy, "scan")}
    assert downloads[1]["start"] < scans[downloads[0]["sample"]]["end"], "with room, the next sample is fetched while the first is scanned"


def test_a_failed_download_does_not_hold_up_the_samples_after_it(data, tmp_path, monkeypatch):
    samples, _ = fake_archive(monkeypatch, data, size_gb=1)
    original = fetch.fetch_run

    async def flaky(accession, folder, connections=8, files=None):
        if accession == "SRR1":
            raise RuntimeError("the connection was reset")
        return await original(accession, folder, connections, files)

    monkeypatch.setattr(fetch, "fetch_run", flaky)
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path, disk_gb=1.5))
    assert "connection was reset" in run.failures["SRR1"] and set(run.results) == {"SRR2", "SRR3"}


def test_transient_aria2c_download_retries_and_succeeds(data, tmp_path, monkeypatch):
    assert pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 1): dropped"))
    assert pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 22): bad header"))
    assert pipeline._is_transient_download_error(RuntimeError("HTTP Error 503: Service Unavailable"))
    assert pipeline._is_transient_download_error(TimeoutError("timed out"))
    assert not pipeline._is_transient_download_error(RuntimeError("the connection was reset"))
    assert not pipeline._is_transient_download_error(RuntimeError("aria2c failed (exit 3): not found"))

    samples, _ = fake_archive(monkeypatch, data, size_gb=1)
    original = fetch.fetch_run
    tries = {}
    monkeypatch.setattr(pipeline, "DOWNLOAD_RETRY_WAIT_S", 0.0)

    async def flaky_aria(accession, folder, connections=8, files=None):
        tries[accession] = tries.get(accession, 0) + 1
        if accession == "SRR1" and tries[accession] == 1:
            raise RuntimeError("aria2c failed (exit 1): transient network drop")
        return await original(accession, folder, connections, files)

    monkeypatch.setattr(fetch, "fetch_run", flaky_aria)
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path, disk_gb=1.5))
    assert not run.failures and set(run.results) == {"SRR1", "SRR2", "SRR3"}
    assert tries["SRR1"] == 2


def test_transient_scan_error_keeps_reads_and_retries(data, tmp_path, monkeypatch):
    assert pipeline._is_transient_scan_error(RuntimeError("exit code -9"))
    assert pipeline._is_transient_scan_error(RuntimeError("reader of the pipes stopped"))
    assert pipeline._is_transient_scan_error(MemoryError("oom"))
    assert not pipeline._is_transient_scan_error(RuntimeError("invalid fastq format"))

    samples, _ = fake_archive(monkeypatch, data, size_gb=1)
    orig_scan = pipeline.scan
    monkeypatch.setattr(pipeline, "SCAN_RETRY_WAIT_S", 0.0)
    attempts = {}
    reads_on_retry = {}

    async def flaky_scan(name, mates, donor, budget, settings, folder, key, gate=False, feed=None, donor_bases=0, gate_sem=None, mm2_index=None, on_start=None):
        attempts[name] = attempts.get(name, 0) + 1
        if name == "SRR1" and attempts[name] == 1:
            raise RuntimeError("scan failed with exit code -9")
        if name == "SRR1" and attempts[name] == 2:
            reads_on_retry[name] = all(Path(p).exists() for p in mates)
        if name == "SRR2" and attempts[name] == 1:
            raise RuntimeError("reader of the pipes stopped")
        if name == "SRR2" and attempts[name] == 2:
            reads_on_retry[name] = all(Path(p).exists() for p in mates)
        if name == "SRR3":
            raise RuntimeError("invalid fastq format")
        return await orig_scan(name, mates, donor, budget, settings, folder, key, gate=gate, feed=feed,
                               donor_bases=donor_bases, gate_sem=gate_sem, mm2_index=mm2_index, on_start=on_start)

    monkeypatch.setattr(pipeline, "scan", flaky_scan)
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path, disk_gb=1.5))
    assert set(run.results) == {"SRR1", "SRR2"}
    assert "SRR3" in run.failures and attempts["SRR3"] == 1
    assert attempts["SRR1"] == 2 and reads_on_retry["SRR1"] is True
    assert attempts["SRR2"] == 2 and reads_on_retry["SRR2"] is True
    assert not (tmp_path / "work" / "samples" / data.name / "SRR3" / "reads").exists()


def test_reused_sample_deletes_leftover_reads_unless_keep(data, tmp_path, monkeypatch):
    samples, _ = fake_archive(monkeypatch, data, size_gb=1)
    dataset = replace(datasets.from_simulation(data), samples=tuple(samples[:1]))
    run_of(dataset, settings_for(tmp_path))
    leftover = tmp_path / "work" / "samples" / data.name / "SRR1" / "reads"
    leftover.mkdir(parents=True, exist_ok=True)
    (leftover / "SRR1.sra").write_text("leftover", encoding="utf-8")
    run_of(dataset, settings_for(tmp_path, keep=True))
    assert leftover.exists(), "keep=True preserves leftover reads"
    run_of(dataset, settings_for(tmp_path, keep=False))
    assert not leftover.exists(), "reused sample deletes leftover reads when keep=False"


def test_scanning_with_the_gate_finds_what_scanning_without_it_finds(data, tmp_path):
    dataset = datasets.from_simulation(data)
    plain = run_of(dataset, settings_for(tmp_path / "plain", gate="off"))
    gated = run_of(dataset, settings_for(tmp_path / "gated", gate="on"))
    assert not plain.failures and not gated.failures
    assert plain.gate is False and gated.gate is True
    for name in plain.results:
        before, after = plain.results[name], gated.results[name]
        assert after["donor_pairs"] == before["donor_pairs"], name  # the gate drops nothing that the aligner would have kept
        assert [(each["chr"], each["start"], each["stop"], each["split"], each["discordant"]) for each in after["loci"]] == \
               [(each["chr"], each["start"], each["stop"], each["split"], each["discordant"]) for each in before["loci"]], name
        assert after["quality"]["sequenced"] == before["quality"]["sequenced"]  # the gate counts the whole sample as fastp does


def test_the_gate_measures_the_whole_sample_for_the_page(data, tmp_path):
    run = run_of(datasets.from_simulation(data), settings_for(tmp_path, gate="on"))
    quality = next(iter(run.results.values()))["quality"]
    assert quality["sequenced"] == 40000 and quality["trimmed"] is None and 0 < quality["gc"] < 1 and 0 < quality["q30"] <= 1
    assert len(quality["quality"]) == 2 and quality["quality"][0]["points"][0][0] == 1
    assert quality["gate"]["passed"] < quality["sequenced"] * 0.05


def test_a_scan_with_the_gate_is_not_taken_for_one_without(data, tmp_path):
    dataset = datasets.from_simulation(data)
    run_of(dataset, settings_for(tmp_path, gate="off"))
    again = run_of(dataset, settings_for(tmp_path, gate="on"))
    assert len(jobs(again, "scan")) == 3  # a different way of scanning is a different scan


def test_without_the_gate_the_classic_scan_is_used(data, tmp_path, monkeypatch):
    monkeypatch.setattr(pipeline, "gate_usable", lambda: False)
    run = Run(datasets.from_simulation(data), settings_for(tmp_path), Budget(8, 12), None)
    assert run.gate is False and run.settings.scan_threads >= 8


def test_threads_are_shared_out_among_the_programs_of_a_gated_scan():
    assert pipeline.gate_threads(6) == (4, 1, 1, 1) and pipeline.gate_threads(3) == (2, 1, 1, 1) and pipeline.gate_threads(1) == (1, 1, 1, 1)


def test_what_fastp_must_be_told_on_a_pipe_comes_from_its_first_look(tmp_path):
    report = tmp_path / "fastp.json"
    report.write_text('{"adapter_cutting": {"read1_adapter_sequence": "AGATCGGAAGAGC", "read2_adapter_sequence": "not a sequence"}}')
    plain, two_colour = tmp_path / "a.fastq", tmp_path / "b.fastq"
    plain.write_text("@M0001:1:1\nACGT\n+\nIIII\n")
    two_colour.write_text("@A00123:5:2\nACGT\n+\nIIII\n")
    assert pipeline.told(report, plain) == ["--adapter_sequence", "AGATCGGAAGAGC"]
    assert pipeline.told(report, two_colour) == ["--trim_poly_g", "--adapter_sequence", "AGATCGGAAGAGC"]


def test_a_donor_of_two_viruses_names_the_right_virus_and_extends_only_the_circular_one(data, tmp_path):
    import json

    from wallaby import cli
    dataset = datasets.from_simulation(data)
    contig = next(iter(pipeline.fasta_sequences(dataset.donor)))
    hiv = Path(datasets.ROOT / "data" / "ref_genomes" / "hiv" / "hiv1.fa")
    both = tmp_path / "viruses.fa"
    both.write_text(Path(dataset.donor).read_text().rstrip("\n") + "\n" + hiv.read_text())
    toml = tmp_path / "mix.toml"
    reads = ", ".join(f'"{each}"' for each in dataset.samples[0].fastq)
    toml.write_text(f'name = "mix"\ndonor = "{both.as_posix()}"\nrecipient = "{Path(dataset.recipient).as_posix()}"\n'
                    f'recipient_annotation = "{Path(dataset.recipient_annotation).as_posix()}"\ndonor_circular = ["{contig}"]\n\n'
                    f'[labels]\n"{contig}" = "HPV16"\n"AF033819.3" = "HIV-1"\n\n[[samples]]\nname = "one"\nfastq = [{reads}]\n')
    code = cli.main(["run", str(toml), "--work", str(tmp_path / "work"), "--out", str(tmp_path / "out"), "--threads", "8", "--memory-gb", "12"])
    assert code == 0
    results = json.loads((tmp_path / "out" / "results.json").read_text())
    contigs = {each["name"]: each for each in results["donor"]["contigs"]}
    assert set(contigs) == {contig, "AF033819.3"} and contigs[contig]["circular"] and not contigs["AF033819.3"]["circular"]
    assert contigs[contig]["label"] == "HPV16"
    assert results["transfers"] and {each["virus"] for each in results["transfers"]} == {contig}
    assert {each["contig"] for each in results["donor_junctions"]} <= {contig}
    assert results["cohort"]["by_virus"] == {contig: {"insertions": len([each for each in results["transfers"] if each["tier"] <= 2]), "samples": 1}}
    assert "HPV16" in results["meta"]["headline"]
    depth = results["samples"][0]["donor_depth"]
    assert [each["name"] for each in depth["contigs"]] == [contig, "AF033819.3"] and depth["contigs"][0]["reads"] > depth["contigs"][1]["reads"]
    index = next((tmp_path / "work" / "indexes").glob("viruses-*/viruses.fa"))
    lengths = pipeline.fasta_lengths(index)
    assert lengths[contig] == contigs[contig]["length"] + 500 and lengths["AF033819.3"] == 9181  # only the circular one is extended


def test_the_results_carry_the_library_of_donors_with_their_bases(data, tmp_path):
    import json

    from wallaby import cli
    code = cli.main(["run", str(data), "--work", str(tmp_path / "work"), "--out", str(tmp_path / "out"), "--threads", "8", "--memory-gb", "12"])
    assert code == 0
    library = json.loads((tmp_path / "out" / "results.json").read_text())["library"]
    assert len(library) == 1 and library[0]["length"] == len(library[0]["sequence"]) > 5000 and set(library[0]["sequence"]) <= set("ACGTN")
    assert library[0]["kind"] == "donor" and "info" in library[0]


def test_a_run_that_redoes_nothing_keeps_the_record_of_the_run_that_did_the_work(data, tmp_path):
    from wallaby import results
    from wallaby.telemetry import Telemetry
    dataset = datasets.from_simulation(data)
    settings = settings_for(tmp_path)
    settings.out.mkdir(parents=True)
    first = run_of(dataset, settings)
    document = results.assemble(first.findings(Telemetry(), {}, {}))
    results.write(document, settings.out)
    assert len(document["run"]["jobs"]) >= 9  # three samples, three steps each
    second = run_of(dataset, settings_for(tmp_path))
    assert not second.budget.jobs  # nothing was done
    again = results.assemble(second.findings(Telemetry(), {}, {}))
    assert again["run"]["jobs"] == document["run"]["jobs"] and again["run"]["usage"] == document["run"]["usage"]


def test_where_the_european_archive_is_slow_the_reads_come_from_ncbis_copy_of_the_sra(data, tmp_path, monkeypatch):
    samples, events = fake_archive(monkeypatch, data, size_gb=1)
    sra_events = []

    async def slow(files):
        return True

    async def sra_size(accession):
        return 4_000_000_000

    async def fetch_sra(accession, folder, threads=6):
        sra_events.append((accession, threads))
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        number = accession.removeprefix("SRR")
        return tuple(shutil.copy(data / f"sample_0{number}_R{mate}.fastq.gz", folder / f"{accession}_{mate}.fastq.gz") for mate in (1, 2))

    monkeypatch.setattr(fetch, "ena_is_slow", slow)
    monkeypatch.setattr(fetch, "sra_usable", lambda: True)
    monkeypatch.setattr(fetch, "sra_bytes", sra_size)
    monkeypatch.setattr(fetch, "fetch_run_sra", fetch_sra)
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path, convert="files"))
    assert not run.failures and len(run.results) == 3
    assert not events  # nothing came from the European archive
    assert [accession for accession, _ in sra_events] == ["SRR1", "SRR2", "SRR3"]
    assert all(each["gb"] == pytest.approx(4 * fetch.SRA_PEAK) for each in jobs(run, "download"))  # the disk budget counts what the conversion holds at most


def test_a_fast_archive_is_used_and_an_explicit_source_is_obeyed(data, tmp_path, monkeypatch):
    samples, events = fake_archive(monkeypatch, data, size_gb=1)

    async def fast(files):
        return False

    monkeypatch.setattr(fetch, "ena_is_slow", fast)
    monkeypatch.setattr(fetch, "sra_usable", lambda: True)
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples[:1])), settings_for(tmp_path))
    assert not run.failures and [accession for _, accession, _ in events] == ["SRR1"]
    monkeypatch.setattr(fetch, "sra_usable", lambda: False)
    again = run_of(replace(datasets.from_simulation(data), samples=tuple(samples[:1])), settings_for(tmp_path / "other", source="sra", convert="files"))
    assert "SRA" in " ".join(each.get("error", "") for each in again.status.values()) or again.failures  # asked for and impossible: a reason, not a silent switch


def streaming_archive(monkeypatch, data, tmp_path, fail=None):
    """An archive that is slow, whose SRA files are made-up ones that fastq-dump (a stand-in) turns into the simulated reads of the three runs."""
    import fake_sra
    from wallaby import stream

    fake_sra.install(tmp_path / "bin", monkeypatch)
    monkeypatch.setattr(pipeline, "FIRST", 5000)  # the first look is at the first slice; the files that are compared with get the same look
    monkeypatch.setattr(stream, "MIN_SLICE_SPOTS", 20_000)  # two slices for a sample of 40,000 pairs. The first has to hold well over the 10,000 reads in which fastp
    monkeypatch.setattr(stream, "SLICE_BYTES", 20_000 * (4 * fake_sra.LENGTH + 70))  # finds its adapters: in 5,000 it found none, in a file it finds them (as a real first slice does)
    samples, events = fake_archive(monkeypatch, data, size_gb=1)
    downloads = []

    async def slow(files):
        return True

    async def sra_size(accession):
        return 4_000_000_000

    async def download(accession, folder, validate=True):
        downloads.append((accession, validate))
        number = accession.removeprefix("SRR")
        return fake_sra.make_sra(folder, accession, r1=str(data / f"sample_0{number}_R1.fastq.gz"), r2=str(data / f"sample_0{number}_R2.fastq.gz"),
                                 **({"fail_from": fail[1]} if fail and fail[0] == accession else {}))

    monkeypatch.setattr(fetch, "ena_is_slow", slow)
    monkeypatch.setattr(fetch, "sra_bytes", sra_size)
    monkeypatch.setattr(fetch, "download_sra", download)
    return samples, events, downloads


def test_where_the_archive_is_slow_an_sra_file_is_streamed_through_the_scan_and_gives_the_same_loci(data, tmp_path, monkeypatch):
    samples, events, downloads = streaming_archive(monkeypatch, data, tmp_path)
    reads = tmp_path / "reads"
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings_for(tmp_path / "streamed", reads=reads))
    assert not run.failures and len(run.results) == 3 and run.streaming
    assert not events and [accession for accession, _ in downloads] == ["SRR1", "SRR2", "SRR3"]  # fetched as SRA files, once each
    assert all(not validate for _, validate in downloads)  # the conversion checks every block it reads, so the slow validation is left out
    assert all(each["gb"] == pytest.approx(4 * pipeline.STREAM_HOLD + pipeline.STREAM_MARGIN_GB) for each in jobs(run, "download"))  # the file and no more
    assert not any(reads.rglob("*")) and not list(Path("/dev/shm").glob("wallaby-feed-SRR*"))  # the files and the slices are gone
    local = run_of(datasets.from_simulation(data), settings_for(tmp_path / "files"))
    assert not local.failures

    def pairs_of(results):  # the streamed samples are called SRR1 to SRR3 and the files' sample_01 to sample_03: they are matched by their number
        return {name[-1]: each for name, each in results.items()}

    streamed, files = pairs_of(run.results), pairs_of(local.results)
    assert streamed.keys() == files.keys()
    for number in streamed:  # as if the reads had been files
        for field in ("donor_pairs", "totals", "loci", "donor_depth"):
            assert json.dumps(streamed[number][field], sort_keys=True) == json.dumps(files[number][field], sort_keys=True), f"sample {number}: {field} differs"
        assert streamed[number]["quality"]["sequenced"] == files[number]["quality"]["sequenced"]


def test_a_slice_that_cannot_be_decoded_fails_that_sample_alone_and_leaves_nothing(data, tmp_path, monkeypatch):
    samples, _, _ = streaming_archive(monkeypatch, data, tmp_path, fail=("SRR2", 25000))

    async def _no_ena(_acc):
        return []

    monkeypatch.setattr(fetch, "file_report", _no_ena)
    reads = tmp_path / "reads"
    settings = replace(settings_for(tmp_path / "work", reads=reads), source="sra")
    run = run_of(replace(datasets.from_simulation(data), samples=tuple(samples)), settings)
    assert set(run.results) == {"SRR1", "SRR3"} and set(run.failures) == {"SRR2"}
    assert "could not be streamed" in run.failures["SRR2"] and "fastq-dump failed" in run.failures["SRR2"]
    assert not (settings.work / "samples" / data.name / "SRR2" / "scan" / "done.json").exists()  # a scan that was cut short is never taken for a finished one
    assert not any(reads.rglob("*")) and not list(Path("/dev/shm").glob("wallaby-feed-SRR*"))


def test_an_sra_file_that_is_streamed_asks_the_disk_for_its_own_size_only(data, tmp_path, monkeypatch):
    streaming_archive(monkeypatch, data, tmp_path)
    run = Run(datasets.from_simulation(data), settings_for(tmp_path, reads=tmp_path / "reads"), Budget(8, 12), make_pool(2))
    sample = datasets.Sample("SRR1", accession="SRR1")
    assert run.streaming and asyncio.run(run.size_of(sample)) == pytest.approx(4 * pipeline.STREAM_HOLD + pipeline.STREAM_MARGIN_GB)
    assert run.reads_folder(sample, tmp_path / "scratch") == tmp_path / "reads" / run.dataset.name / "SRR1"  # not under the work folder, which is Docker's disk
    again = Run(datasets.from_simulation(data), settings_for(tmp_path, convert="files"), Budget(8, 12), make_pool(2))
    assert not again.streaming and again.reads_folder(sample, tmp_path / "scratch") == tmp_path / "scratch" / "reads"
    with pytest.raises(ValueError, match="convert must be"):
        settings_for(tmp_path, convert="slices")
