"""Plans a run before it starts: when each sample's reads would be fetched, scanned and deleted, how much disk that takes,
and what limits the run.

It plays the same rules as the real run (pipeline.Run with scheduler.Space): samples are fetched in the order they are
listed, a sample's reads stay on disk from the start of its download until its scan is over, the number of samples in
flight and the bytes on disk are limited, downloads share the line between them, and scans share the threads. The figures
it needs are the sizes of the samples, the speed of the line and what a scan costs. Treat the output as a model: the real
run measures all three and shows them on its page.
"""
from collections import deque

BYTES_PER_PAIR = 200  # of gzipped FASTQ, when a sample's number of pairs is not known (Illumina, 100 to 150 bases)


def simulate(samples, *, mbit, threads, scan_threads, downloads, disk_gb, in_flight, scan_cpu_s_per_mpair,
             efficiency=0.8, after_s=30.0):
    """When each sample is downloaded, scanned and done, if they are taken in the order given.

    `samples` is a list of {"name", "gb", "pairs"}. `mbit` is the speed of the line, `scan_cpu_s_per_mpair` the CPU seconds a
    scan spends on a million pairs and `efficiency` how much of the threads it keeps busy. `after_s` is the time the steps
    after the scan take, which hold neither disk nor a scan's threads.
    Returns {"rows": [...], "summary": {...}}, with times in seconds from the start.
    """
    count = len(samples)
    bandwidth = mbit / 8 / 1000  # gigabytes a second
    scan_slots = max(1, threads // max(1, scan_threads))
    duration = [each["pairs"] / 1e6 * scan_cpu_s_per_mpair / (scan_threads * efficiency) for each in samples]
    rows = [{"name": each["name"], "gb": each["gb"], "pairs": each["pairs"]} for each in samples]
    queue, downloading, waiting, scanning, held = deque(range(count)), {}, [], {}, {}
    free, holding, now, peak = float(disk_gb), 0, 0.0, 0.0
    spans = []  # (start, end, downloading, scans running, held back by the disk or the samples in flight)
    while queue or downloading or waiting or scanning:
        while queue and holding < in_flight and len(downloading) < downloads:  # the next sample's turn, if there is room
            number = queue[0]
            need = min(samples[number]["gb"], disk_gb)
            if free + 1e-9 < need:
                break
            queue.popleft()
            free -= need
            holding += 1
            held[number] = need
            downloading[number] = samples[number]["gb"]
            rows[number]["download_start"] = now
        while waiting and len(scanning) < scan_slots:
            number = waiting.pop(0)
            scanning[number] = now + duration[number]
            rows[number]["scan_start"] = now
        peak = max(peak, disk_gb - free)
        events = []
        share = bandwidth / len(downloading) if downloading else 0.0
        if downloading:
            events.append(now + min(remaining / share for remaining in downloading.values()))
        if scanning:
            events.append(min(scanning.values()))
        if not events:
            raise ValueError("the plan cannot go on: a sample waits for room that no other sample will give back")
        later = min(events)
        span = later - now
        spans.append((now, later, bool(downloading), len(scanning), bool(queue) and len(downloading) < downloads))
        for number in list(downloading):
            downloading[number] -= share * span
            if downloading[number] <= 1e-9:
                del downloading[number]
                rows[number]["download_end"] = later
                waiting.append(number)
        now = later
        for number in [each for each, end in scanning.items() if end <= now + 1e-9]:
            del scanning[number]
            rows[number]["scan_end"] = now
            rows[number]["done"] = now + after_s
            free += held[number]
            holding -= 1
    total = max((row["done"] for row in rows), default=0.0)
    # judge what limits the run where both the line and the scans can be busy: from the first scan to the last download
    first_scan = min((row["scan_start"] for row in rows), default=0.0)
    last_download = max((row["download_end"] for row in rows), default=0.0)
    window = (first_scan, last_download) if last_download > first_scan else (0.0, now)
    network = scanning_share = held_back = covered = 0.0
    for begin, end, loading, running, blocked in spans:
        inside = min(end, window[1]) - max(begin, window[0])
        if inside > 0:
            covered += inside
            network += inside if loading else 0.0
            scanning_share += inside * running / scan_slots
            held_back += inside if blocked else 0.0
    network_share, scan_share, blocked_share = (network / covered, scanning_share / covered, held_back / covered) if covered else (0.0,) * 3
    if scan_share >= 0.85 and network_share >= 0.85:
        limit = "both the line and the CPU, which is as good as it gets"
    elif scan_share >= 0.85:
        limit = "the CPU: the scans never stop, and the downloads wait because going further ahead would gain nothing"
    elif network_share >= 0.85:
        limit = "the line: downloads never stop and the scans wait for reads"
    elif blocked_share > 0.25:
        limit = (f"the disk or the number of samples in flight: downloads wait for room {blocked_share:.0%} of the time while "
                 "the scans are not kept busy, so more disk (--disk-gb) or more samples in flight (--in-flight) would help")
    else:
        limit = "neither the line nor the CPU is kept busy; the run is too short or too small to fill either"
    return {"rows": rows, "summary": {
        "seconds": total, "peak_disk_gb": peak, "total_gb": sum(each["gb"] for each in samples),
        "network_busy_share": network_share, "scan_busy_share": scan_share, "blocked_share": blocked_share, "limit": limit,
        "scans_at_once": scan_slots, "samples": count, "last_download": last_download, "drain_seconds": max(0.0, total - last_download)}}


def clock(seconds):
    """3725 seconds as 1:02:05."""
    seconds = int(round(seconds))
    return f"{seconds // 3600}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def format_plan(plan, assumptions):
    """The plan as text: assumptions, one line a sample, and what limits the run."""
    rows, summary = plan["rows"], plan["summary"]
    lines = [assumptions, ""]
    lines.append(f"{'#':>3}  {'sample':<14} {'GB':>7} {'Mpairs':>7}  {'download':>17}  {'scan ends':>9}  {'done':>9}")
    for number, row in enumerate(rows, 1):
        span = f"{clock(row['download_start'])}-{clock(row['download_end'])}"
        lines.append(f"{number:>3}  {row['name'][:14]:<14} {row['gb']:>7.1f} {row['pairs'] / 1e6:>7.1f}  {span:>17}  "
                     f"{clock(row['scan_end']):>9}  {clock(row['done']):>9}")
    lines += ["", f"{summary['samples']} samples, {summary['total_gb']:,.0f} GB to fetch, the last download ends at {clock(summary['last_download'])} "
              f"and all is done after {clock(summary['seconds'])} ({clock(summary['drain_seconds'])} of scanning after the last download).",
              f"At most {summary['peak_disk_gb']:,.0f} GB of reads on disk at once. While both can be busy (from the first scan to the last "
              f"download) the line is busy {summary['network_busy_share']:.0%} of the time and the scans {summary['scan_busy_share']:.0%}.",
              f"What limits the run: {summary['limit']}."]
    return "\n".join(lines)
