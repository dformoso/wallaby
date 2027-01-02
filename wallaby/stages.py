"""Runs programs joined by pipes, each as a process of its own.

Written this way, and not as one shell command with pipes, every program has its own exit code and its own
CPU time. When something fails, the first program to fail is named, not whichever one happened to be last, and
a run can say how many CPU seconds each step took, which is what shows where a pipeline is held up.
"""
import asyncio
import json
import os
import shutil
import signal
import subprocess
import time
from dataclasses import asdict, dataclass
from pathlib import Path


class StageError(RuntimeError):
    pass


def free_gb(path):
    """Free space in gigabytes on the disk that holds `path`, which need not exist yet."""
    path = Path(path)
    while not path.exists() and path != path.parent:
        path = path.parent
    return shutil.disk_usage(path).free / 1e9


def replace_file(source, target, attempts=6):
    """Moves `source` over `target`, retrying brief PermissionError refusals on Windows/synced folders."""
    for attempt in range(attempts):
        try:
            os.replace(source, target)
            return
        except PermissionError:
            if attempt == attempts - 1:
                raise
            time.sleep(0.05 * (attempt + 1))


def write_json(path, document, *, indent=None):
    """Writes JSON atomically via a PID-scoped temp file, unlinking the temp file on failure."""
    path = os.fspath(path)
    tmp = f"{path}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as file:
            if indent is None:
                json.dump(document, file, separators=(",", ":"))
            else:
                json.dump(document, file, indent=indent)
                file.write("\n")
        replace_file(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


@dataclass
class Stage:
    name: str
    code: int
    seconds: float  # from the start of the chain to this program finishing
    cpu_seconds: float  # user and system time
    memory_mb: float  # largest resident size

    def summary(self):
        return asdict(self)


def wait_for(process, started):
    """Waits for one process and returns how it ended, with the CPU time it used."""
    name = Path(str(process.args[0])).name
    try:
        _, status, usage = os.wait4(process.pid, 0)
    except ChildProcessError:  # already reaped elsewhere: its result is lost, so say that and not that it succeeded
        process.returncode = -1
        return Stage(name, -1, round(time.monotonic() - started, 2), 0.0, 0.0)
    process.returncode = os.waitstatus_to_exitcode(status)
    return Stage(name, process.returncode, round(time.monotonic() - started, 2),
                 round(usage.ru_utime + usage.ru_stime, 2), round(usage.ru_maxrss / 1024, 1))


def stop(processes):
    """Kills the process group of any process that is still going (falling back to PID). Popen.kill() would
    poll them, which could take the exit status away from the thread waiting for it, so the signal is sent directly."""
    for process in processes:
        if process.returncode is None:
            try:
                if hasattr(os, "killpg"):
                    os.killpg(process.pid, signal.SIGKILL)
                else:
                    os.kill(process.pid, signal.SIGKILL)
            except OSError:
                try:
                    os.kill(process.pid, signal.SIGKILL)
                except OSError:
                    pass


def start_chain(commands, errors):
    """Starts every command with its output piped to the next one's input, and returns the processes."""
    processes, previous = [], None
    for number, command in enumerate(commands):
        last = number == len(commands) - 1
        read, write = (None, subprocess.DEVNULL) if last else os.pipe()
        try:
            process = subprocess.Popen(
                [str(each) for each in command],
                stdin=previous,
                stdout=write,
                stderr=errors,
                start_new_session=True,
            )
        except OSError as error:
            for descriptor in (previous, None if last else read, None if last else write):
                if descriptor is not None:
                    os.close(descriptor)
            stop(processes)
            for each in processes:
                each.wait()
            raise StageError(f"could not start {command[0]}: {error}") from error
        processes.append(process)
        if previous is not None:
            os.close(previous)  # the parent keeps neither end of a pipe that its children use
        if not last:
            os.close(write)
        previous = read
    return processes


async def run_chain(commands, log, label):
    """Runs the commands as a pipe and returns a Stage for each, in order.

    The last command's output is thrown away: it is expected to write a file. All error output goes to `log`.
    If a program fails the others are stopped and the error names the one that failed first. If the caller is
    cancelled the programs are stopped too.
    """
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with open(log, "wb") as errors:
        processes = start_chain(commands, errors)
        waiting = {asyncio.ensure_future(asyncio.to_thread(wait_for, process, started)): number
                   for number, process in enumerate(processes)}
        stages, failures = [None] * len(processes), []
        try:
            while waiting:
                done, _ = await asyncio.wait(waiting, return_when=asyncio.FIRST_COMPLETED)
                for future in done:
                    number = waiting.pop(future)
                    stage = stages[number] = future.result()
                    broken_pipe = stage.code == -signal.SIGPIPE  # a program that stopped reading is not the one that failed
                    if stage.code and not broken_pipe:
                        failures.append(stage)
                if failures:
                    stop(processes)
        except BaseException:  # including being cancelled
            stop(processes)
            await asyncio.gather(*waiting, return_exceptions=True)
            raise
    if failures:
        first = min(failures, key=lambda each: each.seconds)  # the earliest, whatever order they were noticed in
        tail = Path(log).read_bytes()[-1500:].decode(errors="replace")
        raise StageError(f"{label}: {first.name} failed with exit code {first.code}:\n{tail}")
    return stages
