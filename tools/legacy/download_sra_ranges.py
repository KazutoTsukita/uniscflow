#!/usr/bin/env python3
"""Download one SRA archive from the AWS Open Data mirror over several HTTP range requests.

Every range is written at its own offset of one staging file, so the archive is never copied again. A small
progress file per range records the bytes written, and an interrupted download resumes from there.
"""
from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


BLOCK = 4 << 20
MIN_PART = 8 << 20
SAVE_EVERY = 64 << 20


def remote_size(url: str, timeout: float) -> int:
    request = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(request, timeout=timeout) as response:
        length = response.headers.get("Content-Length")
        ranges = response.headers.get("Accept-Ranges", "")
    if length is None or not length.isdigit():
        raise RuntimeError("the server did not report the file size")
    if ranges.lower() != "bytes":
        raise RuntimeError("the server does not accept range requests")
    return int(length)


def split(size: int, connections: int) -> list[tuple[int, int]]:
    count = max(1, min(connections, math.ceil(size / MIN_PART)))
    step = math.ceil(size / count)
    return [(start, min(start + step, size) - 1) for start in range(0, size, step)]


def progress_path(staging: Path, index: int, count: int) -> Path:
    return staging.parent / f"{staging.name}.range{index}of{count}"


def read_progress(path: Path, want: int) -> int:
    try:
        have = int(path.read_text().strip() or 0)
    except (OSError, ValueError):
        return 0
    return have if 0 <= have <= want else 0


def write_progress(path: Path, have: int) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(f"{have}\n")
    temporary.replace(path)


def copy_stream(stream, fd: int, offset: int, have: int, want: int, progress: Path) -> int:
    saved = have
    while have < want:
        block = stream.read(min(BLOCK, want - have))
        if not block:
            break
        os.pwrite(fd, block, offset + have)
        have += len(block)
        if have - saved >= SAVE_EVERY:
            write_progress(progress, have)
            saved = have
    write_progress(progress, have)
    return have


def fetch(url: str, fd: int, progress: Path, start: int, end: int, timeout: float, retries: int, wait: float) -> None:
    want = end - start + 1
    curl = shutil.which("curl")
    for attempt in range(retries + 1):
        have = read_progress(progress, want)
        if have == want:
            return
        error = ""
        if curl:
            # curl moves data far faster than urllib on fast links
            command = [curl, "-sS", "-f", "--connect-timeout", "60", "--speed-time", str(int(timeout)),
                       "--speed-limit", "1024", "-r", f"{start + have}-{end}", url]
            process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            try:
                have = copy_stream(process.stdout, fd, start, have, want, progress)
            finally:
                process.stdout.close()
                _out, err = process.communicate()
            error = f"curl exit {process.returncode}: {err.decode(errors='replace').strip()[-300:]}"
        else:
            request = urllib.request.Request(url, headers={"Range": f"bytes={start + have}-{end}"})
            try:
                with urllib.request.urlopen(request, timeout=timeout) as response:
                    if response.status != 206:
                        raise RuntimeError(f"range request returned HTTP {response.status}")
                    have = copy_stream(response, fd, start, have, want, progress)
            except urllib.error.HTTPError as exc:
                if exc.code < 500 and exc.code != 429:
                    raise
                error = f"HTTP {exc.code}"
            except (OSError, RuntimeError) as exc:
                error = str(exc)
        if have == want:
            return
        if attempt == retries:
            raise RuntimeError(f"{progress.name}: {have} of {want} bytes after {retries + 1} attempts; {error}")
        time.sleep(wait)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--connections", type=int, default=8)
    parser.add_argument("--retries", type=int, default=20)
    parser.add_argument("--wait", type=float, default=30.0)
    parser.add_argument("--timeout", type=float, default=1000.0)
    args = parser.parse_args()
    if args.connections < 1:
        parser.error("--connections must be >= 1")

    dest = args.output
    name = dest.name
    try:
        size = remote_size(args.url, args.timeout)
    except urllib.error.HTTPError as exc:
        print(f"[ERROR] {name}: HTTP {exc.code} for {args.url}", file=sys.stderr)
        return 8
    except (OSError, RuntimeError) as exc:
        print(f"[ERROR] {name}: {exc}", file=sys.stderr)
        return 4
    if size == 0:
        print(f"[ERROR] {name}: the archive is empty", file=sys.stderr)
        return 3
    if dest.exists() and dest.stat().st_size == size:
        print(f"[INFO] {name}: already complete ({size:,} bytes)")
        return 0

    staging = dest.parent / f".{name}.download"
    ranges = split(size, args.connections)
    progress = [progress_path(staging, index, len(ranges)) for index in range(len(ranges))]
    for path in dest.parent.glob(f".{name}.download.range*.tmp"):
        path.unlink(missing_ok=True)
    stale = [path for path in dest.parent.glob(f".{name}.*") if path != staging and path not in progress]
    if staging.exists() and staging.stat().st_size != size:
        stale.append(staging)
    if stale:
        # parts of an earlier layout or of a different split cannot be resumed
        for path in stale + progress:
            path.unlink(missing_ok=True)
        staging.unlink(missing_ok=True)
    fd = os.open(staging, os.O_RDWR | os.O_CREAT, 0o644)
    started = time.monotonic()
    try:
        os.ftruncate(fd, size)
        with ThreadPoolExecutor(max_workers=len(ranges)) as pool:
            jobs = [pool.submit(fetch, args.url, fd, path, start, end, args.timeout, args.retries, args.wait)
                    for path, (start, end) in zip(progress, ranges)]
            errors = [job.exception() for job in jobs if job.exception() is not None]
        os.fsync(fd)
    finally:
        os.close(fd)
    if errors:
        print(f"[ERROR] {name}: {errors[0]}", file=sys.stderr)
        return 4
    if staging.stat().st_size != size:
        print(f"[ERROR] {name}: assembled {staging.stat().st_size} bytes, expected {size}", file=sys.stderr)
        return 3
    staging.replace(dest)
    for path in progress:
        path.unlink(missing_ok=True)
    seconds = max(time.monotonic() - started, 1e-3)
    print(f"[INFO] {name}: {size:,} bytes over {len(ranges)} connections ({size / seconds / 1e6:.1f} MB/s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
