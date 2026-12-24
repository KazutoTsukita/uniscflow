#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
import zlib
from xml.etree import ElementTree
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import unquote, urlparse

import check_input_run_coverage as coverage


MISSING_MD5_SENTINELS = {"", "na", "n/a", "nan", "null", "none", "-"}


def clean(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() == "nan":
        return ""
    return text


def normalize_expected_md5(value: object) -> str:
    text = "" if value is None else str(value).strip().lower()
    return "" if text in MISSING_MD5_SENTINELS else text


def split_urls(value: str) -> list[str]:
    return [item.strip() for item in re.split(r"[;,]", value or "") if item.strip()]


def split_metadata_values(value: str) -> list[str]:
    return [item.strip() for item in re.split(r"[;]", value or "")]


def value_at(values: list[str], index: int) -> str:
    return values[index] if index < len(values) else ""


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_url(url: str) -> str:
    if url.startswith(("http://", "https://", "ftp://")):
        return url
    if url.startswith("ftp.sra.ebi.ac.uk/"):
        return f"https://{url}"
    return f"ftp://{url}"


def output_name(run: str, raw_url: str) -> str:
    name = Path(unquote(urlparse(raw_url).path)).name
    match = re.fullmatch(
        rf"{re.escape(run)}(?:_(\d+))?\.f(?:ast)?q\.gz",
        name,
        flags=re.IGNORECASE,
    )
    if match is None:
        raise ValueError(f"FASTQ URL basename does not match run {run}: {name or raw_url}")
    return name


def stream_role(run: str, name: str) -> str:
    match = re.fullmatch(
        rf"{re.escape(run)}(?:_(\d+))?\.f(?:ast)?q\.gz",
        name,
        flags=re.IGNORECASE,
    )
    if match is None:
        raise ValueError(f"FASTQ basename does not match run {run}: {name}")
    return match.group(1) or "SE"


def fastq_integrity_check(path: Path, mode: str) -> tuple[bool, str]:
    if mode == "none":
        return True, "not_checked"
    if mode != "gzip":
        return False, f"invalid_integrity_mode:{mode}"
    try:
        with gzip.open(path, "rb") as handle:
            while handle.read(1024 * 1024):
                pass
    except Exception as exc:
        return False, f"gzip_failed:{exc}"
    return True, "gzip_ok"


def validate_fastq(
    path: Path,
    mode: str,
    expected_size: int | None = None,
    expected_md5: str = "",
) -> tuple[bool, str]:
    local_size = path.stat().st_size if path.exists() else 0
    if local_size <= 0:
        return False, f"size_check_failed;local_size={local_size}"
    if expected_size is not None and local_size != expected_size:
        return False, f"size_check_failed;local_size={local_size};expected_size={expected_size}"
    integrity_ok, integrity_reason = fastq_integrity_check(path, mode)
    reason = f"local_size={local_size};expected_size={expected_size or '-'};{integrity_reason}"
    if not integrity_ok:
        return False, f"integrity_check_failed;{reason}"
    expected_md5 = normalize_expected_md5(expected_md5)
    if expected_md5:
        observed_md5 = file_md5(path)
        reason += f";md5={observed_md5}"
        if observed_md5 != expected_md5:
            return False, f"md5_check_failed;expected_md5={expected_md5};{reason}"
    return True, reason


def download_one(
    row: dict[str, str],
    output_dir: Path,
    wget_options: str,
    fastq_integrity_check_mode: str,
    fastq_integrity_retries: int,
) -> list[dict[str, str]]:
    run = clean(row.get("run_accession"))
    sample = (
        clean(row.get(".uniscflow_resolved_sample_alias"))
        or clean(row.get("sample_alias"))
        or clean(row.get("secondary_sample_accession"))
        or run
    )
    urls = split_urls(clean(row.get("fastq_ftp")))
    expected_sizes = split_metadata_values(clean(row.get("fastq_bytes")))
    expected_md5s = split_metadata_values(clean(row.get("fastq_md5")))
    if not run or not urls:
        return [{
            "sample": sample,
            "run_accession": run,
            "read_index": "",
            "status": "failed",
            "reason": "no_fastq_ftp",
            "integrity": "",
            "path": "",
            "url": "",
        }]

    output_dir.mkdir(parents=True, exist_ok=True)
    attempts_per_url = max(1, fastq_integrity_retries + 1)
    rows: list[dict[str, str]] = []
    try:
        output_names = [output_name(run, raw_url) for raw_url in urls]
    except ValueError as exc:
        return [{
            "sample": sample,
            "run_accession": run,
            "read_index": "",
            "stream_role": "",
            "remote_basename": "",
            "status": "failed",
            "reason": f"unsafe_or_unrecognized_fastq_basename:{exc}",
            "integrity": "",
            "path": "",
            "url": "",
        }]
    if len({name.lower() for name in output_names}) != len(output_names):
        return [{
            "sample": sample,
            "run_accession": run,
            "read_index": "",
            "stream_role": "",
            "remote_basename": "",
            "status": "failed",
            "reason": "duplicate_fastq_destination_basename",
            "integrity": "",
            "path": "",
            "url": "",
        }]

    for index, raw_url in enumerate(urls, start=1):
        url = normalize_url(raw_url)
        remote_name = output_names[index - 1]
        role = stream_role(run, remote_name)
        dest = output_dir / remote_name
        partial = dest.with_name(dest.name + ".partial")
        expected_size_text = value_at(expected_sizes, index - 1)
        expected_size = int(expected_size_text) if expected_size_text.isdigit() else None
        expected_md5 = normalize_expected_md5(value_at(expected_md5s, index - 1))
        status = ""
        integrity_reason = ""
        last_error = "no_download_attempted"

        if dest.exists() and dest.stat().st_size > 0:
            valid, validation_reason = validate_fastq(
                dest,
                fastq_integrity_check_mode,
            )
            if valid:
                status = "skipped_existing"
                integrity_reason = (
                    validation_reason
                    + ";remote_compressed_size_md5_not_required_for_existing_valid_fastq"
                )
            else:
                print(
                    "[WARNING] ENA FASTQ fallback: "
                    f"ignoring invalid existing FASTQ {dest}: {validation_reason}",
                    flush=True,
                )
                try:
                    dest.unlink()
                except FileNotFoundError:
                    pass

        if not status:
            if partial.exists() and partial.stat().st_size <= 0:
                partial.unlink()
            for attempt in range(1, attempts_per_url + 1):
                if attempt == 1:
                    print(
                        f"[INFO] ENA FASTQ fallback: downloading {sample} {run} "
                        f"stream={role}: {url}",
                        flush=True,
                    )
                else:
                    print(
                        "[WARNING] ENA FASTQ fallback: "
                        f"retrying {sample} {run} stream={role} "
                        f"attempt={attempt}/{attempts_per_url}: {url}",
                        flush=True,
                    )
                command = ["wget", *wget_options.split(), "-O", str(partial), url]
                try:
                    subprocess.run(command, check=True)
                except subprocess.CalledProcessError as exc:
                    last_error = f"wget_failed:{exc.returncode}"
                    try:
                        partial.unlink()
                    except FileNotFoundError:
                        pass
                    continue

                valid, validation_reason = validate_fastq(
                    partial,
                    fastq_integrity_check_mode,
                    expected_size,
                    expected_md5,
                )
                if valid:
                    partial.replace(dest)
                    status = "downloaded"
                    integrity_reason = validation_reason
                    break
                last_error = f"invalid_fastq_after_download:{validation_reason}"
                print(
                    "[WARNING] ENA FASTQ fallback: "
                    f"downloaded FASTQ failed {fastq_integrity_check_mode} validation: "
                    f"{partial}: {validation_reason}",
                    flush=True,
                )
                try:
                    partial.unlink()
                except FileNotFoundError:
                    pass

        if not status:
            rows.append({
                "sample": sample,
                "run_accession": run,
                "read_index": role,
                "stream_role": role,
                "remote_basename": remote_name,
                "status": "failed",
                "reason": last_error,
                "integrity": integrity_reason,
                "path": str(dest),
                "url": url,
            })
            continue

        rows.append({
            "sample": sample,
            "run_accession": run,
            "read_index": role,
            "stream_role": role,
            "remote_basename": remote_name,
            "status": status,
            "reason": "ena_fastq_ftp",
            "integrity": integrity_reason,
            "path": str(dest),
            "url": url,
        })
    return rows


COUNT_FASTQ = r"""
import sys
from operator import methodcaller
def count(stream):
    at, plus = methodcaller("startswith", b"@"), methodcaller("startswith", b"+")
    records, bases, tail, carry = 0, 0, b"", []
    while True:
        block = stream.read(64 << 20)
        if not block:
            break
        lines = (tail + block).split(b"\n")
        tail = lines.pop()
        lines = carry + lines
        usable = len(lines) - len(lines) % 4
        group, carry = lines[:usable], lines[usable:]
        if not all(map(at, group[0::4])):
            return "invalid_fastq_header"
        if not all(map(plus, group[2::4])):
            return "invalid_fastq_separator"
        lengths = list(map(len, group[1::4]))
        if lengths != list(map(len, group[3::4])):
            return "sequence_quality_length_mismatch"
        records += usable // 4
        bases += sum(lengths)
    if tail or carry:
        return "incomplete_fastq_record"
    if not records:
        return "empty_fastq"
    return f"full_ok:records={records} bases={bases}"
print(count(sys.stdin.buffer))
"""
CACHE_LOCK = threading.Lock()
NCBI_LOCK = threading.Lock()
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id="
# index reads (I1/I2) are 6-12 nt; a missing read of this length or shorter is not needed for mapping
INDEX_READ_MAX = 12


NCBI_ATTEMPTS = 6


def efetch_run(run: str) -> tuple[bytes | None, str]:
    """One efetch request; returns (body, "") or (None, reason). An API key in NCBI_API_KEY is sent but never shown."""
    key = os.environ.get("NCBI_API_KEY", "").strip()
    url = EFETCH_URL + run + (f"&api_key={key}" if key else "")
    curl = shutil.which("curl")
    if curl:
        with tempfile.TemporaryDirectory() as directory:
            body = Path(directory) / "efetch.xml"
            # the URL goes in on stdin, so the key does not appear in the process list
            result = subprocess.run([curl, "-sS", "--max-time", "120", "-K", "-", "-o", str(body), "-w", "%{http_code}"],
                                    input=f'url = "{url}"\n', stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            status = result.stdout.strip()
            if result.returncode == 0 and status == "200":
                return body.read_bytes(), ""
            return None, f"HTTP {status}" if status not in {"", "000"} else f"curl exit {result.returncode}"
    try:
        with urllib.request.urlopen(url, timeout=120) as response:
            return response.read(), ""
    except urllib.error.HTTPError as exc:
        return None, f"HTTP {exc.code}"
    except Exception as exc:
        return None, type(exc).__name__


def ncbi_run_reads(run: str) -> tuple[dict | None, str]:
    """Spots, bases and reads (average length, stdev, count) of the SRA run at NCBI, technical reads included.

    Returns (reads, "") or (None, reason). Failed or unreadable answers are retried with growing waits, since
    jobs that ask at the same time can exceed NCBI's rate limit.
    """
    if not re.fullmatch(r"[SED]RR\d+", run):
        return None, f"{run} is not an SRA run accession"
    spacing = 0.12 if os.environ.get("NCBI_API_KEY", "").strip() else 0.4
    problem = ""
    for attempt in range(1, NCBI_ATTEMPTS + 1):
        if attempt > 1:
            wait = 2 ** (attempt - 1)
            time.sleep(wait + random.uniform(0, wait / 2))
        with NCBI_LOCK:
            # NCBI allows three requests per second without an API key and ten with one
            time.sleep(spacing)
            text, problem = efetch_run(run)
        if text is None:
            continue
        try:
            root = ElementTree.fromstring(text)
        except ElementTree.ParseError:
            problem = "unreadable XML"
            continue
        for element in root.iter("RUN"):
            if element.get("accession") != run:
                continue
            try:
                spots, bases = int(element.get("total_spots")), int(element.get("total_bases"))
            except (TypeError, ValueError):
                problem = "no spot and base counts for the run"
                break
            # large runs can come without per-read statistics; reads is then empty
            statistics = next((item for item in element.iter("Statistics") if item.findall("Read")), None)
            try:
                reads = sorted((int(read.get("index")), float(read.get("average")), float(read.get("stdev")), int(read.get("count")))
                               for read in (statistics.findall("Read") if statistics is not None else []))
            except (TypeError, ValueError):
                reads = []
            return {"spots": spots, "bases": bases,
                    "reads": [(average, stdev, count) for _index, average, stdev, count in reads]}, ""
        else:
            problem = "the run is missing from the answer"
    return None, f"NCBI efetch failed after {NCBI_ATTEMPTS} attempts ({problem})"


def kept_reads(lengths: list[int | None], reads: list[tuple[float, float, int]]) -> tuple[list[int], str]:
    """SRA reads that the ENA files hold, in order; ([], reason) when the files leave out more than index reads.

    The files hold either every read, or every read except index reads (fixed length <= INDEX_READ_MAX).
    """
    every = list(range(len(reads)))
    without_index = [i for i, (average, stdev, _count) in enumerate(reads) if not (stdev == 0 and average <= INDEX_READ_MAX)]
    for kept in (every, without_index):
        if len(kept) != len(lengths):
            continue
        clash = [(length, reads[i][0]) for length, i in zip(lengths, kept)
                 if length is not None and reads[i][1] == 0 and length != round(reads[i][0])]
        if not clash:
            return kept, ""
    # name the missing reads: match the files in order to reads of the same length
    matched, start = [], 0
    for length in lengths:
        hit = next((i for i in range(start, len(reads)) if length is not None and abs(length - reads[i][0]) < 1), None)
        if hit is not None:
            matched.append(hit)
            start = hit + 1
    missing = [round(reads[i][0]) for i in every if i not in matched]
    if len(matched) == len(lengths) and missing:
        return [], (f"missing read{'s' if len(missing) > 1 else ''} of {'+'.join(map(str, missing))} bp "
                    f"(only reads <= {INDEX_READ_MAX} bp may be missing)")
    shown = "+".join("?" if length is None else str(length) for length in lengths)
    return [], f"the files ({shown} bp) do not match the SRA reads ({'+'.join(str(round(r[0])) for r in reads)} bp)"


def count_fastq(path: Path) -> tuple[int, int, str]:
    """Read a gzip FASTQ to the end; returns (records, bases, reason), with zero counts when it is not valid."""
    decompress = "pigz" if shutil.which("pigz") else "gzip"
    result = subprocess.run(
        ["bash", "-c", 'set -o pipefail; "$1" -dc "$2" | "$3" -c "$4"', "count", decompress, str(path), sys.executable, COUNT_FASTQ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    reason = (result.stdout.strip().splitlines() or [""])[-1]
    match = re.fullmatch(r"full_ok:records=(\d+) bases=(\d+)", reason)
    if result.returncode != 0 or match is None:
        return 0, 0, reason or f"gzip_or_read_failed:exit_{result.returncode}"
    return int(match.group(1)), int(match.group(2)), reason


def leading_read_length(url: str) -> int | None:
    """Length of the first read of a remote gzip FASTQ, from its first bytes; None when it cannot be read."""
    try:
        curl = shutil.which("curl")
        if curl:
            data = subprocess.run([curl, "-sS", "-f", "--max-time", "120", "-r", "0-262143", url],
                                  stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True).stdout[:262144]
        else:
            request = urllib.request.Request(url, headers={"Range": "bytes=0-262143"})
            with urllib.request.urlopen(request, timeout=120) as response:
                data = response.read(262144)
        text = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
    except Exception:
        return None
    lines = text.split(b"\n")
    if len(lines) < 4 or not lines[0].startswith(b"@") or not lines[2].startswith(b"+"):
        return None
    return len(lines[1].rstrip(b"\r"))


def record_full_reads(output_dir: Path, counted: list[tuple[Path, int]]) -> None:
    """Integrity-cache rows in the form of the coverage check, so later steps do not read these files again."""
    with CACHE_LOCK:
        cache = coverage.read_integrity_cache(output_dir, coverage.FASTQ_CACHE_NAME)
        for path, records in counted:
            stat = path.stat()
            key = str(path.resolve())
            cache[key] = {
                "path": key,
                "size": str(stat.st_size),
                "mtime_ns": str(stat.st_mtime_ns),
                "ctime_ns": str(stat.st_ctime_ns),
                "mode": "full_fastq",
                "valid": "true",
                "reason": f"full_ok:records={records}",
            }
        coverage.write_integrity_cache(output_dir, list(cache.values()), coverage.FASTQ_CACHE_NAME)


def download_complete_run(
    row: dict[str, str],
    output_dir: Path,
    wget_options: str,
    fastq_integrity_retries: int,
) -> list[dict[str, str]]:
    """Take the ENA FASTQ files of a run only when together they hold every read of the SRA run.

    The files are matched in order to the reads of the SRA run at NCBI. They must hold every read, or every read
    except index reads (fixed length <= INDEX_READ_MAX); each file must have one record per spot and the files
    together every base of the reads they hold. When NCBI gives no per-read statistics, the files must hold every
    base of the run. Otherwise nothing is kept and the run is reported as incomplete.
    """
    run = clean(row.get("run_accession"))
    sample = (
        clean(row.get(".uniscflow_resolved_sample_alias"))
        or clean(row.get("sample_alias"))
        or clean(row.get("secondary_sample_accession"))
        or run
    )
    urls = split_urls(clean(row.get("fastq_ftp")))
    sizes = split_metadata_values(clean(row.get("fastq_bytes")))
    md5s = split_metadata_values(clean(row.get("fastq_md5")))

    def deferred(reason: str) -> list[dict[str, str]]:
        print(f"[ERROR] {run}: ENA FASTQ incomplete: {reason}", flush=True)
        return [{"sample": sample, "run_accession": run, "read_index": "", "stream_role": "", "remote_basename": "",
                 "status": "incomplete", "reason": reason, "integrity": "", "path": "", "url": ""}]

    try:
        names = [output_name(run, url) for url in urls]
    except ValueError as exc:
        return deferred(f"unrecognized file name ({exc})")
    roles = [stream_role(run, name) for name in names]
    if not urls:
        return deferred("ENA lists no FASTQ files")
    if "SE" in roles and len(roles) > 1:
        return deferred("an unpaired file is listed beside the numbered files")
    # ENA's read and base counts can leave out technical reads together with their files: the SRA run is the reference
    sra, problem = ncbi_run_reads(run)
    if sra is None:
        return deferred(problem)
    spots = sra["spots"]
    if spots <= 0:
        return deferred("NCBI lists no spots for the run")
    lengths = [leading_read_length(normalize_url(url)) for url in urls]
    note = ""
    if not sra["reads"]:
        # without per-read statistics only files that hold every base of the run are taken
        note = "no per-read statistics at NCBI; "
        bases = sra["bases"]
        if None not in lengths and sum(lengths) * spots != bases:
            return deferred(f"{note}ENA holds about {sum(lengths) * spots:,} of {bases:,} bases "
                            f"({'+'.join(map(str, lengths))} bp per spot from the first reads)")
    else:
        kept, problem = kept_reads(lengths, sra["reads"])
        if problem:
            return deferred(problem)
        left_out = [i for i in range(len(sra["reads"])) if i not in kept]
        if any(sra["reads"][i][2] != spots for i in left_out):
            return deferred("a missing index read is not present in every spot")
        bases = sra["bases"] - sum(round(sra["reads"][i][0]) * spots for i in left_out)
        if left_out:
            print(f"[INFO] {run}: missing index read{'s' if len(left_out) > 1 else ''} "
                  f"{'+'.join(str(round(sra['reads'][i][0])) for i in left_out)} bp: accepted", flush=True)
    reads = spots

    output_dir.mkdir(parents=True, exist_ok=True)
    partials: list[tuple[Path, Path, int, str, str]] = []
    downloading: list[Path] = []
    counted_bases = 0
    try:
        for index, url in enumerate(urls):
            dest = output_dir / names[index]
            partial = dest.with_name(dest.name + ".partial")
            downloading.append(partial)
            size_text = value_at(sizes, index)
            expected_size = int(size_text) if size_text.isdigit() else None
            expected_md5 = normalize_expected_md5(value_at(md5s, index))
            last_error = ""
            for attempt in range(1, fastq_integrity_retries + 2):
                print(f"[INFO] ENA FASTQ: downloading {sample} {run} stream={roles[index]} attempt={attempt}: {normalize_url(url)}", flush=True)
                partial.unlink(missing_ok=True)
                try:
                    subprocess.run(["wget", *wget_options.split(), "-O", str(partial), normalize_url(url)], check=True)
                except subprocess.CalledProcessError as exc:
                    last_error = f"wget_failed:{exc.returncode}"
                    continue
                valid, reason = validate_fastq(partial, "none", expected_size, expected_md5)
                if not valid:
                    last_error = reason
                    continue
                records, file_bases, reason = count_fastq(partial)
                if records == 0:
                    last_error = reason
                    continue
                break
            else:
                return deferred(f"{names[index]}: {last_error}")
            if records != reads:
                return deferred(f"{note}{names[index]} has {records:,} of {reads:,} records")
            counted_bases += file_bases
            partials.append((partial, dest, records, f"md5={expected_md5 or '-'}", normalize_url(url)))
        if counted_bases != bases:
            return deferred(f"{note}ENA holds {counted_bases:,} of {bases:,} bases")
        for partial, dest, _records, _md5, _url in partials:
            os.replace(partial, dest)
    finally:
        # files of a run that is not taken are never left behind
        for partial in downloading:
            partial.unlink(missing_ok=True)
    record_full_reads(output_dir, [(dest, records) for _partial, dest, records, _md5, _url in partials])
    print(f"[INFO] ENA FASTQ: {run} complete ({len(names)} file(s), {reads:,} reads, {bases:,} bases)", flush=True)
    return [{"sample": sample, "run_accession": run, "read_index": roles[i], "stream_role": roles[i],
             "remote_basename": names[i], "status": "downloaded", "reason": "ena_fastq_ftp_complete_run",
             "integrity": f"full_ok:records={item[2]};{item[3]}", "path": str(item[1]), "url": item[4]}
            for i, item in enumerate(partials)]


def write_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "sample",
        "run_accession",
        "read_index",
        "stream_role",
        "remote_basename",
        "status",
        "reason",
        "integrity",
        "path",
        "url",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


WGET_OPTIONS = "-c -t 20 --waitretry=100 --retry-connrefused --timeout=1000 --read-timeout=1000 --no-verbose"


def complete_runs(args: argparse.Namespace, rows: list[dict[str, str]]) -> int:
    """Every selected run must be taken whole from ENA; returns 1, with each run's reason, when any is not."""
    by_run = {clean(row.get("run_accession")).upper(): row for row in rows if clean(row.get("run_accession"))}
    wanted = sorted({clean(value).upper() for value in args.run or [] if clean(value)} or by_run)
    results: list[dict[str, str]] = []
    present = [by_run[run] for run in wanted if run in by_run]
    for run in wanted:
        if run not in by_run:
            print(f"[ERROR] {run}: ENA FASTQ incomplete: the run is not in the ENA filereport", flush=True)
            results.append({"sample": "", "run_accession": run, "read_index": "", "stream_role": "", "remote_basename": "",
                            "status": "incomplete", "reason": "not in the ENA filereport", "integrity": "", "path": "", "url": ""})
    print(f"[INFO] ENA FASTQ: checking {len(present)} run(s) for complete FASTQ files", flush=True)
    with ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as executor:
        futures = [executor.submit(download_complete_run, row, args.output_dir, WGET_OPTIONS, args.fastq_integrity_retries)
                   for row in present]
        for future in as_completed(futures):
            results.extend(future.result())
    results.sort(key=lambda row: (row.get("sample", ""), row.get("run_accession", ""), row.get("read_index", "")))
    write_manifest(args.output_dir / args.manifest_name, results)
    taken = {row["run_accession"] for row in results if row["status"] == "downloaded"}
    incomplete = sorted({row["run_accession"] for row in results if row["status"] == "incomplete"})
    print(f"[INFO] ENA FASTQ: {len(taken)} of {len(wanted)} run(s) taken complete from ENA", flush=True)
    if incomplete:
        print(f"[ERROR] ENA FASTQ incomplete for {len(incomplete)} run(s): {' '.join(incomplete)}", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Download ENA fastq_ftp files as a fallback for UniScFlow.")
    parser.add_argument("--filereport", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--max-workers", type=int, default=2)
    parser.add_argument("--manifest-name", default="ena_fastq_inputs_manifest.tsv")
    parser.add_argument("--fastq-integrity-check", choices=["gzip", "none"], default="gzip")
    parser.add_argument("--fastq-integrity-retries", type=int, default=2)
    parser.add_argument("--run", action="append", help="Restrict fallback to one missing SRR accession. Can be repeated.")
    parser.add_argument("--complete-runs-only", action="store_true", help="Keep the files of a run only when, matched to the reads of the SRA run at NCBI, they hold every read except at most index reads (<= 12 bp), one record per spot and every base of those reads; any selected run without such files makes this step fail, with its reason.")
    args = parser.parse_args()
    if args.max_workers <= 0:
        parser.error("--max-workers must be > 0")
    if args.fastq_integrity_retries < 0:
        parser.error("--fastq-integrity-retries must be >= 0")

    with args.filereport.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if args.complete_runs_only:
        return complete_runs(args, rows)
    rows = [row for row in rows if split_urls(clean(row.get("fastq_ftp")))]
    if args.run:
        selected_runs = {clean(value).upper() for value in args.run if clean(value)}
        rows = [
            row
            for row in rows
            if clean(row.get("run_accession")).upper() in selected_runs
        ]
    if not rows:
        print("[INFO] ENA FASTQ fallback: no fastq_ftp URLs found in filereport.")
        return 2

    wget_options = WGET_OPTIONS
    results: list[dict[str, str]] = []
    print(f"[INFO] ENA FASTQ fallback: downloading FASTQs for {len(rows)} run(s)", flush=True)
    with ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as executor:
        futures = {
            executor.submit(
                download_one,
                row,
                args.output_dir,
                wget_options,
                args.fastq_integrity_check,
                args.fastq_integrity_retries,
            ): row
            for row in rows
        }
        for future in as_completed(futures):
            results.extend(future.result())

    results.sort(key=lambda row: (row.get("sample", ""), row.get("run_accession", ""), row.get("read_index", "")))
    manifest = args.output_dir / args.manifest_name
    write_manifest(manifest, results)
    summary = {
        "mode": "ena_fastq_fallback",
        "manifest": str(manifest),
        "files": len(results),
        "failed_files": sum(1 for row in results if row.get("status") == "failed"),
        "ok_files": sum(1 for row in results if row.get("status") in {"downloaded", "skipped_existing"}),
        "runs": len({row.get("run_accession") for row in results}),
    }
    (args.output_dir / ".uniscflow_ena_fastq_fallback.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(f"[INFO] ENA FASTQ fallback manifest: {manifest}", flush=True)

    if summary["failed_files"]:
        if summary["ok_files"]:
            print(
                f"[ERROR] ENA FASTQ fallback was incomplete: "
                f"ok={summary['ok_files']}, failed={summary['failed_files']}",
                file=sys.stderr,
            )
            return 1
        print(f"[ERROR] ENA FASTQ fallback failed for {summary['failed_files']} file(s)", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
