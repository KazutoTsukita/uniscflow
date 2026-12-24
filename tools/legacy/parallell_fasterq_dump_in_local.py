#!/usr/bin/env python3
import os
import signal
import socket
import subprocess
import glob
import gzip
from concurrent.futures import ThreadPoolExecutor
import argparse
import shutil
import sys
import time
import threading
import re
from datetime import datetime
from pathlib import Path

import check_input_run_coverage as coverage

LOG_LOCK = threading.Lock()
CACHE_LOCK = threading.Lock()
# Uncompressed FASTQ from fasterq-dump, including its temporary files, relative to the SRA archive.
FASTQ_EXPANSION = 25
WORKDIR_PREFIX = "uniscflow_fasterq_"


class FastWorkdir:
    """A fast scratch directory (such as /dev/shm) shared by the conversions of this process."""

    def __init__(self, path, budget_bytes):
        self.path = path
        self.budget = budget_bytes
        self.reserved = 0
        self.lock = threading.Lock()
        self.active = set()

    def reserve(self, need):
        with self.lock:
            free = shutil.disk_usage(self.path).free
            limit = free if self.budget is None else min(free, self.budget - self.reserved)
            if need > limit:
                return False
            self.reserved += need
            return True

    def release(self, need):
        with self.lock:
            self.reserved -= need

    def make(self, srr_id):
        path = os.path.join(self.path, f"{WORKDIR_PREFIX}{srr_id}_{socket.gethostname()}_{os.getpid()}")
        os.makedirs(path, exist_ok=True)
        with self.lock:
            self.active.add(path)
        return path

    def remove(self, path):
        shutil.rmtree(path, ignore_errors=True)
        with self.lock:
            self.active.discard(path)

    def remove_all(self):
        for path in list(self.active):
            shutil.rmtree(path, ignore_errors=True)

    def remove_stale(self):
        """Remove directories of conversions on this host whose process no longer exists."""
        host = socket.gethostname()
        removed = []
        for name in os.listdir(self.path):
            match = re.fullmatch(rf"{WORKDIR_PREFIX}SRR\d+_(.+)_(\d+)", name)
            if not match or match.group(1) != host or int(match.group(2)) == os.getpid():
                continue
            try:
                os.kill(int(match.group(2)), 0)
                continue
            except ProcessLookupError:
                pass
            except PermissionError:
                continue
            shutil.rmtree(os.path.join(self.path, name), ignore_errors=True)
            removed.append(name)
        return removed


WORKDIR = None


def now_stamp():
    return datetime.now().isoformat(timespec="seconds")


def clean_field(value):
    return str(value).replace("\t", " ").replace("\n", " ").replace("\r", " ")


def write_log(log_file, level, step, srr_id, message, **fields):
    detail = "; ".join(f"{key}={clean_field(value)}" for key, value in fields.items() if value is not None)
    row = [
        now_stamp(),
        level,
        step,
        srr_id or "-",
        clean_field(message),
        detail,
    ]
    with LOG_LOCK:
        with open(log_file, "a") as file:
            file.write("\t".join(row) + "\n")


def init_log(log_file, directory_path, output_dir, final_output_dir, max_workers, parallel, srr_count, settings=None):
    with LOG_LOCK:
        with open(log_file, "a") as file:
            file.write(f"# uniscflow SRR processing log started_at={now_stamp()}\n")
            file.write(f"# directory_path={directory_path}\n")
            file.write(f"# output_dir={output_dir}\n")
            file.write(f"# final_output_dir={final_output_dir}\n")
            file.write(f"# max_workers={max_workers} parallel={parallel} srr_count={srr_count}\n")
            if settings:
                file.write("# " + " ".join(f"{key}={value}" for key, value in settings.items()) + "\n")
            file.write("timestamp\tlevel\tstep\tsrr\tmessage\tdetails\n")


def output_tail(stdout, stderr, max_chars=1200):
    combined = "\n".join(part for part in [stdout, stderr] if part)
    if len(combined) <= max_chars:
        return combined
    return combined[-max_chars:]


def has_important_tool_message(text):
    lowered = (text or "").lower()
    return any(token in lowered for token in ["error", "failed", "warning", "warn"])


def console(level, message):
    print(f"[{level}] {message}", flush=True)


def validate_gzip_fastq(path):
    records = 0
    line_count = 0
    try:
        with gzip.open(path, "rb") as handle:
            for line_count, line in enumerate(handle, start=1):
                position = (line_count - 1) % 4
                if position == 0:
                    if not line.startswith(b"@"):
                        return False, f"record_{records + 1}_header_missing_at_line_{line_count}"
                    records += 1
                elif position == 2 and not line.startswith(b"+"):
                    return False, f"record_{records}_separator_missing_at_line_{line_count}"
    except Exception as exc:
        return False, f"gzip_or_read_failed:{exc}"
    if line_count == 0:
        return False, "empty_fastq"
    if line_count % 4 != 0:
        return False, f"incomplete_fastq_record:lines={line_count}"
    return True, f"gzip_ok:records={records}"


def run_file_matches(path, srr_id):
    """Return true only for files belonging to exactly one SRR accession."""
    name = os.path.basename(path)
    return re.match(rf"^{re.escape(srr_id)}(?:$|[._])", name, flags=re.IGNORECASE) is not None


def run_fastq_files(output_dir, srr_id):
    pattern = re.compile(rf"^{re.escape(srr_id)}(?:_\d+)?\.fastq$", flags=re.IGNORECASE)
    return sorted(
        os.path.join(output_dir, name)
        for name in os.listdir(output_dir)
        if pattern.fullmatch(name) and os.path.isfile(os.path.join(output_dir, name))
    )

# Move files when an error occurs
def move_to_failed_dir(directory_path, srr_id):
    failed_dir = os.path.join(directory_path, "failed")
    if not os.path.exists(failed_dir):
        os.makedirs(failed_dir)

    moved = 0
    for file in sorted(glob.glob(f"{directory_path}/*")):
        if not os.path.isfile(file) or not run_file_matches(file, srr_id):
            continue
        shutil.move(file, failed_dir)
        moved += 1
    return moved

_WORKDIR_USE = {}


def release_workdir(srr_id):
    use = _WORKDIR_USE.pop(srr_id, None)
    if use and WORKDIR is not None:
        WORKDIR.remove(use[0])
        WORKDIR.release(use[1])


def fasterq_dump(srr_path, dump_dir, threads, temp_dir=None):
    command = ["fasterq-dump", srr_path, "-O", dump_dir, "-e", str(threads), "-p", "--include-technical"]
    if temp_dir:
        command += ["-t", temp_dir]
    return subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def run_fasterq_dump(srr_path, srr_id, output_dir, threads, log_file):
    """Convert in the fast work directory when the expected FASTQ fits, otherwise next to the archive."""
    if WORKDIR is not None:
        need = os.path.getsize(srr_path) * FASTQ_EXPANSION
        if WORKDIR.reserve(need):
            try:
                dump_dir = WORKDIR.make(srr_id)
                _WORKDIR_USE[srr_id] = (dump_dir, need)
                write_log(log_file, "INFO", "fasterq-dump", srr_id, "converting in the work directory", path=dump_dir,
                          reserved_bytes=need)
                return dump_dir, fasterq_dump(srr_path, dump_dir, threads, dump_dir)
            except (OSError, subprocess.CalledProcessError) as e:
                if srr_id not in _WORKDIR_USE:
                    WORKDIR.release(need)
                write_log(log_file, "WARNING", "fasterq-dump", srr_id,
                          "conversion in the work directory failed; converting next to the archive",
                          error=e, output_tail=output_tail(getattr(e, "stdout", ""), getattr(e, "stderr", ""), 600))
                console("WARNING", f"{srr_id}: conversion in the work directory failed; retrying next to the archive")
                release_workdir(srr_id)
        else:
            write_log(log_file, "INFO", "fasterq-dump", srr_id, "expected FASTQ does not fit the work directory",
                      needed_bytes=need)
    return output_dir, fasterq_dump(srr_path, output_dir, threads)


# Run fasterq-dump and record errors
def fasterqdump_srr(srr_path, output_dir, parallel, final_output_dir, log_file, directory_path,
                    fasterq_threads=None, compress_threads=None, compress_level=None):
    srr_id = os.path.basename(srr_path).split('.')[0]
    started = time.monotonic()
    write_log(log_file, "INFO", "fasterq-dump", srr_id, "started", source=srr_path)
    console("INFO", f"{srr_id}: fasterq-dump started")
    try:
        # FASTQ files left by an interrupted conversion are rebuilt from the archive.
        for stale in run_fastq_files(output_dir, srr_id):
            os.remove(stale)
            write_log(log_file, "WARNING", "cleanup", srr_id, "removed FASTQ left by an interrupted conversion", path=stale)
        dump_dir, result = run_fasterq_dump(srr_path, srr_id, output_dir, fasterq_threads or parallel, log_file)
        fastq_files = run_fastq_files(dump_dir, srr_id)
        if not fastq_files:
            raise RuntimeError(f"fasterq-dump returned success but produced no FASTQ files for {srr_id}")
        write_log(
            log_file,
            "INFO",
            "fasterq-dump",
            srr_id,
            "completed",
            duration_sec=f"{time.monotonic() - started:.1f}",
            fastq_files=len(fastq_files),
        )
        if has_important_tool_message(result.stderr):
            write_log(log_file, "WARNING", "fasterq-dump", srr_id, "tool warning", text=output_tail("", result.stderr, 600))
        console("INFO", f"{srr_id}: fasterq-dump completed ({len(fastq_files)} FASTQ files)")

        gzip_stats = gzip_fastq_files(
            dump_dir,
            srr_id,
            final_output_dir,
            log_file,
            compress_threads or parallel,
            fastq_files=fastq_files,
            compress_level=compress_level,
        )
        # The archive is removed only after every FASTQ file of the run is compressed and moved, so a run
        # with an archive left in the temporary directory is always converted again.
        os.remove(srr_path)
        write_log(log_file, "INFO", "cleanup", srr_id, "removed SRR archive", path=srr_path)
        release_workdir(srr_id)
        write_log(
            log_file,
            "INFO",
            "srr",
            srr_id,
            "completed",
            duration_sec=f"{time.monotonic() - started:.1f}",
            compressed=gzip_stats["compressed"],
            skipped=gzip_stats["skipped"],
        )
        console("INFO", f"{srr_id}: completed")
        return True
    except subprocess.CalledProcessError as e:
        release_workdir(srr_id)
        moved = move_to_failed_dir(directory_path, srr_id)
        write_log(
            log_file,
            "ERROR",
            "srr",
            srr_id,
            "failed",
            returncode=e.returncode,
            duration_sec=f"{time.monotonic() - started:.1f}",
            moved_to_failed=moved,
            output_tail=output_tail(e.stdout, e.stderr),
        )
        console("ERROR", f"{srr_id}: failed; moved {moved} files to failed/")
        return False
    except Exception as e:
        release_workdir(srr_id)
        moved = move_to_failed_dir(directory_path, srr_id)
        write_log(
            log_file,
            "ERROR",
            "srr",
            srr_id,
            "failed",
            duration_sec=f"{time.monotonic() - started:.1f}",
            moved_to_failed=moved,
            error=e,
        )
        console("ERROR", f"{srr_id}: failed; moved {moved} files to failed/")
        return False


def record_validated(final_output_dir, paths_and_reasons):
    """Add validated files to the integrity cache of the project, so the coverage check does not read them again."""
    project_dir = Path(final_output_dir)
    with CACHE_LOCK:
        cache = coverage.read_integrity_cache(project_dir, coverage.FASTQ_CACHE_NAME)
        for path, reason in paths_and_reasons:
            key = str(Path(path).resolve())
            stat = os.stat(key)
            cache[key] = {
                "path": key,
                "size": str(stat.st_size),
                "mtime_ns": str(stat.st_mtime_ns),
                "ctime_ns": str(stat.st_ctime_ns),
                "mode": "full_fastq",
                "valid": "true",
                "reason": reason,
            }
        coverage.write_integrity_cache(project_dir, list(cache.values()), coverage.FASTQ_CACHE_NAME)


# The check of check_input_run_coverage.validate_gzip_fastq (header, separator, sequence and quality of equal length,
# complete records), run in its own process on the compressed stream as it is written; pigz -dc catches gzip errors.
FASTQ_CHECK = r"""
import sys
from operator import methodcaller
def check(stream):
    at, plus = methodcaller("startswith", b"@"), methodcaller("startswith", b"+")
    records, tail, carry = 0, b"", []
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
        if list(map(len, group[1::4])) != list(map(len, group[3::4])):
            return "sequence_quality_length_mismatch"
        records += usable // 4
    if tail or carry:
        return "incomplete_fastq_record"
    if not records:
        return "empty_fastq"
    return f"full_ok:records={records}"
reason = check(sys.stdin.buffer)
print(reason)
sys.exit(0 if reason.startswith("full_ok:") else 1)
"""
COMPRESS_AND_CHECK = 'set -o pipefail; pigz -p "$1" $2 -c "$3" | tee "$4" | pigz -dc | "$5" -c "$6"'


def compress_and_check(file, destination, threads, compress_level):
    """Compress to destination and check the written stream in the same pass; returns (result, valid, reason)."""
    level = f"-{compress_level}" if compress_level else ""
    result = subprocess.run(
        ["bash", "-c", COMPRESS_AND_CHECK, "compress", str(threads), level, file, destination, sys.executable, FASTQ_CHECK],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    reason = (result.stdout.strip().splitlines() or [""])[-1]
    if result.returncode == 0 and reason.startswith("full_ok:"):
        return result, True, reason
    return result, False, reason or f"gzip_or_read_failed:exit_{result.returncode}"


# Compress FASTQ files with gzip and record errors. The files of a run are compressed at the same time,
# written next to their final place under a hidden name, validated in parallel and then renamed.
def gzip_fastq_files(output_dir, srr_id, final_output_dir, log_file, parallel, fastq_files=None, compress_level=None):
    fastq_files = list(fastq_files) if fastq_files is not None else run_fastq_files(output_dir, srr_id)
    write_log(log_file, "INFO", "gzip", srr_id, "started", fastq_files=len(fastq_files))
    stats = {"compressed": 0, "skipped": 0}
    pending = []
    for file in fastq_files:
        output_compressed_file = os.path.join(final_output_dir, os.path.basename(file) + ".gz")
        if os.path.exists(output_compressed_file):
            valid, validation_reason = validate_gzip_fastq(output_compressed_file)
            if valid:
                stats["skipped"] += 1
                os.remove(file)
                write_log(
                    log_file,
                    "INFO",
                    "gzip",
                    srr_id,
                    "validated and reused existing output",
                    output=output_compressed_file,
                    integrity=validation_reason,
                )
                continue
            write_log(
                log_file,
                "WARNING",
                "gzip",
                srr_id,
                "removed invalid existing output",
                output=output_compressed_file,
                integrity=validation_reason,
            )
            os.remove(output_compressed_file)
        partial = os.path.join(final_output_dir, f".{os.path.basename(output_compressed_file)}.partial")
        pending.append((file, partial, output_compressed_file))

    if pending:
        # Threads follow file size, so the largest file does not finish long after the others.
        sizes = [max(os.path.getsize(file), 1) for file, _partial, _output in pending]
        threads = [max(1, round(parallel * size / sum(sizes))) for size in sizes]
        gzip_started = time.monotonic()
        try:
            with ThreadPoolExecutor(max_workers=len(pending)) as executor:
                checked = list(executor.map(
                    lambda item: compress_and_check(item[0][0], item[0][1], item[1], compress_level),
                    zip(pending, threads)))
            results = [result for result, _valid, _reason in checked]
            verdicts = [(valid, reason) for _result, valid, reason in checked]
        except Exception:
            for _file, partial, _output in pending:
                if os.path.exists(partial):
                    os.remove(partial)
            raise
        invalid = [(partial, reason) for (_file, partial, _output), (valid, reason) in zip(pending, verdicts) if not valid]
        if invalid:
            for _file, partial, _output in pending:
                os.remove(partial)
            raise RuntimeError("Compressed FASTQ failed integrity validation: "
                               + "; ".join(f"{os.path.basename(partial)}: {reason}" for partial, reason in invalid))
        for (file, partial, output_compressed_file), result, (_valid, validation_reason), file_threads in zip(
                pending, results, verdicts, threads):
            os.replace(partial, output_compressed_file)
            os.remove(file)
            stats["compressed"] += 1
            write_log(
                log_file,
                "INFO",
                "gzip",
                srr_id,
                "compressed and moved",
                input=file,
                output=output_compressed_file,
                duration_sec=f"{time.monotonic() - gzip_started:.1f}",
                threads=file_threads,
                integrity=validation_reason,
            )
            if has_important_tool_message(result.stderr):
                write_log(log_file, "WARNING", "gzip", srr_id, "tool warning", text=output_tail("", result.stderr, 600))
        record_validated(final_output_dir, [(output, reason) for (_file, _partial, output), (_valid, reason)
                                            in zip(pending, verdicts)])

    write_log(log_file, "INFO", "gzip", srr_id, "completed", compressed=stats["compressed"], skipped=stats["skipped"])
    return stats

# Process several SRR files in parallel
def parallel_fasterqdump_srr(srr_paths, output_dir, max_workers, parallel, final_output_dir, log_file, directory_path,
                             fasterq_threads=None, compress_threads=None, compress_level=None):
    srr_paths = list(srr_paths)
    seen = set()
    duplicates = set()
    for path in srr_paths:
        srr_id = os.path.basename(path).split('.')[0]
        if srr_id in seen:
            duplicates.add(srr_id)
        seen.add(srr_id)
    if duplicates:
        write_log(log_file, "ERROR", "project", "-", "duplicate SRR archives; no workers started",
                  runs=",".join(sorted(duplicates)))
        console("ERROR", "Duplicate SRR archives; no workers started: " + ", ".join(sorted(duplicates)))
        return 0, len(srr_paths)
    success = 0
    failed = 0
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(fasterqdump_srr, srr_path, output_dir, parallel, final_output_dir, log_file, directory_path,
                                   fasterq_threads, compress_threads, compress_level): srr_path for srr_path in srr_paths}
        for future in futures:
            try:
                if future.result():
                    success += 1
                else:
                    failed += 1
            except Exception as e:
                failed += 1
                srr_id = os.path.basename(futures[future]).split('.')[0]
                write_log(log_file, "ERROR", "executor", srr_id, "unexpected worker failure", error=e)
                console("ERROR", f"{srr_id}: unexpected worker failure")
    return success, failed

# List the files in a directory
ARCHIVE_RE = re.compile(r"^SRR\d+(?:\.sra|\.sralite)?$", flags=re.IGNORECASE)


def list_files(directory):
    paths = []
    for root, dirs, files in os.walk(directory):
        # Failed inputs are preserved evidence, not candidates for an implicit retry; fasterq.tmp.*
        # holds the temporary pieces of a conversion.
        dirs[:] = [name for name in dirs if name != "failed" and not name.startswith("fasterq.tmp")]
        for file in files:
            if ARCHIVE_RE.match(file):
                paths.append(os.path.join(root, file))
    return sorted(paths)


def stale_fasterq_dirs(directory):
    return sorted(
        os.path.join(directory, name)
        for name in os.listdir(directory)
        if name.startswith("fasterq.tmp") and os.path.isdir(os.path.join(directory, name))
    )


def dir_size(path):
    return sum(os.path.getsize(os.path.join(root, name)) for root, _dirs, files in os.walk(path) for name in files)

# Main function
def main(directory_path, output_dir, final_output_dir, max_workers, parallel,
         fasterq_threads=None, compress_threads=None, compress_level=None, fasterq_workdir=None, fasterq_workdir_gb=None):
    global WORKDIR
    os.makedirs(directory_path, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(final_output_dir, exist_ok=True)
    srr_paths = list_files(directory_path)
    log_file = os.path.join(directory_path, os.path.basename(os.path.normpath(directory_path)) + "_log.txt")
    settings = {
        key: value
        for key, value in [
            ("fasterq_threads", fasterq_threads),
            ("compress_threads", compress_threads),
            ("compress_level", compress_level),
            ("fasterq_workdir", fasterq_workdir),
            ("fasterq_workdir_gb", fasterq_workdir_gb),
        ]
        if value is not None
    }
    init_log(log_file, directory_path, output_dir, final_output_dir, max_workers, parallel, len(srr_paths), settings)
    write_log(log_file, "INFO", "project", "-", "started")
    if not srr_paths:
        write_log(log_file, "WARNING", "project", "-", "no SRR archives found")
        console("WARNING", f"No SRR archives found in {directory_path}")
        return 0

    for stale in stale_fasterq_dirs(output_dir):
        write_log(log_file, "WARNING", "project", "-", "temporary directory of an earlier conversion", path=stale,
                  bytes=dir_size(stale))
        console("WARNING", f"{stale} is left from an earlier conversion ({dir_size(stale) / 1e9:.1f} GB); "
                           "remove it once no other job converts this project")
    if fasterq_workdir:
        os.makedirs(fasterq_workdir, exist_ok=True)
        WORKDIR = FastWorkdir(fasterq_workdir, None if fasterq_workdir_gb is None else int(fasterq_workdir_gb * 1e9))
        for name in WORKDIR.remove_stale():
            write_log(log_file, "INFO", "cleanup", "-", "removed work directory of a finished process",
                      path=os.path.join(fasterq_workdir, name))

        def stop(signum, _frame):
            WORKDIR.remove_all()
            os._exit(128 + signum)

        signal.signal(signal.SIGTERM, stop)
        signal.signal(signal.SIGINT, stop)
    console("INFO", f"Processing {len(srr_paths)} SRR archives; log: {log_file}")
    success, failed = parallel_fasterqdump_srr(srr_paths, output_dir, max_workers, parallel, final_output_dir, log_file,
                                               directory_path, fasterq_threads, compress_threads, compress_level)
    if failed:
        if success:
            write_log(log_file, "ERROR", "project", "-", "completed with partial success", success=success, failed=failed)
            console("ERROR", f"SRR processing was incomplete: success={success}, failed={failed}")
            return 1
        write_log(log_file, "ERROR", "project", "-", "completed with failures", success=success, failed=failed)
        console("ERROR", f"SRR processing completed with failures: success={success}, failed={failed}")
        return 1

    write_log(log_file, "INFO", "project", "-", "completed successfully", success=success, failed=failed)
    console("INFO", f"SRR processing completed successfully: success={success}, failed={failed}")
    return 0

# Command-line arguments
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Process SRR files using fasterq-dump and gzip.')
    parser.add_argument('--directory_path', type=str, required=True, help='Path to the directory containing SRR files.')
    parser.add_argument('--output_dir', type=str, required=True, help='Directory to save the fastq files generated by fasterq-dump.')
    parser.add_argument('--final_output_dir', type=str, required=True, help='Directory to move gzipped files.')
    parser.add_argument('--max_workers', type=int, required=True, help='Maximum number of workers for parallel processing.')
    parser.add_argument('--parallel', type=int, required=True, help='Number of parallel streams for fasterq-dump.')
    parser.add_argument('--fasterq_threads', type=int, help='Threads for fasterq-dump (default: --parallel).')
    parser.add_argument('--compress_threads', type=int, help='Threads for pigz (default: --parallel).')
    parser.add_argument('--compress_level', type=int, choices=range(1, 10), metavar='{1..9}', help='pigz compression level (default: pigz default, 6).')
    parser.add_argument('--fasterq_workdir', type=str, help='Fast directory, such as /dev/shm, for fasterq-dump output and temporary files when the expected FASTQ fits.')
    parser.add_argument('--fasterq_workdir_gb', type=float, help='Space in GB that conversions may use in --fasterq_workdir at the same time (default: its free space).')

    args = parser.parse_args()
    if args.max_workers <= 0:
        parser.error("--max_workers must be > 0")
    if args.parallel <= 0:
        parser.error("--parallel must be > 0")
    for name in ("fasterq_threads", "compress_threads"):
        if getattr(args, name) is not None and getattr(args, name) <= 0:
            parser.error(f"--{name} must be > 0")
    if args.fasterq_workdir_gb is not None and args.fasterq_workdir_gb <= 0:
        parser.error("--fasterq_workdir_gb must be > 0")
    sys.exit(main(args.directory_path, args.output_dir, args.final_output_dir, args.max_workers, args.parallel,
                  args.fasterq_threads, args.compress_threads, args.compress_level,
                  args.fasterq_workdir, args.fasterq_workdir_gb))
