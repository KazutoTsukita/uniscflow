#!/usr/bin/env python3
from __future__ import annotations

import argparse
import collections
import copy
import csv
import gzip
import hashlib
import importlib
import json
import os
import re
import shutil
import shlex
import stat
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

from bam_tag_evidence import inspect_bam_flex_probe, manifest_row_has_complete_raw_tags

from path_safety import safe_child, safe_path_part
import scope_fingerprint
import smartseq_granularity

read_infer = importlib.import_module("infer_10x_read_structure")


ALIASES = {
    "10x-auto": "10x",
    "10x_3p": "10x",
    "10x-3p": "10x",
    "10x_5p": "10x",
    "10x-5p": "10x",
    "drop-seq": "dropseq",
    "seq-well": "seqwell",
    "smart-seq2": "smartseq2",
    "cel-seq2": "celseq2",
    "mars-seq": "marsseq",
    "scrb-seq": "scrbseq",
    "smart-seq3": "smartseq3",
    "sci-rna-seq": "scirnaseq",
    "evercode": "parse",
    "bd-rhapsody": "bdrhapsody",
    "bd-rhapsody-targeted-panel": "bdrhapsody_targeted_panel",
    "bd_rhapsody_targeted_panel": "bdrhapsody_targeted_panel",
    "pip-seq": "pipseq",
    "pipseeker": "pipseq",
    "generic-droplet-umi": "generic_droplet_umi",
    "generic_droplet_umi": "generic_droplet_umi",
    "dnbelab": "dnbelab_c4",
    "dnbelab-c4": "dnbelab_c4",
    "dnbelab_c4": "dnbelab_c4",
    "dnbseq": "dnbelab_c4",
    "pisa": "dnbelab_c4",
    "singleron": "singleron_gexscope",
    "singleron-gexscope": "singleron_gexscope",
    "singleron_gexscope": "singleron_gexscope",
    "gexscope": "singleron_gexscope",
    "mobidrop": "mobidrop_mobicube",
    "mobicube": "mobidrop_mobicube",
    "mobinova": "mobidrop_mobicube",
    "mobivision": "mobidrop_mobicube",
    "mobidrop-mobicube": "mobidrop_mobicube",
    "mobidrop_mobicube": "mobidrop_mobicube",
    "fluidigm": "fluidigm_c1",
    "fluidigm-c1": "fluidigm_c1",
    "fluidigm_c1": "fluidigm_c1",
    "icell8": "icell8",
    "i-cell8": "icell8",
    "ramdaseq": "ramda_seq",
    "ramda-seq": "ramda_seq",
    "ramda_seq": "ramda_seq",
    "quartzseq": "quartz_seq",
    "quartz-seq": "quartz_seq",
    "quartz_seq": "quartz_seq",
    "mixed-automatic": "mixed_automatic",
    "non-target-bulk-rna": "non_target_bulk_rna",
    "non-target-targeted-transcriptomics": "non_target_targeted_transcriptomics",
}


CANONICAL_FASTQ_ROLES = ("I1", "I2", "R1", "R2")
IMPLEMENTED_TARGETS = {"manual_review", "starsolo", "star_featurecounts", "salmon", "cellranger"}
MIXED_AUTOMATIC_PLATFORM = "mixed_automatic"
ACTIVE_RUN_ACCESSIONS: set[str] = set()
RAW_SRR_FASTQ_RE = re.compile(r"^SRR\d+_(\d+)\.f(?:ast)?q\.gz$", re.IGNORECASE)
RAW_SRR_SINGLE_END_RE = re.compile(r"^SRR\d+\.f(?:ast)?q\.gz$", re.IGNORECASE)
RAW_SRR_STEM_RE = re.compile(r"^(SRR\d+)(?:_(\d+))?\.f(?:ast)?q\.gz$", re.IGNORECASE)
_CHEMISTRY_DEFS_CACHE: dict[Path, dict] = {}
_WHITELIST_CACHE: dict[Path, set[str]] = {}
_VERIFIED_WHITELIST_CACHE: dict[tuple[Path, str], set[str]] = {}
BARCODE_READ_MIN_USABLE_FRACTION = 0.70
BARCODE_READ_WARNING_FRACTION = 0.90
BARCODE_READ_LENGTH_SAMPLE_RECORDS_PER_FILE = 1000
BARCODE_READ_LENGTH_SAMPLE_SCHEDULE = (1000, 5000, 10000)
SAMPLE_LEVEL_10X_CHEMISTRY_RETRY_RECORDS = tuple(
    sorted({5000, *read_infer.CHEMISTRY_RETRY_RECORDS})
)


def normalize_platform(value: str) -> str:
    key = value.strip().lower().replace("_", "-")
    return ALIASES.get(key, key.replace("-", ""))


def load_profile(profiles_dir: Path, platform: str) -> dict:
    name = normalize_platform(platform)
    if re.fullmatch(r"[a-z0-9_]+", name) is None:
        raise SystemExit(f"Invalid platform name: {platform!r}")
    path = profiles_dir / f"{name}.json"
    if not path.exists():
        available = ", ".join(sorted(p.stem for p in profiles_dir.glob("*.json")))
        raise SystemExit(f"Unknown platform: {platform}. Available profiles: {available}")
    return json.loads(path.read_text())


def explicit_generic_droplet_profile(args: argparse.Namespace) -> dict:
    required = {
        "cell_barcode_read": args.generic_cell_barcode_read,
        "cell_barcode_start": args.generic_cell_barcode_start,
        "cell_barcode_length": args.generic_cell_barcode_length,
        "umi_read": args.generic_umi_read,
        "umi_start": args.generic_umi_start,
        "umi_length": args.generic_umi_length,
        "cdna_read": args.generic_cdna_read,
    }
    missing = [key for key, value in required.items() if value is None]
    if missing:
        raise SystemExit(
            "generic_droplet_umi requires a complete explicit geometry; missing: "
            + ", ".join("--generic-" + key.replace("_", "-") for key in missing)
        )
    barcode_read = str(required["cell_barcode_read"]).upper()
    umi_read = str(required["umi_read"]).upper()
    cdna_read = str(required["cdna_read"]).upper()
    if barcode_read not in {"R1", "R2"} or umi_read not in {"R1", "R2"} or cdna_read not in {"R1", "R2"}:
        raise SystemExit("generic droplet-UMI read roles must be R1 or R2")
    if barcode_read != umi_read:
        raise SystemExit("STARsolo CB_UMI_Simple requires the cell barcode and UMI on the same logical read")
    if cdna_read == barcode_read:
        raise SystemExit("generic droplet-UMI cDNA read must differ from the cell-barcode/UMI read")
    numeric = {
        key: int(required[key])
        for key in ("cell_barcode_start", "cell_barcode_length", "umi_start", "umi_length")
    }
    if any(value <= 0 for value in numeric.values()):
        raise SystemExit("generic droplet-UMI starts and lengths must be positive integers")
    cb_end = numeric["cell_barcode_start"] + numeric["cell_barcode_length"] - 1
    umi_end = numeric["umi_start"] + numeric["umi_length"] - 1
    if max(numeric["cell_barcode_start"], numeric["umi_start"]) <= min(cb_end, umi_end):
        raise SystemExit(
            f"generic cell-barcode interval {numeric['cell_barcode_start']}-{cb_end} overlaps "
            f"UMI interval {numeric['umi_start']}-{umi_end}"
        )
    return {
        "name": "generic_droplet_umi",
        "family": "droplet_umi_no_fixed_whitelist",
        "description": "User-configured generic droplet UMI geometry; no named platform was inferred.",
        "cell_barcode_read": barcode_read,
        "cell_barcode_start": numeric["cell_barcode_start"],
        "cell_barcode_length": numeric["cell_barcode_length"],
        "umi_read": umi_read,
        "umi_start": numeric["umi_start"],
        "umi_length": numeric["umi_length"],
        "cdna_read": cdna_read,
        "whitelist_policy": "user_supplied_or_none",
        "supported_targets": ["starsolo"],
        "default_target": "starsolo",
        "user_specified_geometry": True,
    }


def executable(path: Path) -> None:
    mode = path.stat().st_mode
    path.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def remove_stale_mapper_command(mapper_dir: Path) -> None:
    command = mapper_dir / "command.sh"
    if command.exists() or command.is_symlink():
        command.unlink()


def shell_glob(directory: Path, pattern: str) -> str:
    return f"{shlex.quote(str(directory))}/{pattern}"


def load_active_run_accessions(filereport: Path | None) -> set[str]:
    if filereport is None:
        return set()
    if not filereport.is_file():
        raise SystemExit(f"Selected filereport does not exist: {filereport}")
    with filereport.open(newline="") as handle:
        return {
            (row.get("run_accession") or "").strip().upper()
            for row in csv.DictReader(handle, delimiter="\t")
            if (row.get("run_accession") or "").strip()
        }


def path_in_active_run_scope(path: Path) -> bool:
    if not ACTIVE_RUN_ACCESSIONS:
        return True
    names = [path.name]
    try:
        if path.is_symlink():
            names.append(path.resolve(strict=True).name)
    except OSError:
        return False
    matches = {
        value.upper()
        for name in names
        for value in re.findall(r"SRR\d+", name, flags=re.IGNORECASE)
    }
    return bool(matches & ACTIVE_RUN_ACCESSIONS)


def fastq_files(sample_dir: Path, role: str) -> list[Path]:
    return sorted(path for path in sample_dir.glob(f"*_{role}_001.fastq.gz") if path_in_active_run_scope(path))


def raw_suffix_fastq_files(sample_dir: Path, suffix: str) -> list[Path]:
    suffix = str(suffix)
    if suffix.upper() == "NULL":
        return []
    if suffix.upper() == "SE":
        return sorted(
            path
            for pattern in ("SRR*.fastq.gz", "SRR*.fq.gz")
            for path in sample_dir.glob(pattern)
            if RAW_SRR_SINGLE_END_RE.match(path.name) and path_in_active_run_scope(path)
        )
    return sorted(
        path
        for pattern in ("SRR*.fastq.gz", "SRR*.fq.gz")
        for path in sample_dir.glob(pattern)
        if (match := RAW_SRR_FASTQ_RE.match(path.name)) and match.group(1) == suffix and path_in_active_run_scope(path)
    )


def source_fastq_files(sample_dir: Path, source_role: str) -> list[Path]:
    source_role = str(source_role)
    if source_role.upper() == "NULL":
        return []
    if source_role in CANONICAL_FASTQ_ROLES:
        return fastq_files(sample_dir, source_role)
    return raw_suffix_fastq_files(sample_dir, source_role)


def raw_source_role(value: str | None) -> str:
    return str(value or "NULL").strip() or "NULL"


def is_raw_srr_source_role(role: str) -> bool:
    role = raw_source_role(role)
    return role.upper() == "SE" or role.isdigit()


def raw_numeric_source_roles(sample_dir: Path) -> list[str]:
    roles = [role for role in detected_source_roles(sample_dir) if role.isdigit()]
    return sorted(set(roles), key=lambda value: int(value))


def raw_srr_stem(path: Path) -> str | None:
    match = RAW_SRR_STEM_RE.match(path.name)
    return match.group(1) if match else None


def split3_unpaired_fastq(path: Path) -> bool:
    """The unpaired file of a fasterq-dump --split-3 run: SRRxxx.fastq.gz beside SRRxxx_1 and SRRxxx_2 in the same
    folder. It holds the reads whose mate is missing, so it is neither the barcode nor the transcript read of the
    paired streams (for example, 8.9 million unpaired 150-nt reads beside 206 million 150-nt pairs)."""
    stem = raw_srr_stem(path)
    if not stem or not RAW_SRR_SINGLE_END_RE.match(path.name):
        return False

    def mate_present(suffix: str) -> bool:
        return any((path.parent / f"{stem}_{suffix}{extension}").is_file() for extension in (".fastq.gz", ".fq.gz"))

    return mate_present("1") and mate_present("2")


def validate_paired_source_fastq_files(
    sample_dir: Path,
    read1_role: str,
    read2_role: str,
    read1_files: list[Path],
    read2_files: list[Path],
    context: str,
) -> None:
    if not read1_files or not read2_files:
        return
    if raw_source_role(read1_role) == raw_source_role(read2_role):
        raise RuntimeError(
            f"{sample_dir}: {context} selected the same source role for R1 and R2: {read1_role}"
        )
    if len(read1_files) != len(read2_files):
        raise RuntimeError(
            f"{sample_dir}: {context} selected R1={read1_role} ({len(read1_files)} files) "
            f"and R2={read2_role} ({len(read2_files)} files); file counts differ"
        )
    if is_raw_srr_source_role(read1_role) and is_raw_srr_source_role(read2_role):
        read1_stems = [raw_srr_stem(path) for path in read1_files]
        read2_stems = [raw_srr_stem(path) for path in read2_files]
        if all(read1_stems) and all(read2_stems) and read1_stems != read2_stems:
            raise RuntimeError(
                f"{sample_dir}: {context} selected non-corresponding R1/R2 SRR streams: "
                f"R1 stems={','.join(read1_stems)}; R2 stems={','.join(read2_stems)}"
            )
    for read1_path, read2_path in zip(read1_files, read2_files):
        validate_paired_fastq_streams(read1_path, read2_path, context)


def normalized_fastq_read_id(header: str) -> str:
    token = header.strip().split()[0].lstrip("@") if header.strip() else ""
    return re.sub(r"(?:/|\.)[12]$", "", token)


def read_fastq_record(handle) -> tuple[str, str, str, str] | None:
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline()
    plus = handle.readline()
    quality = handle.readline()
    if not sequence or not plus or not quality:
        raise RuntimeError("truncated FASTQ record")
    return header, sequence, plus, quality


# Set by --fastq-prevalidated: a pair whose files were both read to the end by the download step, with equal
# record counts, is not read to the end again.
FASTQ_PREVALIDATED = False
FASTQ_CACHE_NAME = ".uniscflow_fastq_integrity_cache.tsv"
FULL_FASTQ_MODES = {"full_fastq", "full_fastq_strict_content"}


def prevalidated_record_count(path: Path) -> int | None:
    """Records of a full read of this exact file in the project's integrity cache; None when there is none.

    FASTQ files moved into sample directories keep their rows in the cache of the project directory above them.
    """
    try:
        resolved = path.resolve()
        stat = resolved.stat()
    except OSError:
        return None
    row = None
    for directory in (resolved.parent, resolved.parent.parent):
        try:
            with (directory / FASTQ_CACHE_NAME).open(newline="") as handle:
                row = next((r for r in csv.DictReader(handle, delimiter="\t") if r.get("path") == str(resolved)), None)
        except (OSError, csv.Error):
            continue
        if row:
            break
    if (
        not row
        or row.get("valid") != "true"
        or row.get("mode") not in FULL_FASTQ_MODES
        or row.get("size") != str(stat.st_size)
        or row.get("mtime_ns") != str(stat.st_mtime_ns)
        or row.get("ctime_ns") != str(stat.st_ctime_ns)
    ):
        return None
    match = re.fullmatch(r"full_ok:records=(\d+)", row.get("reason") or "")
    return int(match.group(1)) if match and int(match.group(1)) > 0 else None


def prevalidated_pair(read1_path: Path, read2_path: Path) -> bool:
    if not FASTQ_PREVALIDATED:
        return False
    read1 = prevalidated_record_count(read1_path)
    return read1 is not None and read1 == prevalidated_record_count(read2_path)


def validate_paired_fastq_streams(
    read1_path: Path,
    read2_path: Path,
    context: str,
    compare_ids: int = 1000,
) -> None:
    # counts already proven equal by full reads: only the leading read IDs are compared
    stop_after = compare_ids if prevalidated_pair(read1_path, read2_path) else None
    record_count = 0
    try:
        with gzip.open(read1_path, "rt", encoding="utf-8", errors="replace") as read1_handle, gzip.open(
            read2_path, "rt", encoding="utf-8", errors="replace"
        ) as read2_handle:
            while True:
                read1_record = read_fastq_record(read1_handle)
                read2_record = read_fastq_record(read2_handle)
                if read1_record is None and read2_record is None:
                    break
                if read1_record is None or read2_record is None:
                    raise RuntimeError(
                        f"paired FASTQ record counts differ after {record_count} complete records"
                    )
                record_count += 1
                if record_count <= compare_ids:
                    read1_id = normalized_fastq_read_id(read1_record[0])
                    read2_id = normalized_fastq_read_id(read2_record[0])
                    if read1_id != read2_id:
                        raise RuntimeError(
                            f"paired FASTQ read IDs differ at record {record_count}: {read1_id} != {read2_id}"
                        )
                if stop_after is not None and record_count >= stop_after:
                    break
    except (OSError, EOFError, RuntimeError) as exc:
        raise RuntimeError(
            f"{context}: paired FASTQ validation failed for {read1_path.name} and {read2_path.name}: {exc}"
        ) from exc

    if record_count == 0:
        raise RuntimeError(
            f"{context}: paired FASTQ files contain zero records: {read1_path.name}, {read2_path.name}"
        )


def fastq_shape_errors(path: Path, max_records: int = 1000) -> list[str]:
    errors: list[str] = []
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            for record_index in range(1, max_records + 1):
                name = handle.readline()
                if not name:
                    break
                seq = handle.readline()
                plus = handle.readline()
                qual = handle.readline()
                if not seq or not plus or not qual:
                    errors.append(f"{path.name}: truncated FASTQ record {record_index}")
                    break
                seq = seq.rstrip("\r\n")
                plus = plus.rstrip("\r\n")
                qual = qual.rstrip("\r\n")
                if not name.startswith("@"):
                    errors.append(f"{path.name}: record {record_index} does not start with @")
                    break
                if not plus.startswith("+"):
                    errors.append(f"{path.name}: record {record_index} third line does not start with +")
                    break
                if len(seq) != len(qual):
                    errors.append(
                        f"{path.name}: record {record_index} sequence length {len(seq)} "
                        f"differs from quality length {len(qual)}"
                    )
                    break
    except (OSError, EOFError) as exc:
        errors.append(f"{path.name}: could not read gzip FASTQ ({exc})")
    return errors


def cdna_length_reads(lengths: list[int], minimum: int = 45) -> bool:
    """cDNA reads, trimmed or not: at most 1% index-sized reads (<=15 nt) and at least 90% of reads >= `minimum` nt."""
    return (
        bool(lengths)
        and sum(length <= 15 for length in lengths) <= 0.01 * len(lengths)
        and sum(length >= minimum for length in lengths) >= 0.9 * len(lengths)
    )


# longer than the droplet barcode/UMI reads (Drop-seq 20 nt, 10x 26 or 28 nt)
REVIEWED_CDNA_MIN_LENGTH = 30


def sampled_read_lengths(path: Path, max_records: int = 1000) -> list[int]:
    lengths: list[int] = []
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line_number, line in enumerate(handle):
                if line_number % 4 == 1:
                    lengths.append(len(line.strip()))
                    if len(lengths) >= max_records:
                        break
    except (OSError, EOFError):
        return []
    return lengths


def full_length_trimmed_cdna_roles(sample_dir: Path, assigned: dict[str, str], minimum: int = 45) -> set[str]:
    """R1/R2 of a full-length layout (no index role) whose every file holds trimmed or untrimmed cDNA (reads of `minimum`
    nt or more; a run forced after record review passes REVIEWED_CDNA_MIN_LENGTH)."""
    if any(assigned.get(role, "NULL").upper() != "NULL" for role in ("I1", "I2")):
        return set()
    roles = {role for role in ("R1", "R2") if assigned.get(role, "NULL").upper() != "NULL"}
    if "R1" not in roles:
        return set()
    for role in roles:
        paths = source_fastq_files(sample_dir, assigned[role])
        if not paths or not all(cdna_length_reads(sampled_read_lengths(path), minimum) for path in paths):
            return set()
    return roles


def reviewed_read_problem(sample_dir: Path) -> str:
    """'' when a review can map the GSM's reads: the assigned R1 covers every local run and every FASTQ of the R1/R2
    roles (every FASTQ without a read-structure assignment) holds cDNA-length reads; otherwise why not."""
    assigned = load_sample_read_structure_assignment(sample_dir)
    roles = [raw_source_role(assigned.get(role)) for role in ("R1", "R2")] if assigned else []
    paths = [path for role in roles if role.upper() != "NULL" for path in source_fastq_files(sample_dir, role)]
    if paths and is_raw_srr_source_role(raw_source_role(assigned.get("R1"))):
        # every local run must provide the assigned R1 (single-end runs next to paired-end runs do not)
        local_runs = {
            stem
            for role in detected_source_roles(sample_dir)
            for stem in (raw_srr_stem(path) for path in source_fastq_files(sample_dir, role))
            if stem
        }
        r1_runs = {
            stem
            for stem in (raw_srr_stem(path) for path in source_fastq_files(sample_dir, raw_source_role(assigned.get("R1"))))
            if stem
        }
        uncovered = sorted(local_runs - r1_runs)
        if uncovered:
            return (
                "runs " + ",".join(uncovered[:5]) + ("..." if len(uncovered) > 5 else "")
                + f" have no file for the assigned R1 suffix {raw_source_role(assigned.get('R1'))} (for example "
                "single-end runs next to paired-end runs) and would be dropped"
            )
    if not paths:   # no assignment, or one whose suffixes do not name the local files
        paths = [path for role in detected_source_roles(sample_dir) for path in source_fastq_files(sample_dir, role)]
    if not paths:
        return "no R1/R2 FASTQ was found for it"
    for path in paths:
        lengths = sampled_read_lengths(path)
        if not cdna_length_reads(lengths, minimum=REVIEWED_CDNA_MIN_LENGTH):
            if not lengths:
                return f"{path.name} has no readable FASTQ record"
            long_fraction = sum(length >= REVIEWED_CDNA_MIN_LENGTH for length in lengths) / len(lengths)
            index_fraction = sum(length <= 15 for length in lengths) / len(lengths)
            return (
                f"its R1/R2 reads are not of cDNA length ({path.name}: median {statistics.median(lengths):g} nt; "
                f"{long_fraction:.1%} of {len(lengths)} sampled reads >= {REVIEWED_CDNA_MIN_LENGTH} nt, "
                f"{index_fraction:.1%} <= 15 nt)"
            )
    return ""


# The condition of an offer of --force-platform smartseq2; the same text as infer_platform.SMARTSEQ2_FORCE_CONDITION
# (a test keeps the two equal).
SMARTSEQ2_FORCE_CONDITION = (
    "smartseq2 only for full-length libraries, and only after the GSM records confirm one cell or well per "
    "GSM, or per run when each run is declared with cell_unit=run in a --sample-map-tsv that lists every "
    "selected GSM; a forced run maps each GSM held for review that passes the read and run checks as one "
    "column with its runs combined"
)


def forced_smartseq2(profile: dict, args: argparse.Namespace) -> bool:
    """--force-platform smartseq2 on a Smart-seq2 profile: the user declared full-length cDNA reads."""
    return normalize_platform(str(profile.get("name") or "")) == "smartseq2" and (
        normalize_platform(str(getattr(args, "force_platform", None) or "")) == "smartseq2"
    )


def broad_read_length_class(length: int) -> str:
    if length <= 15:
        return "index"
    if length < 45:
        return "barcode_umi"
    return "cdna"


def validate_role_length_consistency(paths: list[Path], context: str, max_records_per_file: int = 100) -> None:
    classes: dict[str, set[str]] = {}
    for path in sorted(paths):
        observed = set()
        try:
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                records = 0
                for line_number, line in enumerate(handle):
                    if line_number % 4 != 1:
                        continue
                    observed.add(broad_read_length_class(len(line.strip())))
                    records += 1
                    if records >= max_records_per_file:
                        break
        except (OSError, EOFError) as exc:
            raise RuntimeError(f"{context}: could not inspect {path.name}: {exc}") from exc
        if not observed:
            raise RuntimeError(f"{context}: {path.name} contains no readable FASTQ records")
        classes[path.name] = observed
    combined = {value for values in classes.values() for value in values}
    if any(len(values) != 1 for values in classes.values()) or len(combined) != 1:
        summary = ", ".join(f"{name}={'/'.join(sorted(values))}" for name, values in list(classes.items())[:8])
        raise RuntimeError(f"{context}: FASTQ read-length classes are inconsistent across files: {summary}")


def validate_fastq_record_shapes(paths: list[Path], context: str) -> None:
    errors: list[str] = []
    for path in paths:
        errors.extend(fastq_shape_errors(path))
        if len(errors) >= 5:
            break
    if errors:
        raise RuntimeError(f"{context}: FASTQ record shape check failed before STAR: " + "; ".join(errors[:5]))


def validate_10x_assignment_transcript_source(
    sample_dir: Path,
    assignment: dict[str, str],
) -> None:
    """Reject only explicit 10x assignments that reuse an index source as R2."""
    assigned = {
        role: raw_source_role(assignment.get(role, "NULL"))
        for role in CANONICAL_FASTQ_ROLES
    }
    transcript_role = assigned.get("R2", "NULL")
    index_roles = {
        assigned.get("I1", "NULL"),
        assigned.get("I2", "NULL"),
    } - {"NULL", ""}
    if transcript_role in index_roles:
        raise RuntimeError(
            f"{sample_dir}: refusing 10x assignment that reuses index source role "
            f"{transcript_role} as R2"
        )
    transcript_paths = {
        path.resolve()
        for path in source_fastq_files(sample_dir, transcript_role)
    }
    index_paths = {
        path.resolve()
        for role in index_roles
        for path in source_fastq_files(sample_dir, role)
    }
    overlap = sorted(str(path) for path in transcript_paths & index_paths)
    if overlap:
        raise RuntimeError(
            f"{sample_dir}: refusing 10x assignment that reuses index FASTQ source(s) "
            "as R2: " + ", ".join(overlap[:8])
        )


def validate_read_structure_assignment(
    sample_dir: Path,
    assignment: dict[str, str],
    profile_validated_roles: set[str] | None = None,
    reviewed_full_length: bool = False,
) -> None:
    profile_validated_roles = profile_validated_roles or set()
    assigned = {role: raw_source_role(assignment.get(role, "NULL")) for role in CANONICAL_FASTQ_ROLES}
    numeric_roles = raw_numeric_source_roles(sample_dir)
    droplet_read_roles = [assigned.get("R1", "NULL"), assigned.get("R2", "NULL")]
    if any(role.upper() == "SE" for role in droplet_read_roles) and numeric_roles:
        raise RuntimeError(
            f"{sample_dir}: unsafe read-structure assignment mixes single-end SRR suffix SE with "
            f"numeric FASTQ suffixes {','.join(numeric_roles)}; assignment R1={assigned['R1']}, "
            f"R2={assigned['R2']}. UniScFlow will not use nonnumeric SE as a barcode/cDNA read."
        )

    # under --force-platform smartseq2, quality- or adapter-trimmed cDNA streams keep their roles
    trimmed_roles = (
        full_length_trimmed_cdna_roles(sample_dir, assigned, minimum=REVIEWED_CDNA_MIN_LENGTH) if reviewed_full_length else set()
    )
    selected_paths: list[Path] = []
    for canonical_role, source_role in assigned.items():
        if source_role.upper() == "NULL":
            continue
        paths = source_fastq_files(sample_dir, source_role)
        if not paths:
            raise RuntimeError(
                f"{sample_dir}: read-structure assignment maps {canonical_role} to source suffix {source_role}, "
                "but no matching FASTQ files were found"
            )
        if (
            canonical_role in {"R1", "R2"}
            and canonical_role not in profile_validated_roles
            and canonical_role not in trimmed_roles
        ):
            try:
                validate_role_length_consistency(
                    paths,
                    f"{sample_dir}: source suffix {source_role} assigned to {canonical_role}",
                )
            except RuntimeError as exc:
                if reviewed_full_length or not full_length_trimmed_cdna_roles(sample_dir, assigned):
                    raise
                raise RuntimeError(
                    f"{exc}. The reads look like adapter- or quality-trimmed cDNA; if this is a Smart-seq2 "
                    f"project, rerun with --force-platform smartseq2 ({SMARTSEQ2_FORCE_CONDITION})"
                ) from exc
        selected_paths.extend(paths)

    r1_files = source_fastq_files(sample_dir, assigned.get("R1", "NULL"))
    r2_files = source_fastq_files(sample_dir, assigned.get("R2", "NULL"))
    validate_paired_source_fastq_files(
        sample_dir,
        assigned.get("R1", "NULL"),
        assigned.get("R2", "NULL"),
        r1_files,
        r2_files,
        "read-structure assignment",
    )
    validate_fastq_record_shapes(selected_paths, f"{sample_dir}: read-structure assignment")


def detected_source_roles(sample_dir: Path) -> list[str]:
    roles = []
    for role in CANONICAL_FASTQ_ROLES:
        if fastq_files(sample_dir, role):
            roles.append(role)
    raw_suffixes = set()
    single_end = False
    for pattern in ("SRR*.fastq.gz", "SRR*.fq.gz"):
        for path in sample_dir.glob(pattern):
            if not path_in_active_run_scope(path):
                continue
            if RAW_SRR_SINGLE_END_RE.match(path.name):
                single_end = True
                continue
            match = RAW_SRR_FASTQ_RE.match(path.name)
            if match:
                raw_suffixes.add(match.group(1))
    roles.extend(sorted(raw_suffixes, key=lambda value: int(value)))
    if single_end:
        roles.append("SE")
    return roles


def bam_files(sample_dir: Path) -> list[Path]:
    return sorted(path for path in sample_dir.glob("*.bam") if path.is_file() and path_in_active_run_scope(path))


def any_fastq_files(sample_dir: Path) -> list[Path]:
    return sorted(
        path
        for pattern in ("*.fastq.gz", "*.fq.gz")
        for path in sample_dir.glob(pattern)
        if path.is_file() and path_in_active_run_scope(path)
    )


def bam_manifest_rows(project_dir: Path) -> dict[str, list[dict[str, str]]]:
    manifest = project_dir / "bam_inputs_manifest.tsv"
    if not manifest.exists():
        return {}
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_sample: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for row in rows:
        run = (row.get("run_accession") or "").strip().upper()
        if ACTIVE_RUN_ACCESSIONS and run not in ACTIVE_RUN_ACCESSIONS:
            continue
        by_sample[row.get("sample", "")].append(row)
    return dict(by_sample)


def sample_bam_tag_mode(project_dir: Path, sample: str) -> tuple[str, str]:
    rows = bam_manifest_rows(project_dir).get(sample, [])
    if not rows:
        return "unknown", "no bam_inputs_manifest.tsv row"
    modes = {row.get("tag_mode", "") for row in rows}
    tags = sorted({tag for row in rows for tag in row.get("tags", "").split(",") if tag})
    if modes == {"raw_cr_ur"}:
        return "raw_cr_ur", "tags=" + ",".join(tags)
    if "raw_cr_ur" in modes:
        return "mixed", "some runs have raw barcode/UMI sequence and quality tags; tags=" + ",".join(tags)
    if "corrected_cb_ub" in modes:
        return "corrected_cb_ub", "only corrected CB/UB tags detected; raw qualities are unavailable"
    return ",".join(sorted(modes)) or "unknown", "tags=" + ",".join(tags)


def raw_tag_bam_files(project_dir: Path, sample: str) -> list[Path]:
    rows = bam_manifest_rows(project_dir).get(sample, [])
    cache_path = project_dir / ".uniscflow_bam_integrity_cache.tsv"
    cache: dict[str, dict[str, str]] = {}
    if cache_path.exists():
        with cache_path.open(newline="") as handle:
            cache = {row.get("path", ""): row for row in csv.DictReader(handle, delimiter="\t") if row.get("path")}
    paths = []
    for row in rows:
        if not manifest_row_has_complete_raw_tags(row):
            continue
        if row.get("status") not in {"downloaded", "skipped_existing"}:
            continue
        path = Path(row.get("bam", ""))
        if not path.is_absolute():
            path = project_dir / path
        if not path.is_file():
            continue
        stat = path.stat()
        cached = cache.get(str(path.resolve()))
        if not cached:
            continue
        if (
            cached.get("valid") == "true"
            and cached.get("size") == str(stat.st_size)
            and cached.get("mtime_ns") == str(stat.st_mtime_ns)
            and cached.get("ctime_ns") == str(stat.st_ctime_ns)
            and cached.get("mode") in {"quickcheck", "full"}
        ):
            paths.append(path)
    # One entry per file, whichever path spelling the manifest recorded.
    unique: dict[Path, Path] = {}
    for path in sorted(paths):
        unique.setdefault(path.resolve(), path)
    return list(unique.values())


def sampled_fastq_lengths(paths: list[Path], max_files: int = 3, max_records: int = 1000) -> collections.Counter[int]:
    lengths: collections.Counter[int] = collections.Counter()
    selected_paths = sorted(paths)
    if not selected_paths or max_records <= 0:
        return lengths
    # Every stream receives a safety sample. Limiting inspection to the first
    # lanes can miss a later chemistry/read-length change while still yielding
    # a plausible matrix from the earlier lanes.
    detailed_count = max(1, min(max_files, len(selected_paths)))
    remaining = max(0, max_records - len(selected_paths))
    extra_per_file, extra_remainder = divmod(remaining, detailed_count)
    for index, path in enumerate(selected_paths):
        record_limit = 1
        if index < detailed_count:
            record_limit += extra_per_file + (1 if index < extra_remainder else 0)
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            records = 0
            for line_number, line in enumerate(handle):
                if line_number % 4 != 1:
                    continue
                lengths[len(line.strip())] += 1
                records += 1
                if records >= record_limit:
                    break
    return lengths


def sampled_fastq_lengths_per_file(
    paths: list[Path],
    max_records_per_file: int = BARCODE_READ_LENGTH_SAMPLE_RECORDS_PER_FILE,
) -> dict[Path, collections.Counter[int]]:
    results: dict[Path, collections.Counter[int]] = {}
    for path in sorted(paths):
        lengths: collections.Counter[int] = collections.Counter()
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            records = 0
            for line_number, line in enumerate(handle):
                if line_number % 4 != 1:
                    continue
                lengths[len(line.strip())] += 1
                records += 1
                if records >= max_records_per_file:
                    break
        results[path] = lengths
    return results


def barcode_read_length(sample_dir: Path, profile: dict, expected_length: int) -> tuple[int, str, list[str]]:
    barcode_role = profile.get("cell_barcode_read", "R1")
    if barcode_role not in {"R1", "R2"}:
        return 0, f"profile barcode read is {barcode_role}; CB+UMI end {expected_length}; STARsolo barcode-read length not checked", []

    barcode_files = fastq_files(sample_dir, barcode_role)
    if not barcode_files:
        return 0, f"no {barcode_role} FASTQ found during script generation; CB+UMI end {expected_length}; STARsolo barcode-read length not checked", []

    sampling_attempts = []
    per_file_lengths: dict[Path, collections.Counter[int]] = {}
    failed_streams: list[str] = []
    for record_limit in BARCODE_READ_LENGTH_SAMPLE_SCHEDULE:
        per_file_lengths = sampled_fastq_lengths_per_file(barcode_files, record_limit)
        failed_streams = []
        for path, lengths in per_file_lengths.items():
            sampled = sum(lengths.values())
            usable = sum(count for length, count in lengths.items() if length >= expected_length)
            usable_fraction = usable / sampled if sampled else 0.0
            if usable_fraction < BARCODE_READ_MIN_USABLE_FRACTION:
                failed_streams.append(f"{path.name}:{usable}/{sampled} ({usable_fraction:.1%})")
        sampling_attempts.append(
            f"{record_limit} reads/file:" + ("passed" if not failed_streams else "below-threshold")
        )
        if not failed_streams:
            break

    combined_lengths: collections.Counter[int] = collections.Counter()
    stream_summaries = []
    warning_streams = []
    for path, lengths in per_file_lengths.items():
        combined_lengths.update(lengths)
        sampled = sum(lengths.values())
        usable = sum(count for length, count in lengths.items() if length >= expected_length)
        usable_fraction = usable / sampled if sampled else 0.0
        length_summary = ",".join(f"{length}bp:{count}" for length, count in sorted(lengths.items())) or "none"
        stream_summary = (
            f"{path.name}:usable={usable}/{sampled} ({usable_fraction:.1%});lengths={length_summary}"
        )
        stream_summaries.append(stream_summary)
        if usable_fraction < BARCODE_READ_MIN_USABLE_FRACTION:
            failed_streams.append(stream_summary)
        elif usable_fraction < BARCODE_READ_WARNING_FRACTION:
            warning_streams.append(stream_summary)

    if failed_streams:
        raise SystemExit(
            f"{sample_dir}: {barcode_role} FASTQ stream has fewer than "
            f"{BARCODE_READ_MIN_USABLE_FRACTION:.0%} sampled reads reaching the required "
            f"CB+UMI end {expected_length} after staged sampling; "
            + "; ".join(failed_streams)
            + "; attempts="
            + ",".join(sampling_attempts)
        )

    warnings = []
    if warning_streams:
        warning = (
            f"{sample_dir}: {barcode_role} FASTQ stream has "
            f"{BARCODE_READ_MIN_USABLE_FRACTION:.0%}-<{BARCODE_READ_WARNING_FRACTION:.0%} sampled "
            f"reads reaching the required CB+UMI end {expected_length}; mapping will continue with "
            "a short-barcode-read warning; " + "; ".join(warning_streams)
        )
        print(f"[uniscflow] WARNING: {warning}", file=sys.stderr)
        warnings.append("short_barcode_read: " + warning)

    if not combined_lengths:
        raise SystemExit(f"{sample_dir}: no readable records were sampled from {barcode_role} FASTQ streams")

    # Sampled reads cannot rule out other lengths later in the file.
    solo_barcode_read_length = 0
    decision = "normal mapping" if not warning_streams else "mapping with short-barcode-read warning"
    reason = (
        f"sampled {barcode_role} streams against required CB+UMI end {expected_length}; {decision}; "
        f"STARsolo barcode-read length set to {solo_barcode_read_length}; "
        + "; ".join(stream_summaries)
        + "; attempts="
        + ",".join(sampling_attempts)
    )
    return solo_barcode_read_length, reason, warnings


def whitelist_stream_warnings(
    paths: list[Path],
    whitelist_path: str | Path | None,
    offset: int,
    length: int,
    minimum_match_rate: float,
    max_records_per_file: int = 1000,
) -> list[str]:
    if not whitelist_path or str(whitelist_path) == "None":
        return []
    path = Path(str(whitelist_path))
    if not path.exists():
        return []
    whitelist = read_infer.load_whitelist_set(path)
    warnings = []
    for fastq_path in sorted(paths):
        records = read_infer.sample_fastq_records(
            [fastq_path],
            max_files=1,
            max_records=max_records_per_file,
        )
        sequences = [sequence for sequence, _quality in records]
        qualities = [quality for _sequence, quality in records]
        match_stats = read_infer.barcode_prefix_match_stats(
            sequences,
            whitelist,
            offset=offset,
            length=length,
            qualities=qualities,
        )
        rate = float(match_stats["match_rate"])
        if rate < minimum_match_rate:
            warnings.append(
                f"low_whitelist_match: {fastq_path.name} matched {rate:.1%} "
                f"({len(sequences)} reads sampled); expected >= {minimum_match_rate:.1%}"
            )
    return warnings


BARCODE_N_BASE_RESCUE_MIN_FRACTION = 0.5


def barcode_read_n_fraction(
    paths: list[Path],
    offset: int,
    length: int,
    max_records_per_file: int = 1000,
) -> float:
    """Fraction of sampled cell-barcode segments that contain an N base.

    A failed sequencing cycle inside the barcode leaves an N at the same position of
    every read (for example, cycle 10 of R1).  Cell Ranger rescues such
    barcodes ("one-N-rescued"), and UniScFlow's chemistry inference accepts them the
    same way, but STARsolo's default ``--soloCBmatchWLtype 1MM_multi`` only accepts a
    mismatched barcode when some read carries the exact whitelist sequence, so every
    read is discarded and the matrix comes out empty.
    """
    total = 0
    with_n = 0
    for fastq_path in sorted(paths):
        try:
            records = read_infer.sample_fastq_records(
                [fastq_path], max_files=1, max_records=max_records_per_file,
            )
        except Exception:
            continue
        for sequence, _quality in records:
            segment = sequence[offset:offset + length]
            if len(segment) < length:
                continue
            total += 1
            if "N" in segment.upper():
                with_n += 1
    return with_n / total if total else 0.0


def write_json(path: Path, data: dict) -> None:
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def load_platform_inference_report(path: Path | None) -> dict:
    if path is None or not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}
    return payload if isinstance(payload, dict) else {}


def validate_reported_whitelist_digests(report: dict) -> None:
    """Bind selected whitelist paths to the content used during inference.

    Inference reports also retain losing chemistry candidates for audit. Those
    candidates were not selected for mapping and therefore are intentionally
    not part of this execution-time integrity contract.
    """
    barcode_records: list[dict] = []

    def collect(value: object) -> None:
        if isinstance(value, dict):
            selected = value.get("selected")
            if isinstance(selected, dict):
                for key in ("tests", "barcode_tests"):
                    for record in selected.get(key) or []:
                        if isinstance(record, dict) and record.get("whitelist_path"):
                            barcode_records.append(record)
            for key, nested in value.items():
                if key != "selected":
                    collect(nested)
        elif isinstance(value, list):
            for nested in value:
                collect(nested)

    collect(report)
    seen = set()
    for barcode in barcode_records:
        path_value = str(barcode.get("whitelist_path") or "").strip()
        expected = str(barcode.get("whitelist_normalized_sha256") or "").strip()
        identity = (path_value, expected)
        if identity in seen:
            continue
        seen.add(identity)
        if not expected:
            raise SystemExit(
                "scope-matched inference report lacks a digest for its selected whitelist"
            )
        path = Path(path_value)
        try:
            observed = str(
                read_infer.inspect_barcode_whitelist(path)["normalized_sha256"]
            )
        except (OSError, UnicodeError, ValueError) as exc:
            raise SystemExit(
                f"scope-matched inference whitelist is no longer valid: {path}: {exc}"
            ) from exc
        if observed != expected:
            raise SystemExit(
                "scope-matched inference whitelist changed before mapper preparation: "
                f"{path}: expected {expected}, observed {observed}"
            )


def requested_sample_aliases(value: str | None) -> set[str]:
    if not value:
        return set()
    return {
        item.strip().upper()
        for item in str(value).replace(",", " ").split()
        if item.strip()
    }


def platform_inference_report_matches_platform_scope(
    report: dict,
    args: argparse.Namespace,
    platform: str,
) -> bool:
    if normalize_platform(str(report.get("selected_platform") or "")) != normalize_platform(platform):
        return False
    if normalize_platform(platform) == "generic_droplet_umi":
        expected_geometry = {
            "generic_cell_barcode_read": args.generic_cell_barcode_read,
            "generic_cell_barcode_start": args.generic_cell_barcode_start,
            "generic_cell_barcode_length": args.generic_cell_barcode_length,
            "generic_umi_read": args.generic_umi_read,
            "generic_umi_start": args.generic_umi_start,
            "generic_umi_length": args.generic_umi_length,
            "generic_cdna_read": args.generic_cdna_read,
        }
        observed_geometry = report.get("generic_droplet_umi_geometry")
        if not isinstance(observed_geometry, dict) or any(
            observed_geometry.get(key) != value for key, value in expected_geometry.items()
        ):
            return False
    return platform_inference_report_matches_requested_scope(report, args)


def canonical_requested_sample_aliases(filereport: Path | None, aliases: set[str]) -> set[str]:
    """Map requested aliases to the resolved GEO alias the inference report records.

    The selection may name samples by BioSample / secondary accession (SAMN…, SRS…) while
    infer_platform writes its scope with the resolved GSM alias of the same filereport rows;
    the two must compare equal. Unknown aliases are kept as-is.
    """
    if not aliases or filereport is None or not Path(filereport).is_file():
        return set(aliases)
    resolved: dict[str, str] = {}
    with Path(filereport).open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            canonical = (
                (row.get(".uniscflow_resolved_sample_alias") or "").strip()
                or (row.get("sample_alias") or "").strip()
            ).upper()
            if not canonical:
                continue
            for key in ("sample_accession", "secondary_sample_accession", "sample_alias",
                        ".uniscflow_resolved_sample_alias", ".uniscflow_geo_sample_accession"):
                for value in re.split(r"[,;]", row.get(key) or ""):
                    value = value.strip().upper()
                    if value:
                        resolved.setdefault(value, canonical)
    return {resolved.get(alias, alias) for alias in aliases}


def platform_inference_report_matches_requested_scope(
    report: dict,
    args: argparse.Namespace,
) -> bool:
    filereport = getattr(args, "filereport", None)
    if filereport is None:
        return False
    expected = scope_fingerprint.build_scope(
        filereport,
        Path(args.fastq_root) / f"prjna{args.project_id}",
        canonical_requested_sample_aliases(
            Path(filereport), requested_sample_aliases(args.sample_alias)
        ),
        ACTIVE_RUN_ACCESSIONS,
    )
    return scope_fingerprint.scopes_match(report.get("scope"), expected)


def platform_inference_report_matches_scope(report: dict, args: argparse.Namespace) -> bool:
    return platform_inference_report_matches_platform_scope(report, args, "10x")


def profile_defined_droplet_validation_for_sample(
    profile: dict,
    args: argparse.Namespace,
    sample_dir: Path,
    assignment: dict[str, str],
) -> tuple[set[str], list[str]]:
    platform = normalize_platform(str(profile.get("name") or ""))
    if platform not in {"dropseq", "seqwell"}:
        return set(), []
    report = load_platform_inference_report(getattr(args, "platform_inference_json", None))
    if not report or not platform_inference_report_matches_platform_scope(report, args, platform):
        return set(), []
    validation = (
        ((report.get("fastq") or {}).get("extra") or {})
        .get("profile_defined_droplet_validation")
    )
    if not isinstance(validation, dict):
        routing = report.get("sample_platform_routing") or {}
        aliases = sample_alias_directory_map(sample_dir.parent)
        source_aliases = {
            source
            for source, directory in aliases.items()
            if directory == sample_dir.name
        }
        route_names = source_aliases | {sample_dir.name}
        matching_routes = [
            row
            for row in routing.get("routes") or []
            if str(row.get("sample") or "") in route_names
            and normalize_platform(str(row.get("selected_platform") or "")) == platform
        ]
        if len(matching_routes) == 1:
            validation = (
                ((matching_routes[0].get("fastq") or {}).get("extra") or {})
                .get("profile_defined_droplet_validation")
            )
    if not isinstance(validation, dict):
        return set(), []
    if normalize_platform(str(validation.get("platform") or "")) != platform:
        raise RuntimeError(
            f"{sample_dir}: scope-matched platform report contains profile validation for "
            f"{validation.get('platform')!r}, not {platform!r}"
        )

    sample_runs = sample_raw_run_accessions(sample_dir)
    if not sample_runs:
        raise RuntimeError(
            f"{sample_dir}: scope-matched {platform} profile validation cannot be reused because "
            "no SRR-named FASTQ runs were found"
        )
    rows_by_run: dict[str, dict] = {}
    for row in validation.get("runs") or []:
        run = str(row.get("run_accession") or "").strip().upper()
        if not run:
            continue
        if run in rows_by_run:
            raise RuntimeError(
                f"{sample_dir}: scope-matched {platform} profile validation contains duplicate run {run}"
            )
        rows_by_run[run] = row

    mapping_fraction = float(validation.get("mapping_fraction") or 0.70)
    assigned_roles = {
        "R1": raw_source_role(assignment.get("R1", "NULL")),
        "R2": raw_source_role(assignment.get("R2", "NULL")),
    }
    warning_runs = []
    for run in sample_runs:
        row = rows_by_run.get(run)
        if row is None:
            raise RuntimeError(
                f"{sample_dir}: scope-matched {platform} profile validation is missing run {run}"
            )
        source_roles = {
            key: raw_source_role(value)
            for key, value in (row.get("source_roles") or {}).items()
            if key in {"R1", "R2"}
        }
        if row.get("status") != "mappable":
            raise RuntimeError(
                f"{sample_dir}: scope-matched {platform} profile validation marks {run} as "
                f"{row.get('status') or 'unmappable'}"
            )
        if source_roles != assigned_roles:
            raise RuntimeError(
                f"{sample_dir}: current read assignment R1={assigned_roles['R1']},R2={assigned_roles['R2']} "
                f"does not match validated {run} roles R1={source_roles.get('R1')},R2={source_roles.get('R2')}"
            )
        barcode_fraction = float(row.get("barcode_complete_fraction") or 0.0)
        cdna_fraction = float(row.get("cdna_length_fraction") or 0.0)
        if min(barcode_fraction, cdna_fraction) < mapping_fraction:
            raise RuntimeError(
                f"{sample_dir}: scope-matched {platform} profile validation no longer meets its "
                f"{mapping_fraction:.0%} mapping threshold for {run}"
            )
        if row.get("warning"):
            warning_runs.append(run)

    warnings = []
    if warning_runs:
        warnings.append(
            f"profile_defined_droplet_qc_warning: reused scope-matched {platform} run validation; "
            f"warning runs={','.join(warning_runs)}"
        )
    return {"R1", "R2"}, warnings


def scope_validated_droplet_assignment(
    sample: str,
    sample_dir: Path,
    profile: dict,
    args: argparse.Namespace,
) -> dict[str, str]:
    platform = normalize_platform(str(profile.get("name") or ""))
    if platform not in {"dropseq", "seqwell"}:
        return {}
    if any(source_fastq_files(sample_dir, role) for role in ("R1", "R2")):
        return {}

    # Mixed-platform dispatch can retain validated numeric roles without writing
    # a sample assignment file. Require that evidence before using those roles.
    assignment = {"I1": "NULL", "I2": "NULL", "R1": "1", "R2": "2"}
    validated_roles, _ = profile_defined_droplet_validation_for_sample(
        profile, args, sample_dir, assignment,
    )
    if validated_roles != {"R1", "R2"}:
        return {}

    aliases = {sample, sample_dir.name} | {
        source for source, directory in sample_alias_directory_map(sample_dir.parent).items()
        if directory == sample_dir.name
    }
    expected_runs = set(filereport_run_accessions_for_aliases(args.filereport, aliases))
    if ACTIVE_RUN_ACCESSIONS:
        expected_runs &= ACTIVE_RUN_ACCESSIONS
    raw_runs = set(sample_raw_run_accessions(sample_dir))
    if not expected_runs or raw_runs != expected_runs:
        raise RuntimeError(
            f"{sample_dir}: scope-matched {platform} roles require complete selected-run coverage "
            f"(raw={','.join(sorted(raw_runs))} metadata={','.join(sorted(expected_runs))})"
        )
    sources = {role: source_fastq_files(sample_dir, role) for role in ("1", "2")}
    scoped_fastqs = {
        path for pattern in ("*.fastq.gz", "*.fq.gz") for path in sample_dir.glob(pattern)
        if path.is_file() and (not raw_srr_stem(path) or path_in_active_run_scope(path))
    }
    if scoped_fastqs != set(sources["1"] + sources["2"]):
        raise RuntimeError(
            f"{sample_dir}: scope-matched {platform} roles do not account for every FASTQ stream"
        )
    for role, paths in sources.items():
        run_counts = collections.Counter(raw_srr_stem(path) for path in paths)
        if run_counts != collections.Counter({run: 1 for run in expected_runs}):
            raise RuntimeError(
                f"{sample_dir}: scope-matched {platform} roles require exactly one "
                f"source {role} FASTQ per selected run"
            )
    return assignment


def paired_trimmed_smartseq_validation_for_sample(
    profile: dict, args: argparse.Namespace, sample_dir: Path, assignment: dict[str, str],
) -> set[str]:
    if normalize_platform(str(profile.get("name") or "")) != "smartseq2":
        return set()
    from infer_non10x_read_structure import (
        TRIMMED_SMARTSEQ_BASIS, smartseq_biological_read_evidence,
        trimmed_report_matches_sample_evidence,
    )
    from infer_platform import filter_rows_by_sample_alias, resolved_sample_key

    report = load_platform_inference_report(getattr(args, "platform_inference_json", None))
    declared = (((report.get("fastq") or {}).get("extra") or {}).get("smartseq_biological_reads") or {})
    if declared.get("basis") != TRIMMED_SMARTSEQ_BASIS:
        return set()
    if not platform_inference_report_matches_platform_scope(report, args, "smartseq2"):
        raise RuntimeError(f"{sample_dir}: paired trimmed Smart-seq report has stale or mismatched scope")
    if {role: raw_source_role(assignment.get(role, "NULL")) for role in CANONICAL_FASTQ_ROLES} != {
        "I1": "NULL", "I2": "NULL", "R1": "1", "R2": "2",
    }:
        raise RuntimeError(f"{sample_dir}: paired trimmed Smart-seq proof requires assignment R1=1,R2=2 without index roles")
    aliases = {sample_dir.name} | {
        source for source, directory in sample_alias_directory_map(sample_dir.parent).items()
        if directory == sample_dir.name
    }
    with args.filereport.open(newline="") as handle:
        rows = filter_rows_by_sample_alias(list(csv.DictReader(handle, delimiter="\t")), aliases)
    rows = [dict(row, **{".uniscflow_resolved_sample_alias": resolved_sample_key(row)}) for row in rows]
    expected_runs = {(row.get("run_accession") or "").strip().upper() for row in rows}
    selected, excluded = mapper_row_run_scope(sample_dir, args.filereport, aliases)
    if not expected_runs or excluded or set(selected) != expected_runs or set(sample_raw_run_accessions(sample_dir)) != expected_runs:
        raise RuntimeError(f"{sample_dir}: paired trimmed Smart-seq proof requires exact sample/run coverage")
    try:
        current = smartseq_biological_read_evidence(
            sample_dir, rows, report.get("metadata") or {}, int(declared.get("max_records") or 0),
        )
        if current is None or not trimmed_report_matches_sample_evidence(declared, current):
            raise ValueError("current sample prefix differs from declared proof")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise RuntimeError(f"{sample_dir}: paired trimmed Smart-seq proof could not be revalidated: {exc}") from exc
    return {"R1", "R2"}


def selected_chemistry(report: dict) -> str:
    selected = (
        ((report.get("fastq") or {}).get("extra") or {})
        .get("cellranger_chemistry", {})
        .get("selected", {})
    )
    chemistry = str(selected.get("chemistry") or "").strip()
    if chemistry:
        return chemistry
    label = str((report.get("fastq") or {}).get("label") or "").strip()
    if " (" in label:
        return label.split(" (", 1)[0]
    return label


def selected_whitelists(report: dict) -> set[str]:
    selected = (
        ((report.get("fastq") or {}).get("extra") or {})
        .get("cellranger_chemistry", {})
        .get("selected", {})
    )
    whitelists = set()
    for key in ("tests", "barcode_tests"):
        for test in selected.get(key) or []:
            name = str(test.get("whitelist") or "").strip()
            if name:
                whitelists.add(name)
    return whitelists


def inferred_10x_umi_length(report: dict, whitelist_path: str | None) -> int | None:
    fastq = report.get("fastq") or {}
    subtype = str(fastq.get("subtype") or "").lower()
    chemistry = selected_chemistry(report).lower()
    whitelists = {name.lower() for name in selected_whitelists(report)}
    if whitelist_path:
        whitelists.add(Path(whitelist_path).name.lower().removesuffix(".gz").removesuffix(".txt"))

    if subtype == "v2" or "sc3pv2" in chemistry or "737k-august-2016" in whitelists:
        return 10
    return None


def apply_inference_profile_overrides(profile: dict, args: argparse.Namespace) -> dict:
    adjusted = dict(profile)
    if adjusted.get("name") != "10x":
        return adjusted

    report = load_platform_inference_report(args.platform_inference_json)
    if report and not platform_inference_report_matches_scope(report, args):
        print(
            f"[uniscflow] WARNING: ignoring out-of-scope platform inference report: {args.platform_inference_json}",
            file=sys.stderr,
        )
        report = {}
    if report:
        validate_reported_whitelist_digests(report)
    umi_len = inferred_10x_umi_length(
        report,
        args.resolved_starsolo_whitelist or args.starsolo_whitelist or args.barcode_whitelist,
    )
    if umi_len is None:
        return adjusted

    cb_start = int(adjusted.get("cell_barcode_start", 1))
    cb_len = int(adjusted.get("cell_barcode_length", 16))
    adjusted["umi_start"] = cb_start + cb_len
    adjusted["umi_length"] = umi_len
    adjusted["inference_override"] = {
        "source": str(args.platform_inference_json) if args.platform_inference_json else "",
        "chemistry": selected_chemistry(report),
        "reason": f"10x chemistry/whitelist implies UMI length {umi_len}",
    }
    return adjusted


def load_cellranger_chemistry_defs(path: Path) -> dict:
    path = path.resolve()
    if path not in _CHEMISTRY_DEFS_CACHE:
        payload = json.loads(path.read_text())
        if not isinstance(payload, dict):
            raise RuntimeError(f"Expected Cell Ranger chemistry definitions to be a JSON object: {path}")
        _CHEMISTRY_DEFS_CACHE[path] = payload
    return _CHEMISTRY_DEFS_CACHE[path]


def sample_role_data(
    sample_dir: Path,
    max_files: int,
    max_records: int,
    protected_raw_roles: set[str] | None = None,
) -> tuple[
    dict[str, dict[str, float]],
    dict[str, list[str]],
    dict[str, list[str | None]],
    dict[str, str],
    set[str],
]:
    stats: dict[str, dict[str, float]] = {}
    sequences_by_suffix: dict[str, list[str]] = {}
    qualities_by_suffix: dict[str, list[str | None]] = {}
    pseudo_to_role: dict[str, str] = {}
    protected_index_suffixes: set[str] = set()

    for role in detected_source_roles(sample_dir):
        paths = source_fastq_files(sample_dir, role)
        if not paths:
            continue
        if raw_source_role(role).upper() == "SE" and all(split3_unpaired_fastq(path) for path in paths):
            # Unpaired reads of split-3 runs are not a role of the paired streams. Left in, a file as long as
            # the transcript read won the length tie (highest suffix) and was paired with the barcode read.
            continue
        if role not in {"I1", "I2"}:
            validate_role_length_consistency(paths, f"{sample_dir}: source FASTQ role {role}")
        records = read_infer.sample_fastq_records(paths, max_files=max_files, max_records=max_records)
        sequences = [sequence for sequence, _quality in records]
        lengths = [len(sequence) for sequence in sequences]
        if not lengths or not sequences:
            continue
        pseudo_suffix = str(len(pseudo_to_role) + 1)
        pseudo_to_role[pseudo_suffix] = role
        stats[pseudo_suffix] = {
            "files": len(paths),
            "records_sampled": len(sequences),
            "median": statistics_median(lengths),
            "min": min(lengths),
            "max": max(lengths),
        }
        if (
            role in {"I1", "I2"}
            or role in (protected_raw_roles or set())
            or read_infer.fixed_index_length_stats(stats[pseudo_suffix])
        ):
            protected_index_suffixes.add(pseudo_suffix)
        sequences_by_suffix[pseudo_suffix] = sequences
        qualities_by_suffix[pseudo_suffix] = [quality for _sequence, quality in records]

    return (
        stats,
        sequences_by_suffix,
        qualities_by_suffix,
        pseudo_to_role,
        protected_index_suffixes,
    )


def statistics_median(values: list[int]) -> float:
    values = sorted(values)
    midpoint = len(values) // 2
    if len(values) % 2:
        return float(values[midpoint])
    return (values[midpoint - 1] + values[midpoint]) / 2.0


def summarize_pseudo_roles(stats: dict[str, dict[str, float]], pseudo_to_role: dict[str, str]) -> str:
    parts = []
    for pseudo in sorted(pseudo_to_role, key=int):
        role = pseudo_to_role[pseudo]
        values = stats[pseudo]
        parts.append(
            f"{role}:files={int(values['files'])},median={values['median']:g},"
            f"min={values['min']:g},max={values['max']:g}"
        )
    return "; ".join(parts)


def selected_barcode_whitelist(
    barcode: dict,
    args: argparse.Namespace,
) -> tuple[Path, set[str], list[dict[str, str]]]:
    recorded_path = str(barcode.get("whitelist_path") or "").strip()
    expected_digest = str(barcode.get("whitelist_normalized_sha256") or "").strip()
    if not expected_digest:
        raise RuntimeError(
            "the scope-matched inference report did not record the selected whitelist digest"
        )
    if recorded_path:
        whitelist_path = Path(recorded_path)
        cache_key = (whitelist_path, expected_digest)
        try:
            observed_digest = str(
                read_infer.inspect_barcode_whitelist(whitelist_path)["normalized_sha256"]
            )
            if observed_digest != expected_digest:
                raise RuntimeError(
                    "the whitelist selected by inference changed before mapper preparation: "
                    f"{whitelist_path}: expected {expected_digest}, observed {observed_digest}"
                )
            if cache_key not in _VERIFIED_WHITELIST_CACHE:
                loaded = read_infer.load_whitelist_set(whitelist_path)
                observed_after_load = str(
                    read_infer.inspect_barcode_whitelist(whitelist_path)["normalized_sha256"]
                )
                if observed_after_load != expected_digest:
                    raise RuntimeError(
                        "the whitelist selected by inference changed while mapper preparation "
                        f"was reading it: {whitelist_path}"
                    )
                _VERIFIED_WHITELIST_CACHE[cache_key] = loaded
        except (OSError, UnicodeError, ValueError) as error:
            raise RuntimeError(
                "the whitelist selected by inference is no longer readable or valid: "
                f"{whitelist_path}: {error}"
            ) from error
        return (
            whitelist_path,
            _VERIFIED_WHITELIST_CACHE[cache_key],
            list(barcode.get("rejected_whitelist_candidates") or []),
        )

    rejected = []
    for candidate in read_infer.whitelist_path_candidates(
        Path(args.cellranger_barcodes_dir),
        str(barcode["whitelist"]),
    ):
        if not candidate.exists():
            continue
        try:
            inspection = read_infer.inspect_barcode_whitelist(candidate)
            if inspection["normalized_sha256"] != expected_digest:
                rejected.append({"path": str(candidate), "reason": "digest_mismatch"})
                continue
            cache_key = (candidate, expected_digest)
            if cache_key not in _VERIFIED_WHITELIST_CACHE:
                loaded = read_infer.load_whitelist_set(candidate)
                observed_after_load = str(
                    read_infer.inspect_barcode_whitelist(candidate)["normalized_sha256"]
                )
                if observed_after_load != expected_digest:
                    rejected.append({"path": str(candidate), "reason": "changed_while_reading"})
                    continue
                _VERIFIED_WHITELIST_CACHE[cache_key] = loaded
            return candidate, _VERIFIED_WHITELIST_CACHE[cache_key], rejected
        except (OSError, UnicodeError, ValueError) as error:
            rejected.append({"path": str(candidate), "reason": str(error)})
    raise RuntimeError(
        "no valid whitelist matching the inference digest could be resolved for "
        f"{barcode.get('whitelist')}"
    )


def selected_chemistry_per_file_checks(
    sample_dir: Path,
    selected: dict,
    args: argparse.Namespace,
    max_records: int,
) -> list[dict[str, object]]:
    barcode = primary_barcode_test(selected)
    if barcode is None:
        return []
    logical_read = {
        "R1": "Read1",
        "R2": "Read2",
        "I1": "index1",
        "I2": "index2",
    }.get(str(barcode.get("read_type") or ""), str(barcode.get("read_type") or ""))
    raw_role = role_for_selected_read(selected, logical_read)
    if not raw_role:
        return []
    paths = source_fastq_files(sample_dir, raw_role)
    if not paths:
        return []

    _whitelist_path, whitelist, _rejected_candidates = selected_barcode_whitelist(barcode, args)
    offset = int(barcode.get("offset") or 0)
    barcode_length = int(barcode["length"])
    required_end = offset + barcode_length
    chemistry = selected.get("chemistry_def") or {}
    for umi in chemistry.get("umi", []) or []:
        if umi.get("read_type") == barcode.get("read_type") and umi.get("length") is not None:
            required_end = max(required_end, int(umi.get("offset") or 0) + int(umi["length"]))

    records_per_file = max(1, max_records)
    checks: list[dict[str, object]] = []
    for path in sorted(paths):
        records = read_infer.sample_fastq_records([path], max_files=1, max_records=records_per_file)
        sequences = [sequence for sequence, _quality in records]
        qualities = [quality for _sequence, quality in records]
        lengths = [len(sequence) for sequence in sequences]
        match_stats = read_infer.barcode_prefix_match_stats(
            sequences,
            whitelist,
            offset=offset,
            length=barcode_length,
            qualities=qualities,
        )
        rate = float(match_stats["match_rate"])
        usable = sum(1 for length in lengths if length >= required_end)
        usable_fraction = usable / len(lengths) if lengths else 0.0
        warnings = []
        if rate < args.min_barcode_match_rate:
            warnings.append(
                f"low_whitelist_match: {path.name} matched {rate:.1%}; "
                f"expected >= {args.min_barcode_match_rate:.1%}"
            )
        if BARCODE_READ_MIN_USABLE_FRACTION <= usable_fraction < BARCODE_READ_WARNING_FRACTION:
            warnings.append(
                f"short_barcode_read: {path.name} has {usable_fraction:.1%} reads reaching "
                f"the required CB+UMI end {required_end}"
            )
        checks.append(
            {
                "path": str(path),
                "records_sampled": len(sequences),
                "barcode_match_rate": rate,
                "barcode_match_stats": match_stats,
                "minimum_read_length": min(lengths) if lengths else 0,
                "maximum_read_length": max(lengths) if lengths else 0,
                "required_cb_umi_end": required_end,
                "usable_barcode_reads": usable,
                "usable_barcode_fraction": usable_fraction,
                "warnings": warnings,
                "passed": bool(
                    sequences
                    and lengths
                    and usable_fraction >= BARCODE_READ_MIN_USABLE_FRACTION
                ),
            }
        )
    return checks


def declared_short_umi_selection(
    selected: dict,
    checks: list[dict[str, object]],
    args: argparse.Namespace,
    length_cache: dict,
) -> dict | None:
    """Honor a declared minimum UMI length only for uniform simple 10x inputs."""
    chemistry = selected.get("chemistry_def") or {}
    chemistry_name = str(selected.get("chemistry") or "")
    supported_chemistry = chemistry_name.startswith("SC3Pv3") or chemistry_name in {
        "SC3Pv4", "SC3Pv4-polyA", "SC3Pv4-CS1", "SC5P-R2-v3", "ARC-v1",
    }
    barcode = primary_barcode_test(selected)
    umis = chemistry.get("umi") or []
    if (
        not supported_chemistry
        or len(chemistry.get("barcode") or []) != 1
        or len(umis) != 1
        or not barcode
        or chemistry.get("rna2")
        or (chemistry.get("rna") or {}).get("read_type") != "R2"
        or int((chemistry.get("rna") or {}).get("offset") or 0) != 0
        or (chemistry.get("rna") or {}).get("length") is not None
        or barcode.get("read_type") != "R1"
        or int(barcode.get("offset") or 0) != 0
        or int(barcode.get("length") or 0) != 16
    ):
        return None
    umi = umis[0]
    nominal = int(umi.get("length") or 0)
    minimum = int(umi.get("min_length") or nominal)
    offset = int(umi.get("offset") or 0)
    if (
        umi.get("read_type") != "R1"
        or offset != 16
        or not 0 < minimum < nominal
        or not checks
    ):
        return None
    # Do not let aggregate whitelist evidence rescue a conflicting lane. Full
    # scans below rule out rare/mixed UMI lengths beyond the inference sample.
    observed_lengths = {int(check.get("minimum_read_length") or 0) for check in checks}
    if len(observed_lengths) != 1:
        return None
    read_length = observed_lengths.pop()
    effective = read_length - offset
    if not minimum <= effective < nominal or any(
        int(check.get("maximum_read_length") or 0) != read_length
        or float(check.get("barcode_match_rate") or 0.0) < args.min_barcode_match_rate
        for check in checks
    ):
        return None

    full_checks = []
    for check in checks:
        path = Path(str(check["path"]))
        before = path.stat()
        fingerprint = (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
        cache_key = (str(path.resolve()), fingerprint, read_length)
        if cache_key not in length_cache:
            count = 0
            uniform = True
            with gzip.open(path, "rt", encoding="ascii", errors="strict") as handle:
                while (record := read_fastq_record(handle)) is not None:
                    header, sequence, plus, quality = record
                    sequence = sequence.rstrip("\r\n")
                    quality = quality.rstrip("\r\n")
                    if not header.startswith("@") or not plus.startswith("+") or len(sequence) != len(quality):
                        raise RuntimeError(f"invalid FASTQ record during UMI length validation: {path}")
                    count += 1
                    if len(sequence) != read_length:
                        uniform = False
                        break
            after = path.stat()
            if fingerprint != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns):
                raise RuntimeError(f"FASTQ changed during UMI length validation: {path}")
            length_cache[cache_key] = {
                "path": str(path),
                "size_bytes": before.st_size,
                "mtime_ns": before.st_mtime_ns,
                "inode": before.st_ino,
                "records_checked": count,
                "read_length": read_length,
                "complete_uniform_scan": uniform and count > 0,
            }
        full_check = length_cache[cache_key]
        if not full_check["complete_uniform_scan"]:
            return None
        full_checks.append(full_check)

    adjusted = copy.deepcopy(selected)
    # Keep chemistry_defs immutable; the effective length is a mapper override,
    # not a claim that the library's nominal UMI length changed.
    adjusted["effective_umi_geometry"] = {
        "source": "chemistry_declared_min_length_and_full_fastq_scan",
        "nominal_length": nominal,
        "minimum_length": minimum,
        "effective_length": effective,
        "umi_start": offset + 1,
        "read_length": read_length,
        "full_file_checks": full_checks,
    }
    warning = (
        f"shortened_umi: {selected['chemistry']} uses {effective} observed UMI bases "
        f"(nominal {nominal}; chemistry minimum {minimum}); all barcode FASTQs have "
        f"uniform {read_length}-base reads. Sources are unchanged; fewer UMI bases "
        "can increase molecular collisions relative to full-length UMIs."
    )
    adjusted["input_warnings"] = [*selected.get("input_warnings", []), warning]
    adjusted["per_file_barcode_tests"] = [
        {
            **check,
            "nominal_required_cb_umi_end": check["required_cb_umi_end"],
            "required_cb_umi_end": read_length,
            "usable_barcode_reads": check["records_sampled"],
            "usable_barcode_fraction": 1.0,
            "passed": True,
        }
        for check in checks
    ]
    return adjusted


def sample_10x_metadata_hint(args: argparse.Namespace, sample: str) -> dict | None:
    report = load_platform_inference_report(
        getattr(args, "platform_inference_json", None)
    )
    if not report or not platform_inference_report_matches_requested_scope(report, args):
        return None
    audit = ((report.get("metadata") or {}).get("extra") or {}).get(
        "tenx_chemistry_metadata"
    ) or {}
    sample_audits = audit.get("sample_audits") or {}
    sample_audit = next(
        (
            value
            for key, value in sample_audits.items()
            if str(key).upper() == str(sample).upper()
        ),
        None,
    )
    if isinstance(sample_audit, dict) and sample_audit.get("status") == "explicit":
        return {
            "status": "explicit",
            "prime": sample_audit.get("prime"),
            "version": sample_audit.get("version"),
            "evidence": sample_audit.get("evidence") or [],
            "sample": sample,
        }
    if audit.get("status") == "consensus":
        return {
            "status": "consensus",
            "prime": audit.get("prime"),
            "version": audit.get("version"),
            "sample": sample,
        }
    return None


def tenx_chemistry_candidate_definitions(chemistry_data: dict, allowed: set[str] | None):
    """(name, definition, feature_capture) for every Cell Ranger definition the 10x selection scores.

    --cellranger-chemistry restricts the set; a translated-whitelist (Capture Sequence feature-barcode)
    definition is flagged unless it was named there. Shared by the FASTQ and the tagged-BAM selection.
    """
    for name, chem in chemistry_data.items():
        if allowed and name not in allowed:
            continue
        if not isinstance(chem, dict):
            continue
        feature_capture = bool(
            read_infer.is_feature_capture_chemistry_definition(str(name), chem)
            and not (allowed and name in allowed)
        )
        yield name, chem, feature_capture


def sample_level_10x_retry_records(args: argparse.Namespace) -> list[int]:
    """Records sampled per stream in each attempt of the sample-level 10x selection (FASTQ and BAM)."""
    initial_records = max(1, int(getattr(args, "infer_max_records", 1000)))
    retry_schedule = [initial_records]
    retry_schedule.extend(
        records
        for records in SAMPLE_LEVEL_10X_CHEMISTRY_RETRY_RECORDS
        if records > initial_records
    )
    return retry_schedule


def evaluate_sample_10x_chemistry(
    sample_dir: Path,
    args: argparse.Namespace,
    sample: str | None = None,
    diagnostics: dict | None = None,
    forced_from: float | None = None,
) -> tuple[dict | None, str]:
    """Sample-level 10x chemistry selection.  diagnostics, when given, receives the best feature-barcode
    candidate and whether no gene-expression chemistry reached the whitelist threshold.  forced_from is the
    --min-barcode-match-rate a --force-platform 10x selection (run with the lowered threshold) falls below."""
    if not (args.cellranger_chemistry_defs and args.cellranger_barcodes_dir):
        return None, "Cell Ranger chemistry_defs/barcodes were not provided"

    chemistry_defs = Path(args.cellranger_chemistry_defs)
    sample = sample or sample_dir.name
    barcodes_dir = Path(args.cellranger_barcodes_dir)
    chemistry_data = load_cellranger_chemistry_defs(chemistry_defs)
    allowed = set(args.cellranger_chemistry or []) or None
    retry_schedule = sample_level_10x_retry_records(args)
    # A project-level assignment can describe a sibling GSM with a different
    # deposited layout. Only a sample-local assignment is independent evidence
    # that this sample's raw role is an index stream.
    assignment = load_read_structure_assignment(sample_dir)
    assignment_index_roles = {
        raw_source_role(assignment.get(role, "NULL"))
        for role in ("I1", "I2")
    } - {"", "NULL"}

    best_below_threshold = None
    best_role_summary = ""
    best_feature_capture = None
    length_cache: dict = {}
    for max_records in retry_schedule:
        role_data_kwargs = {
            "max_files": args.infer_max_files,
            "max_records": max_records,
        }
        if assignment_index_roles:
            role_data_kwargs["protected_raw_roles"] = assignment_index_roles
        (
            stats,
            sequences_by_suffix,
            qualities_by_suffix,
            pseudo_to_role,
            protected_index_suffixes,
        ) = sample_role_data(sample_dir, **role_data_kwargs)
        if len(stats) < 2:
            return None, "fewer than two FASTQ roles were available for sample-level 10x inference"

        candidates = []
        for name, chem, feature_capture in tenx_chemistry_candidate_definitions(chemistry_data, allowed):
            if feature_capture:
                # translated-whitelist (Capture Sequence feature-barcode) definition: evidence
                # of a feature library, never a GEX candidate (see read_infer)
                if read_infer.is_overhang_only_translation_definition(chem):
                    continue   # OCM: ties with its gene-expression sibling; not feature-barcode evidence
                feature_candidate = read_infer.evaluate_chemistry(
                    name,
                    chem,
                    stats=stats,
                    sequences_by_suffix=sequences_by_suffix,
                    barcodes_dir=barcodes_dir,
                    whitelist_cache=_WHITELIST_CACHE,
                    qualities_by_suffix=qualities_by_suffix,
                    protected_index_suffixes=protected_index_suffixes,
                )
                if feature_candidate and (
                    best_feature_capture is None
                    or float(feature_candidate.get("score") or 0.0)
                    > float(best_feature_capture.get("score") or 0.0)
                ):
                    best_feature_capture = dict(feature_candidate)
                    if diagnostics is not None:
                        diagnostics["best_feature_capture"] = best_feature_capture
                continue
            candidate = read_infer.evaluate_chemistry(
                name,
                chem,
                stats=stats,
                sequences_by_suffix=sequences_by_suffix,
                barcodes_dir=barcodes_dir,
                whitelist_cache=_WHITELIST_CACHE,
                qualities_by_suffix=qualities_by_suffix,
                protected_index_suffixes=protected_index_suffixes,
            )
            if candidate:
                candidate = dict(candidate)
                for barcode_test in candidate.get("barcode_tests") or []:
                    whitelist_path = Path(str(barcode_test.get("whitelist_path") or ""))
                    if whitelist_path.is_file():
                        barcode_test["whitelist_normalized_sha256"] = (
                            read_infer.inspect_barcode_whitelist(whitelist_path)[
                                "normalized_sha256"
                            ]
                        )
                candidate["chemistry_def"] = chem
                candidate["pseudo_to_raw_role"] = dict(pseudo_to_role)
                candidate["protected_index_pseudo_suffixes"] = sorted(
                    protected_index_suffixes,
                    key=int,
                )
                candidate["protected_index_raw_roles"] = sorted(
                    {
                        pseudo_to_role[pseudo]
                        for pseudo in protected_index_suffixes
                    }
                )
                candidate["assignment_protected_index_raw_roles"] = sorted(
                    set(pseudo_to_role.values()) & assignment_index_roles
                )
                candidate["role_summary"] = summarize_pseudo_roles(stats, pseudo_to_role)
                candidate["records_sampled_per_role"] = max_records
                candidates.append(candidate)

        if not candidates:
            best_role_summary = summarize_pseudo_roles(stats, pseudo_to_role)
            continue

        candidates.sort(key=lambda item: (item["score"], item["min_match_rate"]), reverse=True)
        preferred, metadata_tiebreak = read_infer.select_metadata_preferred_chemistry(
            candidates,
            chemistry_data,
            args.min_barcode_match_rate,
            sample_10x_metadata_hint(args, sample),
        )
        candidates = [preferred] + [
            candidate
            for candidate in candidates
            if candidate is not preferred
        ]
        evaluated_candidates = []
        for selected in candidates:
            if selected["score"] < args.min_barcode_match_rate:
                break
            per_file_checks = selected_chemistry_per_file_checks(sample_dir, selected, args, max_records)
            selected["per_file_barcode_tests"] = per_file_checks
            failed_files = [check for check in per_file_checks if not check["passed"]]
            if failed_files:
                shortened = declared_short_umi_selection(selected, per_file_checks, args, length_cache)
                if shortened is not None:
                    selected = shortened
                    per_file_checks = selected["per_file_barcode_tests"]
                    failed_files = []
            if per_file_checks and not failed_files:
                selected["metadata_tiebreak"] = {
                    **metadata_tiebreak,
                    "mapper_selected": selected.get("chemistry"),
                    "preferred_candidate_passed_per_file": (
                        selected.get("chemistry") == preferred.get("chemistry")
                    ),
                }
                if selected.get("chemistry") != preferred.get("chemistry"):
                    selected["metadata_tiebreak"]["status"] = (
                        "preferred_candidate_failed_per_file_fallback"
                    )
                selected["input_warnings"] = list(selected.get("input_warnings", [])) + [
                    warning
                    for check in per_file_checks
                    for warning in (check.get("warnings") or [])
                ]
                strand_alternatives = tenx_strand_alternatives(
                    str(selected.get("chemistry") or ""),
                    selected.get("chemistry_def") or {},
                    chemistry_data,
                )
                if strand_alternatives:
                    selected["strand_alternatives"] = strand_alternatives
                whitelist_clause = (
                    f"aggregate whitelist score {selected['score']:.1%} is below --min-barcode-match-rate "
                    f"{forced_from:.1%}, accepted under --force-platform 10x down to "
                    f"{args.min_barcode_match_rate:.0%}"
                    if forced_from is not None and selected["score"] < forced_from
                    else f"aggregate whitelist score {selected['score']:.1%} >= {args.min_barcode_match_rate:.1%}"
                )
                return selected, (
                    f"sample-level 10x chemistry {selected['chemistry']} passed "
                    f"the >= {BARCODE_READ_MIN_USABLE_FRACTION:.0%} barcode-read length threshold in all "
                    f"{len(per_file_checks)} FASTQ stream(s); {whitelist_clause}; "
                    f"exact={selected.get('exact_score', 0.0):.1%}, "
                    f"one-N-rescued={selected.get('n_rescued_score', 0.0):.1%}, "
                    "low-Q-one-mismatch-rescued="
                    f"{selected.get('low_quality_rescued_score', 0.0):.1%}"
                )
            if failed_files:
                short_tag = short_barcode_read_diagnosis(sample_dir, selected, failed_files, args)
                selected["per_file_failure"] = (f"{short_tag}: " if short_tag else "") + "; ".join(
                    f"{Path(str(check['path'])).name}:rate={float(check['barcode_match_rate']):.1%},"
                    f"usable_length={float(check['usable_barcode_fraction']):.1%},"
                    f"required={check['required_cb_umi_end']}"
                    for check in failed_files[:8]
                )
            elif not per_file_checks:
                selected["per_file_failure"] = "no per-file barcode/UMI checks could be resolved"
            evaluated_candidates.append(selected)

        selected = evaluated_candidates[0] if evaluated_candidates else candidates[0]
        if best_below_threshold is None or (selected["score"], selected["min_match_rate"]) > (
            best_below_threshold["score"],
            best_below_threshold["min_match_rate"],
        ):
            best_below_threshold = selected
            best_role_summary = selected["role_summary"]

    if (
        best_feature_capture is not None
        and float(best_feature_capture.get("score") or 0.0) >= args.min_barcode_match_rate
        and (
            best_below_threshold is None
            or float(best_below_threshold.get("score") or 0.0) < args.min_barcode_match_rate
        )
    ):
        return None, (
            "feature_barcode_capture_library: translated-whitelist chemistry "
            f"{best_feature_capture['chemistry']} scored "
            f"{float(best_feature_capture['score']):.1%} >= {args.min_barcode_match_rate:.1%} while "
            "the best GEX chemistry scored "
            f"{float((best_below_threshold or {}).get('score') or 0.0):.1%}; Capture Sequence "
            "feature-barcode reads are not GEX and are excluded from GEX mapping; roles: "
            f"{best_role_summary}"
        )
    if best_below_threshold:
        per_file_failure = str(best_below_threshold.get("per_file_failure") or "")
        if per_file_failure:
            return None, (
                f"best sample-level 10x chemistry {best_below_threshold['chemistry']} was inconsistent "
                f"across FASTQ streams: {per_file_failure}; roles: {best_role_summary}"
            )
        if diagnostics is not None:
            diagnostics["below_threshold"] = True
        return None, (
            f"best sample-level 10x chemistry {best_below_threshold['chemistry']} scored "
            f"{best_below_threshold['score']:.1%}; required >= {args.min_barcode_match_rate:.1%}; "
            f"roles: {best_role_summary}"
        )
    return None, f"no Cell Ranger chemistry candidates could be evaluated; roles: {best_role_summary}"


def forced_10x(args: argparse.Namespace) -> bool:
    """--force-platform 10x: the user declared a 10x gene-expression deposit (see forced_10x_sample_chemistry)."""
    return read_infer.is_forced_10x(getattr(args, "force_platform", None))


def forced_10x_sample_chemistry(sample_dir: Path, args: argparse.Namespace, sample: str) -> tuple[dict | None, str]:
    """--force-platform 10x after no gene-expression chemistry reached --min-barcode-match-rate for a sample.

    The sample-level selection runs again with the whitelist threshold lowered to
    read_infer.FORCED_10X_MIN_WHITELIST_SCORE; its choice (the per-file barcode-read checks still apply) is
    used unless a feature-barcode (translated gel-bead or probe whitelist; not the overhang-only OCM
    definitions) chemistry scores at least as high.  Returns
    (None, reason) when the reads carry no 10x gene-expression barcode.
    """
    floor = read_infer.FORCED_10X_MIN_WHITELIST_SCORE
    forced_args = argparse.Namespace(**vars(args))
    forced_args.min_barcode_match_rate = min(floor, args.min_barcode_match_rate)
    diagnostics: dict = {}
    selected, reason = evaluate_sample_10x_chemistry(
        sample_dir, forced_args, sample, diagnostics=diagnostics, forced_from=args.min_barcode_match_rate,
    )
    feature = diagnostics.get("best_feature_capture") or {}
    if selected is None:
        if str(reason).startswith("feature_barcode_capture_library"):
            return None, f"--force-platform 10x: the barcode reads are a feature-barcode library, not gene expression ({reason})"
        if diagnostics.get("below_threshold"):
            return None, (
                f"--force-platform 10x: the barcode reads do not carry a 10x gene-expression barcode ({reason}); "
                f"the override accepts whitelist scores down to {floor:.0%}"
            )
        return None, f"--force-platform 10x: {reason}"
    if feature and float(feature.get("score") or 0.0) >= float(selected.get("score") or 0.0):
        return None, (
            "--force-platform 10x: the barcode reads match the feature-barcode capture whitelist of "
            f"{feature.get('chemistry')} ({float(feature.get('score') or 0.0):.1%}) at least as well as any 10x "
            f"gene-expression whitelist (best {selected.get('chemistry')}: {float(selected.get('score') or 0.0):.1%}); "
            "they are a feature-barcode library, not gene expression"
        )
    if float(selected.get("score") or 0.0) < args.min_barcode_match_rate:
        selected = dict(selected)
        selected["forced_below_threshold"] = {
            "force_platform": "10x",
            "min_barcode_match_rate": float(args.min_barcode_match_rate),
            "forced_floor": floor,
        }
        warning = read_infer.forced_10x_warning(selected)
        selected["input_warnings"] = list(selected.get("input_warnings") or []) + [warning]
        print(f"[WARNING] {sample}: {warning}", file=sys.stderr)
    return selected, reason


FORCED_10X_REFUSAL_PATTERNS = (
    (
        re.compile(r"best sample-level 10x chemistry (\S+) scored ([0-9.]+%)"),
        "best {0} {1}, below the {floor} floor",
    ),
    (
        re.compile(
            r"feature-barcode capture whitelist of (\S+) \(([0-9.]+%)\) at least as well as any 10x "
            r"gene-expression whitelist \(best (\S+): ([0-9.]+%)\)"
        ),
        "a feature-barcode library: {0} {1}, gene expression {2} {3}",
    ),
)


def forced_10x_refusal_lines(rows: list[dict], blocking_rows: list[dict], args: argparse.Namespace) -> list[str]:
    """A designed halt when --force-platform 10x refused GSMs: which ones, why, and the rerun without them."""
    if not forced_10x(args) or not all(
        str(row.get("reason") or "").startswith("--force-platform 10x:") for row in blocking_rows
    ):
        return []
    floor = f"{read_infer.FORCED_10X_MIN_WHITELIST_SCORE:.0%}"

    def alias(row: dict) -> str:
        return str(row.get("source_sample_alias") or row.get("gsm_accession") or row.get("sample") or "")

    def why(reason: str) -> str:
        for pattern, text in FORCED_10X_REFUSAL_PATTERNS:
            match = pattern.search(reason)
            if match:
                return text.format(*match.groups(), floor=floor)
        return "a feature-barcode library" if "feature-barcode" in reason else "see mapper_inputs_manifest.tsv"

    refused = [alias(row) for row in blocking_rows]
    refused_rows = {id(row) for row in blocking_rows}
    # GSMs with a mapper script (or manifest); other endpoints (non-GEX, non-target) are left out of the rerun
    mapped = list(dict.fromkeys(
        alias(row) for row in rows
        if id(row) not in refused_rows and "generated" in str(row.get("status") or "")
    ))
    lines = [
        f"[ACTION] Halting automatic mapping: --force-platform 10x refused {len(refused)} GSM(s): "
        + "; ".join(f"{name} ({why(str(row.get('reason') or ''))})" for name, row in zip(refused, blocking_rows))
        + "."
    ]
    if mapped:
        lines.append(
            f"[ACTION] To map the other GSMs, rerun with --sample-alias {','.join(mapped)} --force-platform 10x."
        )
    else:
        lines.append(
            "[ACTION] No GSM of this selection passes the forced 10x check: their barcode reads are not 10x "
            "gene-expression barcode reads."
        )
    return lines


# tenx_strand_undetermined_reason / bam_strand_undetermined_reason: (3' chemistry, 5' chemistry) of the rerun
TENX_STRAND_UNDETERMINED_RE = re.compile(
    r"^10x cDNA strand undetermined: .*--solo-strand Forward \(3', --cellranger-chemistry (\S+)\) "
    r"or --solo-strand Reverse \(5', --cellranger-chemistry (\S+)\)$"
)
# Refusals of the sample-level 10x checks that are made on purpose: the barcode reads score below
# --min-barcode-match-rate, a barcode read is shorter than its chemistry needs, the runs of a GSM do not support one
# chemistry, or barcode and transcript reads are not deposited as pairs. A run without --force-platform reports them
# as a designed halt as well; any other reason is still reported as a failure. The halt does not offer
# --force-platform 10x: a forced run refuses feature-barcode reads, so the override would not clear every low score.
DESIGNED_10X_REFUSALS = (
    (
        re.compile(r"^best sample-level 10x chemistry (\S+) scored ([0-9.]+%); required >= ([0-9.]+%)"),
        "{1} of its barcode reads match the {0} whitelist, below the {2} required",
    ),
    (
        re.compile(
            r"^best sample-level 10x chemistry (\S+) was inconsistent across FASTQ streams: "
            r".*?barcode_read_short_of_chemistry_requirement\(([0-9]+)nt<([0-9]+)nt\)"
        ),
        "its deposited barcode/UMI read is {1} nt, shorter than the {2} nt that {0} needs",
    ),
    (
        re.compile(r"^best sample-level 10x chemistry (\S+) was inconsistent across FASTQ streams"),
        "its runs do not support {0} consistently (in some runs the barcode reads are too short or miss the whitelist)",
    ),
    (
        re.compile(r"^sample-level 10x inference selected barcode=\S+ \(([0-9]+) files\) and cDNA=\S+ \(([0-9]+) files\); "
                   r"file counts differ"),
        "its local FASTQs pair {0} barcode-read files with {1} transcript-read files (check that every run was "
        "downloaded completely)",
    ),
    (
        TENX_STRAND_UNDETERMINED_RE,
        "the reads do not show whether the cDNA read runs with the genes (3', {0}) or against them (5', {1})",
    ),
)


def designed_10x_refusal_lines(rows: list[dict], blocking_rows: list[dict], args: argparse.Namespace) -> list[str]:
    """A designed halt when the sample-level 10x checks refused GSMs of a run without --force-platform 10x.

    Every refused GSM must carry one of the reasons of DESIGNED_10X_REFUSALS; otherwise nothing is returned and the
    refusal stays a failure.
    """
    if not blocking_rows:
        return []
    forced = forced_10x(args)
    if forced and not all(TENX_STRAND_UNDETERMINED_RE.search(str(row.get("reason") or "")) for row in blocking_rows):
        # under --force-platform 10x only the undetermined orientation is a designed halt here
        return []
    force = " --force-platform 10x" if forced else ""

    def alias(row: dict) -> str:
        return str(row.get("source_sample_alias") or row.get("gsm_accession") or row.get("sample") or "")

    refused = []
    for row in blocking_rows:
        if row.get("status") != "skipped_mapper_input_unavailable" or row.get("platform") != "10x":
            return []
        reason = str(row.get("reason") or "")
        for pattern, text in DESIGNED_10X_REFUSALS:
            match = pattern.search(reason)
            if match:
                refused.append((alias(row), text.format(*match.groups())))
                break
        else:
            return []
    refused_rows = {id(row) for row in blocking_rows}
    mapped = list(dict.fromkeys(
        alias(row) for row in rows
        if id(row) not in refused_rows and "generated" in str(row.get("status") or "")
    ))
    lines = [
        f"[ACTION] Halting automatic mapping: the 10x barcode checks refused {len(refused)} GSM(s): "
        + "; ".join(f"{name} ({why})" for name, why in refused)
        + "."
    ]
    if mapped:
        lines.append(f"[ACTION] To map the other GSMs, rerun with --sample-alias {','.join(mapped)}{force}.")
    else:
        lines.append("[ACTION] No GSM of this selection can be mapped automatically as deposited; the reasons are in "
                     "mapper_inputs_manifest.tsv.")
    return lines + strand_rerun_action_lines(blocking_rows, args)


def strand_rerun_action_lines(blocking_rows: list[dict], args: argparse.Namespace) -> list[str]:
    """The --solo-strand rerun of every GSM refused for an undetermined 10x cDNA orientation (also when other refusals
    of the selection leave no designed halt to carry it)."""
    force = " --force-platform 10x" if forced_10x(args) else ""
    lines = []
    for row in blocking_rows:
        match = TENX_STRAND_UNDETERMINED_RE.search(str(row.get("reason") or ""))
        if match:
            name = str(row.get("source_sample_alias") or row.get("gsm_accession") or row.get("sample") or "")
            lines.append(
                f"[ACTION] To map {name}, name its kit from the GEO/ENA record: rerun with --sample-alias "
                f"{name}{force} --solo-strand Forward (3', {match.group(1)}) or --solo-strand Reverse (5', "
                f"{match.group(2)})."
            )
    return lines


_SHORT_BARCODE_READ_REPORTED: set[str] = set()


def short_barcode_read_diagnosis(
    sample_dir: Path,
    selected: dict,
    failed_files: list[dict[str, object]],
    args: argparse.Namespace,
) -> str | None:
    """Explain a length-only chemistry failure: whitelist matches, but the barcode read is short.

    Some pools were deposited with a 25-nt R1 for 3' v2 (16 barcode + 10 UMI = 26): every
    barcode matches the whitelist, yet no read reaches the CB+UMI end.  Cell Ranger rejects such
    reads too ("no reads to process" below the chemistry minimum); UniScFlow does not shorten the
    UMI on its own.  Returns a classification tag for the manifest and prints WARNING/ACTION lines.
    """
    if not failed_files:
        return None
    try:
        threshold = float(getattr(args, "min_barcode_match_rate", 0.0) or 0.0)
        length_only = all(
            float(check.get("barcode_match_rate") or 0.0) >= threshold
            and float(check.get("usable_barcode_fraction") or 0.0) < BARCODE_READ_MIN_USABLE_FRACTION
            for check in failed_files
        )
        if not length_only:
            return None
        required = max(int(check.get("required_cb_umi_end") or 0) for check in failed_files)
        observed = max(int(check.get("maximum_read_length") or check.get("minimum_read_length") or 0) for check in failed_files)
    except (TypeError, ValueError):
        return None
    if not required or not observed or observed >= required:
        return None
    shortfall = required - observed
    chemistry = str(selected.get("chemistry") or "10x")
    umi = ((selected.get("chemistry_def") or {}).get("umi") or [{}])[0]
    umi_len = int(umi.get("length") or 0) if isinstance(umi, dict) else 0
    rate = min(float(check.get("barcode_match_rate") or 0.0) for check in failed_files)
    tag = f"barcode_read_short_of_chemistry_requirement({observed}nt<{required}nt)"
    # Every chemistry sharing the whitelist, and every sampling retry, fails the same way: report the
    # first (preferred) chemistry once per sample.
    report_key = str(sample_dir.resolve())
    if report_key in _SHORT_BARCODE_READ_REPORTED:
        return tag
    _SHORT_BARCODE_READ_REPORTED.add(report_key)
    print(
        f"[uniscflow] WARNING: {sample_dir.name}: barcode read is {shortfall} base(s) short of the {chemistry} "
        f"requirement ({observed} nt observed, {required} nt = barcode + UMI needed) although {rate:.1%} of "
        "barcodes match the whitelist; the deposited barcode/UMI read was truncated.",
        file=sys.stderr,
    )
    print(
        "[uniscflow] ACTION: Cell Ranger rejects these reads as well (below the chemistry minimum read length); "
        "UniScFlow does not shorten the UMI automatically."
        + (
            f" A manual STARsolo run with --soloUMIlen {umi_len - shortfall} could map it at reduced UMI resolution."
            if umi_len and umi_len - shortfall > 0 else ""
        ),
        file=sys.stderr,
    )
    return tag


def is_flex_chemistry(chemistry: str) -> bool:
    value = str(chemistry or "").strip().upper()
    return (
        value == "SFRP"
        or value.startswith("SFRP-")
        or value.startswith("MFRP-")
        or value.startswith("FLEX-V2-")
    )


def primary_barcode_test(selected: dict) -> dict | None:
    tests = []
    for test in selected.get("barcode_tests") or []:
        kind = str(test.get("kind") or "").lower()
        whitelist = str(test.get("whitelist") or "")
        if kind == "overhang" or not whitelist:
            continue
        tests.append(test)
    if not tests:
        return None
    return max(tests, key=lambda test: (float(test.get("match_rate") or 0.0), int(test.get("length") or 0)))


def role_for_selected_read(selected: dict, read_key: str) -> str | None:
    pseudo = (selected.get("roles") or {}).get(read_key)
    if not pseudo or pseudo == "NULL":
        return None
    return (selected.get("pseudo_to_raw_role") or {}).get(str(pseudo))


TENX_STRAND_PROBE_MAX_READS = 20_000
TENX_STRAND_PROBE_MIN_ASSIGNED_READS = 300
TENX_STRAND_PROBE_SENSE_MIN = 0.7
TENX_STRAND_PROBE_SENSE_MAX_FOR_ANTISENSE = 0.3
# When the probe above cannot decide (sense fraction between the limits, or too few gene-assigned reads), reads
# from inside the files are counted by STARsolo twice, once per orientation, with the barcode geometry and
# whitelist of the selected chemistry (reads with invalid barcodes count in neither: they can be the sense reads
# that make the probe inconclusive). The head of a file can misrepresent the library, so the trial
# skips it. Calibrated on short read sets of GSMs whose orientation is known: >= 1.5-fold
# and >= 10 points made no wrong call; a library with few gene-assigned reads (single nuclei) is decided at >= 5-fold
# and >= 3 points. Smaller margins (1.3-fold, or 5 points) made wrong calls.
TENX_STRAND_TRIAL_READS = 20_000
TENX_STRAND_TRIAL_SKIP_READS = 1_000_000
TENX_STRAND_TRIAL_MIN_SKIP_READS = 100_000
TENX_STRAND_TRIAL_MIN_RATIO = 1.5
TENX_STRAND_TRIAL_MIN_DIFFERENCE = 0.10
TENX_STRAND_TRIAL_LOW_YIELD_MIN_RATIO = 5.0
TENX_STRAND_TRIAL_LOW_YIELD_MIN_DIFFERENCE = 0.03
# A coordinate-sorted BAM holds one genomic region at any point of the file, so the BAM trial keeps an evenly spread
# subset of the first records instead of a contiguous window.
TENX_STRAND_TRIAL_BAM_WINDOW = 4_000_000
# The probe loads the whole STAR index (~25 GB for mm10). On a host whose page cache is full of dirty download data
# that load can crawl at a few MB/s (about 3.5 h projected on one such host); a timeout silently keeps the barcode-only choice,
# which for a 5' sample misread as 3' v2 means Forward counting, so the limit only guards against a true hang.
TENX_STRAND_PROBE_TIMEOUT_SECONDS = 6 * 3600

# A 5' V(D)J library shares the cell barcodes and the read geometry of its GEX library, so barcode evidence
# cannot tell them apart; its cDNA reads fall almost entirely in T/B-cell receptor genes (GENCODE TR_*/IG_*
# types). Stub mappings: TCR libraries 94-97 % of gene-assigned reads, 5' GEX up to 43 % (plasma-cell rich).
TENX_VDJ_MIN_RECEPTOR_SHARE = 0.8
# A TCR library with more carry-over of non-receptor cDNA can fall below that limit (70-77 % of gene-assigned
# reads) while its gene-assigned reads are still largely in T-cell receptor genes (GENCODE TR_* types).
# In gene-expression libraries, at most 2 % of gene-assigned probe reads fall in TR_* genes; TCR libraries put
# 15-59 % there, none in between.
# Immunoglobulin genes are left out of
# this limit because plasma-cell rich gene-expression samples put up to 71 % of reads in receptor genes.
TENX_VDJ_MIN_TCR_SHARE = 0.10
# A BCR (or TCR) library whose own record names it (sample title, experiment title or library name: "BCR enriched",
# "..._BCR", "BCR-derived cDNA", V(D)J, contig) is refused once its receptor reads exceed those of gene
# expression from the same cells: such libraries put 3-79 % of gene-assigned probe reads in receptor genes (e.g.
# "BCR-derived cDNA" 3-15 %), their "mRNA-derived" gene-expression siblings about 0.1 %. Series- or protocol-level
# words are not used, because a plasma-cell rich gene-expression GSM of a GEX+V(D)J study shares them.
TENX_VDJ_DECLARED_MIN_RECEPTOR_SHARE = 0.02
# The receptor word must name the library: "BCR enriched", "TCR library", "BCR-derived cDNA", V(D)J or contig, or a
# "_BCR"/"_TCR" suffix of the sample name. Assay lists ("scRNA-seq, scTCR-seq", "TCR repertoire") do not name it.
TENX_VDJ_LIBRARY_NAME_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:BCR|TCR)[-_\s]*(?:enrich\w*|derived|librar\w*)"
    r"|(?<![A-Za-z0-9])(?:V\(D\)J|VDJ|contigs?)(?![A-Za-z0-9])",
    re.IGNORECASE,
)
TENX_VDJ_LIBRARY_SUFFIX_RE = re.compile(r"_(?:BCR|TCR)(?![A-Za-z0-9])", re.IGNORECASE)
# ... unless the same field names gene expression ("..._GEX", "mRNA-derived", transcriptome), lists an RNA assay next to a
# receptor assay ("scRNA-seq with scTCR-seq"), names the kit ("VDJ kit") or a state of the cells ("anti-BCR",
# "TCR-/-", "TCR transgenic", "BCR crosslinking"); a suffix right after an RNA word ("Patient1_RNA_TCR") does not count
TENX_VDJ_GEX_DECLARATION_RE = re.compile(
    r"GEX|(?<![A-Za-z0-9])(?:gene[-_\s]*expression|mRNA|transcriptom\w*)(?![A-Za-z0-9])"
    r"|(?:VDJ|V\(D\)J)[-_\s]*(?:kit|protocol|chemistr\w*|reagent\w*|compatible)"
    r"|anti[-\s]*(?:BCR|TCR|IG)|(?:BCR|TCR)\w*[-\s]*(?:-/-|knock\w*|KO\b|deficien\w*|transgen\w*|stimulat\w*|engag\w*|"
    r"crosslink\w*|cross-link\w*|signal\w*|engineer\w*|-T\b)",
    re.IGNORECASE,
)
TENX_VDJ_RNA_ASSAY_RE = re.compile(r"(?:sc|sn)?RNA(?![A-Za-z])", re.IGNORECASE)
TENX_VDJ_RECEPTOR_ASSAY_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:sc)?(?:BCR|TCR)[-_\s]*(?:seq\w*|repertoire\w*|librar\w*)"
    r"|(?<![A-Za-z0-9])(?:V\(D\)J|VDJ)(?![A-Za-z0-9])",
    re.IGNORECASE,
)
TENX_VDJ_RNA_SUFFIX_RE = re.compile(r"RNA(?:[-_\s]*seq\w*)?_(?:BCR|TCR)(?![A-Za-z0-9])", re.IGNORECASE)
TENX_VDJ_DECLARATION_FIELDS = ("sample_title", "experiment_title", "library_name")
# A multi-run 5' sample whose pooled cDNA probe puts at least this share of gene-assigned reads in receptor genes is
# probed run by run (GEX samples reach 0-44 %, a GEX sample holding one TCR run ~45 %).
TENX_VDJ_RUN_SCREEN_MIN_SHARE = 0.15
TENX_VDJ_RUN_PROBE_READS = 4000

# Feature-barcode libraries (hashtag, antibody, CellPlex, MULTI-seq) also share the cell barcodes. Their cDNA
# read is a short synthetic construct: one capture handle or a poly(A) at a fixed distance from the read start.
# The screen below is alignment-free; a flagged file is confirmed only when its reads do not map to the genome,
# because a cDNA library dominated by one PCR jackpot can also repeat one sequence at a fixed offset.
# Two construct shapes are recognized besides a single constant k-mer:
# - poly(A) right after a 12-20 nt tag (TotalSeq-A/B hashtag and antibody tags). Runs that carry 30-45 % of cDNA
#   along with the tags (tags in 41-59 % of reads, 30-46 % of probe reads on the genome) are feature-barcode
#   runs too, so this shape is confirmed below a looser genome-mapping limit.
#   Gene-expression cDNA reads reach at most 17 % poly(A) at those positions.
# - the 10x TSO reverse complement after a tag whose sequences repeat (TotalSeq-C hashtags on 5' kits: such a
#   library can be filed under a GEX title, 95 % TSO and 83 % of reads on 50 tag k-mers).
#   A 5' gene-expression library with very short inserts also shows the TSO, but its inserts do not repeat, so
#   both the TSO share and the tag concentration are required (GEX libraries show at most 5 % TSO).
# A 5' gene-expression library whose cDNA was read from its oligo-dT end starts the cDNA read with the poly(dT) RT
# primer (for example, in 69 % of reads), so the primer and the T run repeat at fixed offsets; like the TSO,
# they are not a capture handle.
FEATURE_BARCODE_SCREEN_READS = 4000
FEATURE_BARCODE_SCREEN_MIN_READS = 200
FEATURE_BARCODE_SCREEN_KMER = 15
FEATURE_BARCODE_SCREEN_OFFSETS = range(5, 61)
FEATURE_BARCODE_CONSTANT_MIN_SHARE = 0.6
FEATURE_BARCODE_POLYA_TAG = re.compile(r"^[ACGTN]{12,20}A{10}")
FEATURE_BARCODE_POLYA_TAG_MIN_SHARE = 0.3
FEATURE_BARCODE_POLYA_TAG_MAX_GENOME_MAPPED = 0.6
FEATURE_BARCODE_TSO_TAG_MIN_SHARE = 0.3
FEATURE_BARCODE_TAG_OFFSETS = range(0, 31)
FEATURE_BARCODE_TAG_TOP_KMERS = 50
FEATURE_BARCODE_TAG_MIN_CONCENTRATION = 0.5
FEATURE_BARCODE_PROBE_READS = 4000
FEATURE_BARCODE_MAX_GENOME_MAPPED = 0.2
# A flagged construct whose reads do map, but almost never onto genes, is still not gene expression: the poly(A)
# stretch of an antibody tag maps to many loci (88 % of the reads of a TotalSeq-A library, of which 2.5 % were
# gene-assigned), whereas gene-expression reads fall on genes even when their inserts are short.
FEATURE_BARCODE_MAX_GENE_ASSIGNED = 0.05
SMART_TEMPLATE_SWITCH_OLIGO = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
TENX_POLYDT_RT_PRIMER = "AAGCAGTGGTATCAACGCAGAGTAC" + "T" * 30   # 10x 5' poly(dT) RT primer without its VN anchor
TENX_TSO_REVERSE_COMPLEMENT = "CCCATATAAGAAA"
NON_GEX_LIBRARY_STATUSES = {"non_target_vdj", "non_target_feature_barcode"}


class NonGexLibraryDetected(RuntimeError):
    """A selected 10x sample whose reads are not a gene-expression library (V(D)J or feature barcode)."""

    def __init__(self, modality: str, message: str, evidence: dict | None = None):
        super().__init__(message)
        self.modality = modality
        self.evidence = evidence or {}


def tenx_cdna_read_strand(chemistry: dict, read_type: str = "R2") -> str:
    """Orientation of the read that STARsolo receives as cDNA, from Cell Ranger's chemistry definition.

    Cell Ranger records `strandedness` for the chemistry's `rna` read: "+" means the read has the
    orientation of the mRNA (3' kits, R2), "-" the opposite orientation (5' R2 kits). When the mapped
    read is the `rna2` mate of a paired-end definition (SC5P-PE maps R2 here), it has the opposite
    orientation of `rna`. Returns "+", "-" or "" when the definition does not determine it.
    """
    chemistry = chemistry or {}
    strandedness = str(chemistry.get("strandedness") or "").strip()
    if strandedness not in {"+", "-"}:
        return ""
    rna = chemistry.get("rna") or {}
    rna2 = chemistry.get("rna2") or {}
    if isinstance(rna, dict) and rna.get("read_type") == read_type:
        return strandedness
    if isinstance(rna2, dict) and rna2.get("read_type") == read_type:
        return "-" if strandedness == "+" else "+"
    return ""


def _tenx_whitelist_names(definition: dict) -> tuple[str, ...]:
    names = []
    for item in definition.get("barcode") or []:
        if isinstance(item, dict):
            whitelist = item.get("whitelist")
            names.append(str((whitelist or {}).get("name") if isinstance(whitelist, dict) else whitelist or ""))
    return tuple(names)


def tenx_strand_alternatives(name: str, chemistry: dict, chemistry_data: dict) -> list[dict]:
    """Chemistries that barcode evidence cannot separate from `name` but that read the cDNA the other way.

    3' v2 (SC3Pv2) and 5' R2 (SC5P-R2) share the 737K-august-2016 whitelist, a 16-nt barcode, a
    10-nt UMI and R2 as the cDNA read, so every barcode test scores them identically; only the
    orientation of R2 relative to the mRNA differs. Candidates must be plain standard GEX definitions
    with the same mapper geometry and the same barcode whitelist(s).
    """
    chemistry = chemistry or {}
    if not read_infer.is_plain_standard_10x_gex_definition(name, chemistry):
        return []
    own = tenx_cdna_read_strand(chemistry, "R2")
    if own not in {"+", "-"}:
        return []
    signature = read_infer.chemistry_mapper_geometry_signature(chemistry)
    whitelists = _tenx_whitelist_names(chemistry)
    alternatives = []
    for other, definition in sorted((chemistry_data or {}).items()):
        if other == name or not isinstance(definition, dict):
            continue
        if not read_infer.is_plain_standard_10x_gex_definition(other, definition):
            continue
        if read_infer.chemistry_mapper_geometry_signature(definition) != signature:
            continue
        if _tenx_whitelist_names(definition) != whitelists:
            continue
        strand = tenx_cdna_read_strand(definition, "R2")
        if strand in {"+", "-"} and strand != own:
            alternatives.append({"chemistry": other, "cdna_strand": strand})
    return alternatives


def _write_fastq_subset(paths: list[Path], destination: Path, max_reads: int) -> int:
    """Copy up to max_reads records, an equal share from each file first, then the rest from files that have more.

    Reading every lane keeps one run from speaking for the whole sample (a GSM can hold a V(D)J run next to GEX runs).
    """
    written = 0
    taken = [0] * len(paths)
    with destination.open("w") as out:
        quota = max(1, max_reads // max(1, len(paths)))
        for limit in (quota, max_reads):
            for position, path in enumerate(paths):
                if written >= max_reads:
                    break
                opener = gzip.open if str(path).endswith(".gz") else open
                try:
                    with opener(path, "rt") as handle:
                        for _ in range(taken[position] * 4):
                            handle.readline()
                        while written < max_reads and taken[position] < limit:
                            record = [handle.readline() for _ in range(4)]
                            if not record[0] or not record[3]:
                                break
                            out.write("".join(record))
                            written += 1
                            taken[position] += 1
                except (OSError, EOFError):
                    continue
    return written


def _write_fastq_window(paths: list[Path], destination: Path, max_reads: int, skip: int) -> int:
    """The single-read form of _write_paired_fastq_window: from each file the last `quota` of its first skip+quota
    records."""
    written = 0
    if not paths:
        return 0
    quota = max(1, max_reads // len(paths))
    with destination.open("wb") as out:
        for path in paths:
            window: collections.deque = collections.deque(maxlen=quota)
            opener = gzip.open if str(path).endswith(".gz") else open
            try:
                with opener(path, "rb") as handle:
                    for _ in range(skip + quota):
                        record = [handle.readline() for _ in range(4)]
                        if not record[3]:
                            break
                        window.append(b"".join(record))
            except (OSError, EOFError):
                pass
            for record in window:
                out.write(record)
                written += 1
    return written


def tenx_strand_skip_reads(file_count: int) -> int:
    """Reads skipped at the head of each file by the strand probe and trial."""
    return max(TENX_STRAND_TRIAL_SKIP_READS // max(1, file_count), TENX_STRAND_TRIAL_MIN_SKIP_READS)


def receptor_gene_ids(index: str) -> set[str]:
    """Gene IDs whose GTF type is a T- or B-cell receptor segment (TR_*/IG_*), from STAR's geneInfo.tab."""
    genes = set()
    try:
        with (Path(index) / "geneInfo.tab").open() as handle:
            next(handle, None)
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 3 and fields[2].startswith(("TR_", "IG_")):
                    genes.add(fields[0])
    except OSError:
        pass
    return genes


def tcr_gene_ids(index: str) -> set[str]:
    """Gene IDs whose GTF type is a T-cell receptor segment (TR_*), from STAR's geneInfo.tab."""
    genes = set()
    try:
        with (Path(index) / "geneInfo.tab").open() as handle:
            next(handle, None)
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 3 and fields[2].startswith("TR_"):
                    genes.add(fields[0])
    except OSError:
        pass
    return genes


def star_log_mapped_fraction(log: Path) -> float | None:
    """Unique plus multi-mapped share of the input reads, from STAR's Log.final.out."""
    values = {}
    try:
        for line in log.read_text().splitlines():
            key, _, value = line.partition("|")
            key = key.strip()
            if key in {"Uniquely mapped reads %", "% of reads mapped to multiple loci"}:
                values[key] = float(value.strip().rstrip("%")) / 100
    except (OSError, ValueError):
        return None
    if len(values) != 2:
        return None
    return round(sum(values.values()), 4)


def tenx_strand_probe(
    fastq_paths: list[Path],
    args: argparse.Namespace,
    label: str = "",
    max_reads: int = TENX_STRAND_PROBE_MAX_READS,
    skip: int = 0,
) -> dict:
    """Measure the cDNA read orientation by mapping a small subset of reads with STAR GeneCounts.

    With skip, each file contributes reads after its first `skip` records (its tail when shorter), as the strand
    trial does; otherwise the first records.

    Column 3 of ReadsPerGene.out.tab counts reads in the gene's orientation, column 4 reads in the
    opposite orientation. The probe runs in a private temporary directory so that nothing in its
    command line or output points into the project's raw or mapper directories. It also reports the
    share of reads that map to the genome and the share of gene-assigned reads in T/B-cell receptor
    genes, which identify feature-barcode and V(D)J libraries.
    """
    index = str(getattr(args, "star_index", "") or "")
    result: dict[str, object] = {"method": "star_genecounts_subset", "max_reads": max_reads}
    if skip:
        result["skip_reads"] = skip
    if not index or not (Path(index) / "SA").is_file() or not (Path(index) / "geneInfo.tab").is_file():
        return {**result, "status": "unavailable", "reason": "no annotated STAR index for the strand probe"}
    paths = [Path(path) for path in fastq_paths if Path(path).is_file()]
    if not paths:
        return {**result, "status": "unavailable", "reason": "no cDNA FASTQ for the strand probe"}
    temporary = Path(tempfile.mkdtemp(prefix="uniscflow_strand_probe_"))
    try:
        subset = temporary / "cdna.fastq"
        reads = (_write_fastq_window(paths, subset, max_reads, skip) if skip
                 else _write_fastq_subset(paths, subset, max_reads))
        result["reads"] = reads
        if reads == 0:
            return {**result, "status": "unavailable", "reason": "the cDNA FASTQ held no complete records"}
        threads = max(1, min(int(getattr(args, "threads", 4) or 4), 8))
        command = [
            env_executable("STAR"),
            "--runThreadN", str(threads),
            "--genomeDir", index,
            "--readFilesIn", str(subset),
            "--quantMode", "GeneCounts",
            "--outSAMtype", "None",
            "--outFileNamePrefix", str(temporary) + "/",
        ]
        try:
            completed = subprocess.run(
                command,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
                timeout=TENX_STRAND_PROBE_TIMEOUT_SECONDS,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {**result, "status": "failed", "reason": f"STAR strand probe did not complete: {exc}"}
        counts = temporary / "ReadsPerGene.out.tab"
        if completed.returncode != 0 or not counts.is_file():
            tail = (completed.stderr or "").strip().splitlines()[-1:] if completed.stderr else []
            return {**result, "status": "failed", "reason": f"STAR strand probe exited {completed.returncode} {' '.join(tail)}".strip()}
        receptor_genes = receptor_gene_ids(index)
        tcr_genes = tcr_gene_ids(index)
        sense = antisense = receptor = tcr = 0
        with counts.open() as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4 or fields[0].startswith("N_"):
                    continue
                try:
                    gene_sense, gene_antisense = int(fields[2]), int(fields[3])
                except ValueError:
                    continue
                sense += gene_sense
                antisense += gene_antisense
                if fields[0] in receptor_genes:
                    receptor += gene_sense + gene_antisense
                if fields[0] in tcr_genes:
                    tcr += gene_sense + gene_antisense
        result["genome_mapped_fraction"] = star_log_mapped_fraction(temporary / "Log.final.out")
    finally:
        shutil.rmtree(temporary, ignore_errors=True)
    assigned = sense + antisense
    result.update({"sense_reads": sense, "antisense_reads": antisense, "receptor_reads": receptor, "tcr_reads": tcr})
    if assigned:
        result["receptor_share"] = round(receptor / assigned, 4)
        result["tcr_share"] = round(tcr / assigned, 4)
    if assigned < TENX_STRAND_PROBE_MIN_ASSIGNED_READS:
        return {**result, "status": "inconclusive",
                "reason": f"only {assigned} gene-assigned reads (< {TENX_STRAND_PROBE_MIN_ASSIGNED_READS})"}
    fraction = sense / assigned
    result["sense_fraction"] = round(fraction, 4)
    if fraction >= TENX_STRAND_PROBE_SENSE_MIN:
        return {**result, "status": "decided", "strand": "+"}
    if fraction <= TENX_STRAND_PROBE_SENSE_MAX_FOR_ANTISENSE:
        return {**result, "status": "decided", "strand": "-"}
    return {**result, "status": "inconclusive",
            "reason": f"sense fraction {fraction:.2f} lies between {TENX_STRAND_PROBE_SENSE_MAX_FOR_ANTISENSE} and {TENX_STRAND_PROBE_SENSE_MIN}"}


# A paired-end 10x BAM (Cell Ranger 2.x 5' PE count BAMs, Cell Ranger multi sample_alignments.bam) holds both mates of
# every read pair, each with the pair's CR/UR tags: READ1 (0x40, the sense 5' end) and READ2 (0x80, the cDNA read
# that the FASTQ route maps as R2). STARsolo's single-end SAM input counts every record, so with both mates one of
# them is always against --soloStrand and Gene unique is about halved (for example, 0.284 with both
# mates, 0.498 with READ2 only, same cells and median UMIs). Such BAMs are streamed without READ1 (-F 0x940 instead
# of -F 0x900); the layout is read from the first primary records of each BAM. Single-read BAMs keep -F 0x900.
BAM_PRIMARY_FLAG_FILTER = "0x900"
BAM_CDNA_MATE_FLAG_FILTER = "0x940"
BAM_MATE_LAYOUT_RECORDS = 10_000
# per-BAM layout by (resolved path, size, mtime_ns)
_BAM_MATE_LAYOUT_CACHE: dict[tuple[str, int, int], dict] = {}


def bam_mate_layout(bam: Path, records: int = BAM_MATE_LAYOUT_RECORDS) -> dict:
    """Mate flags of the first `records` primary records of a BAM.

    "paired": READ2 (0x80) records of paired reads (0x1) are present (with READ1, or READ1 kept elsewhere in the
    file, e.g. unmapped mates at the end of a coordinate-sorted BAM); "single": no record carries 0x1, 0x40 or 0x80;
    "unknown": nothing could be read, or mate flags without a READ2 record of a paired read. The result is kept for
    the run (also when samtools failed), so the mapping stream, the strand probe and trial and the barcode sampling
    use one decision.
    """
    try:
        info = bam.stat()
        key: tuple[str, int, int] | None = (str(bam.resolve()), int(info.st_size), int(info.st_mtime_ns))
    except OSError:
        key = None
    if key is not None and key in _BAM_MATE_LAYOUT_CACHE:
        return dict(_BAM_MATE_LAYOUT_CACHE[key])
    counts = {"records": 0, "paired": 0, "read1": 0, "read2": 0, "mate_flag_unpaired": 0}
    lengths: dict[str, list[int]] = {"read1": [], "read2": [], "unpaired": []}
    error = ""
    try:
        process = subprocess.Popen(
            [env_executable("samtools"), "view", "-F", BAM_PRIMARY_FLAG_FILTER, str(bam)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            errors="replace",
        )
        try:
            for line in process.stdout or []:
                fields = line.split("\t", 11)
                if len(fields) < 11:
                    continue
                try:
                    flag = int(fields[1])
                except ValueError:
                    continue
                counts["records"] += 1
                length = len(fields[9]) if fields[9] != "*" else 0
                if flag & 0x1:
                    counts["paired"] += 1
                    if flag & 0x40:
                        counts["read1"] += 1
                        lengths["read1"].append(length)
                    if flag & 0x80:
                        counts["read2"] += 1
                        lengths["read2"].append(length)
                else:
                    if flag & 0xC0:
                        counts["mate_flag_unpaired"] += 1
                    lengths["unpaired"].append(length)
                if counts["records"] >= records:
                    break
        finally:
            process.kill()
            if process.stdout is not None:
                process.stdout.close()
            process.wait()
    except OSError as exc:
        error = f"samtools view failed: {exc}"
    if not counts["records"]:
        layout, reason = "unknown", error or "no primary records could be read"
    elif counts["read2"]:
        layout, reason = "paired", (
            "READ1 and READ2 records of paired reads in the first primary records" if counts["read1"]
            else "READ2 records of paired reads (no READ1) in the first primary records"
        )
    elif not counts["paired"] and not counts["mate_flag_unpaired"]:
        layout, reason = "single", "no paired or mate-flagged record in the first primary records"
    else:
        layout, reason = "unknown", "mate flags without both mates of paired reads"
    result: dict[str, object] = {
        "bam": str(bam),
        "layout": layout,
        "reason": reason,
        "records_read": counts["records"],
        "paired_records": counts["paired"],
        "read1_records": counts["read1"],
        "read2_records": counts["read2"],
    }
    for name, values in lengths.items():
        if values:
            median = statistics_median(values)
            result[f"{name}_median_length"] = int(median) if float(median).is_integer() else median
    if key is not None:
        _BAM_MATE_LAYOUT_CACHE[key] = dict(result)
    return result


def bam_mate_selection(bams: list[Path]) -> dict:
    """The samtools flag filter for a sample's BAMs (one SAM stream): -F 0x940 (primary READ2 and unpaired records,
    i.e. the cDNA mate) when a BAM is paired and every BAM is paired or single; -F 0x900 otherwise."""
    per_bam = [bam_mate_layout(bam) for bam in bams]
    layouts = {str(entry.get("layout")) for entry in per_bam}
    selection: dict[str, object] = {"per_bam": per_bam}
    if "paired" in layouts and layouts <= {"paired", "single"}:
        selection.update({
            "status": "cdna_mate_only",
            "flag_filter": BAM_CDNA_MATE_FLAG_FILTER,
            "cdna_mate": "READ2 (0x80)",
            "reason": "paired-end BAM: STARsolo reads the cDNA mate (READ2, the R2 of the FASTQ route) and "
                      "unpaired records; READ1 is left out",
        })
    elif "paired" in layouts:
        selection.update({
            "status": "paired_with_unknown_layout",
            "flag_filter": BAM_PRIMARY_FLAG_FILTER,
            "reason": "a paired-end BAM is merged with a BAM whose mate layout could not be read; both mates are kept",
        })
    elif any(int(entry.get("paired_records") or 0) for entry in per_bam):
        selection.update({
            "status": "paired_without_read2",
            "flag_filter": BAM_PRIMARY_FLAG_FILTER,
            "reason": "the first primary records hold paired reads but no READ2 (cDNA) record; every primary record is kept",
        })
    elif layouts == {"single"}:
        selection.update({"status": "single_read", "flag_filter": BAM_PRIMARY_FLAG_FILTER})
    else:
        selection.update({
            "status": "layout_unread",
            "flag_filter": BAM_PRIMARY_FLAG_FILTER,
            "reason": "; ".join(sorted({str(entry.get("reason")) for entry in per_bam if entry.get("layout") != "single"})),
        })
    return selection


def bam_flag_filter(bams: list[Path]) -> str:
    return str(bam_mate_selection(bams).get("flag_filter") or BAM_PRIMARY_FLAG_FILTER)


def report_bam_mate_selection(sample: str, selection: dict, mapper_dir: Path | None = None) -> list[str]:
    """Log the mate selection of a paired-end BAM sample (nothing for single-read BAMs) and record it in
    bam_mate_selection.json; returns the warnings."""
    status = selection.get("status")
    warnings_: list[str] = []
    if status == "cdna_mate_only":
        paired = [entry for entry in selection.get("per_bam") or [] if entry.get("layout") == "paired"]
        detail = "; ".join(
            f"{Path(str(entry.get('bam'))).name}: READ1 {entry.get('read1_records')} "
            f"(median {entry.get('read1_median_length')} nt), READ2 {entry.get('read2_records')} "
            f"(median {entry.get('read2_median_length')} nt) of {entry.get('records_read')} records"
            for entry in paired
        )
        print(
            f"[INFO] {sample}: the tagged BAM holds both mates of paired reads ({detail}); STARsolo reads only the "
            f"cDNA mate READ2 (samtools view -F {BAM_CDNA_MATE_FLAG_FILTER})",
            file=sys.stderr,
        )
    elif status in {"paired_with_unknown_layout", "paired_without_read2"}:
        warnings_.append(f"bam_mate_layout_unknown: {sample}: {selection.get('reason')}")
        print(f"[WARNING] {warnings_[-1]}", file=sys.stderr)
    if mapper_dir is not None:
        try:
            write_json(mapper_dir / "bam_mate_selection.json", {"sample": sample, **selection})
        except OSError:
            pass
    return warnings_


def bam_spread_records(bam: Path, keep: int, window: int = TENX_STRAND_TRIAL_BAM_WINDOW,
                       flag_filter: str = BAM_PRIMARY_FLAG_FILTER) -> tuple[list[str], list[str]]:
    """Header lines and up to `keep` primary SAM records spread evenly over the first `window` records of a BAM: a
    coordinate-sorted BAM holds one genomic region at any point, so its first records are one locus. `flag_filter`
    is the -F of the mapping stream (bam_flag_filter: without READ1 for a paired-end BAM)."""
    kept: list[str] = []
    header: list[str] = []
    stride = 1
    process = subprocess.Popen(
        [env_executable("samtools"), "view", "-h", "-F", flag_filter, str(bam)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    try:
        records = 0
        for line in process.stdout or []:
            if line.startswith("@"):
                header.append(line)
                continue
            if records % stride == 0:
                kept.append(line)
                if len(kept) > keep:
                    kept = kept[::2]
                    stride *= 2
            records += 1
            if records >= window:
                break
    finally:
        process.kill()
        process.wait()
    return header, kept


def bam_strand_probe(bams: list[Path], args: argparse.Namespace, sample: str = "") -> dict:
    """Measure the cDNA orientation of a raw-tagged BAM (no chemistry definition is available there).

    `samtools fastq` returns each primary record in its sequenced orientation (reverse-strand
    alignments are reverse-complemented back), which is also what STARsolo reads from the SAM stream.
    """
    index = str(getattr(args, "star_index", "") or "")
    if not index or not (Path(index) / "SA").is_file() or not (Path(index) / "geneInfo.tab").is_file():
        return {"method": "star_genecounts_subset", "source": "bam", "status": "unavailable",
                "reason": "no annotated STAR index for the strand probe"}
    if not bams:
        return {"method": "star_genecounts_subset", "source": "bam", "status": "unavailable", "reason": "no BAM"}
    temporary = Path(tempfile.mkdtemp(prefix="uniscflow_strand_probe_bam_"))
    try:
        sam = temporary / "bam_reads.sam"
        subset = temporary / "bam_reads.fastq"
        flag_filter = bam_flag_filter(bams)
        try:
            header, records = bam_spread_records(bams[0], TENX_STRAND_PROBE_MAX_READS, flag_filter=flag_filter)
            if not records:
                return {"method": "star_genecounts_subset", "source": "bam", "status": "unavailable",
                        "reason": "no primary records could be read from the BAM"}
            sam.write_text("".join(header) + "".join(records))
            with subset.open("w") as out:
                completed = subprocess.run([env_executable("samtools"), "fastq", "-F", "0x900", str(sam)],
                                           stdout=out, stderr=subprocess.DEVNULL, check=False)
            if completed.returncode != 0:
                return {"method": "star_genecounts_subset", "source": "bam", "status": "failed",
                        "reason": f"samtools fastq exited {completed.returncode}"}
        except OSError as exc:
            return {"method": "star_genecounts_subset", "source": "bam", "status": "failed",
                    "reason": f"samtools failed: {exc}"}
        result = tenx_strand_probe([subset], args, sample)
        if flag_filter != BAM_PRIMARY_FLAG_FILTER:
            result = {**result, "samtools_flag_filter": flag_filter}
    finally:
        shutil.rmtree(temporary, ignore_errors=True)
    return {**result, "source": "bam", "bam": str(bams[0])}


def _write_paired_fastq_window(
    pairs: list[tuple[Path, Path]],
    cdna_out: Path,
    barcode_out: Path,
    max_reads: int,
    skip: int,
) -> int:
    """Copy a window of synchronized cDNA/barcode records from inside each file pair (an equal share per pair).

    Each pair contributes the last `quota` records of its first `skip + quota` records: reads after the head of a long
    file, the tail of a file shorter than that.
    """
    written = 0
    if not pairs:
        return 0
    quota = max(1, max_reads // len(pairs))
    with cdna_out.open("wb") as cdna_handle, barcode_out.open("wb") as barcode_handle:
        for cdna_path, barcode_path in pairs:
            window: collections.deque = collections.deque(maxlen=quota)
            cdna_opener = gzip.open if str(cdna_path).endswith(".gz") else open
            barcode_opener = gzip.open if str(barcode_path).endswith(".gz") else open
            try:
                with cdna_opener(cdna_path, "rb") as cdna, barcode_opener(barcode_path, "rb") as barcode:
                    for _ in range(skip + quota):
                        cdna_record = [cdna.readline() for _ in range(4)]
                        barcode_record = [barcode.readline() for _ in range(4)]
                        if not cdna_record[3] or not barcode_record[3]:
                            break
                        window.append((b"".join(cdna_record), b"".join(barcode_record)))
            except (OSError, EOFError):
                pass
            for cdna_record, barcode_record in window:
                cdna_handle.write(cdna_record)
                barcode_handle.write(barcode_record)
                written += 1
    return written


def starsolo_unique_gene_fraction(summary: Path, feature: str = "Gene") -> float | None:
    """'Reads Mapped to <feature>: Unique <feature>' of a STARsolo Summary.csv (a fraction of all input reads)."""
    try:
        for line in summary.read_text().splitlines():
            key, _, value = line.partition(",")
            if key.strip() == f"Reads Mapped to {feature}: Unique {feature}":
                return float(value.strip())
    except (OSError, ValueError):
        return None
    return None


def starsolo_strand_trial(input_args: list[str], solo_args: list[str], args: argparse.Namespace, temporary: Path) -> dict:
    """Count the same reads with STARsolo Forward and Reverse and keep the orientation that puts clearly more reads
    on genes (TENX_STRAND_TRIAL_MIN_RATIO / _MIN_DIFFERENCE, or the low-yield pair). The fractions are of all input
    reads that map uniquely to the genome and to one gene."""
    index = str(getattr(args, "star_index", "") or "")
    threads = max(1, min(int(getattr(args, "threads", 4) or 4), 8))
    result: dict[str, object] = {}
    for strand in ("Forward", "Reverse"):
        prefix = temporary / strand
        prefix.mkdir(parents=True, exist_ok=True)
        command = [
            env_executable("STAR"),
            "--runThreadN", str(threads),
            "--genomeDir", index,
            *input_args,
            *solo_args,
            "--soloStrand", strand,
            "--soloFeatures", "Gene",
            # only reads placed uniquely on the genome: repeat or low-complexity reads that multi-map inside one gene
            # count as gene-unique in STARsolo's summary (a stub tail with 0.01 % genome-unique reads scored 64 %)
            "--outFilterMultimapNmax", "1",
            "--outSAMtype", "None",
            "--outFileNamePrefix", str(prefix) + "/",
        ]
        try:
            completed = subprocess.run(
                command,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
                timeout=TENX_STRAND_PROBE_TIMEOUT_SECONDS,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {**result, "status": "failed", "reason": f"STARsolo {strand} trial did not complete: {exc}"}
        fraction = starsolo_unique_gene_fraction(prefix / "Solo.out" / "Gene" / "Summary.csv")
        if completed.returncode != 0 or fraction is None:
            tail = (completed.stderr or "").strip().splitlines()[-1:] if completed.stderr else []
            return {**result, "status": "failed",
                    "reason": f"STARsolo {strand} trial exited {completed.returncode} {' '.join(tail)}".strip()}
        result[f"{strand.lower()}_gene_unique"] = round(fraction, 4)
    forward = float(result["forward_gene_unique"])
    reverse = float(result["reverse_gene_unique"])
    high, low = max(forward, reverse), min(forward, reverse)
    if ((high - low >= TENX_STRAND_TRIAL_MIN_DIFFERENCE and high >= TENX_STRAND_TRIAL_MIN_RATIO * low)
            or (high - low >= TENX_STRAND_TRIAL_LOW_YIELD_MIN_DIFFERENCE
                and high >= TENX_STRAND_TRIAL_LOW_YIELD_MIN_RATIO * low)):
        return {**result, "status": "decided", "strand": "+" if forward > reverse else "-"}
    return {
        **result,
        "status": "inconclusive",
        "reason": (
            f"Forward {forward:.1%} and Reverse {reverse:.1%} of the reads are uniquely gene-assigned; a decision needs "
            f">= {TENX_STRAND_TRIAL_MIN_RATIO:g}-fold and >= {TENX_STRAND_TRIAL_MIN_DIFFERENCE:.0%} points, or "
            f">= {TENX_STRAND_TRIAL_LOW_YIELD_MIN_RATIO:g}-fold and >= {TENX_STRAND_TRIAL_LOW_YIELD_MIN_DIFFERENCE:.0%} points"
        ),
    }


def tenx_strand_trial(sample: str, selected: dict, cdna_paths: list[Path], args: argparse.Namespace) -> dict:
    """STARsolo Forward/Reverse trial of a 10x FASTQ sample whose strand probe was inconclusive.

    The barcode geometry and the whitelist are those the mapping would use (sample_profile_from_10x_selection); reads
    whose barcodes miss the whitelist are not counted, as in the matrix.
    """
    result: dict[str, object] = {
        "method": "starsolo_forward_reverse_subset",
        "max_reads": TENX_STRAND_TRIAL_READS,
        "skip_reads": TENX_STRAND_TRIAL_SKIP_READS,
    }
    index = str(getattr(args, "star_index", "") or "")
    if not index or not (Path(index) / "SA").is_file() or not (Path(index) / "geneInfo.tab").is_file():
        return {**result, "status": "unavailable", "reason": "no annotated STAR index for the strand trial"}
    pairs = []
    for cdna in cdna_paths:
        cdna = Path(cdna)
        barcode = cdna.with_name(cdna.name.replace("_R2_001.", "_R1_001."))
        if barcode == cdna or not cdna.is_file() or not barcode.is_file():
            return {**result, "status": "unavailable", "reason": f"no barcode FASTQ next to {cdna.name}"}
        pairs.append((cdna, barcode))
    if not pairs:
        return {**result, "status": "unavailable", "reason": "no cDNA FASTQ for the strand trial"}
    temporary = Path(tempfile.mkdtemp(prefix="uniscflow_strand_trial_"))
    try:
        try:
            profile = sample_profile_from_10x_selection({}, selected, args, temporary)
        except (OSError, RuntimeError, KeyError, ValueError) as exc:
            return {**result, "status": "unavailable", "reason": f"barcode geometry for the strand trial: {exc}"}
        cdna_subset = temporary / "cdna.fastq"
        barcode_subset = temporary / "barcode.fastq"
        # the head skipped in every file; at least TENX_STRAND_TRIAL_MIN_SKIP_READS per file when there are many
        skip = tenx_strand_skip_reads(len(pairs))
        result["skip_reads"] = skip
        reads = _write_paired_fastq_window(pairs, cdna_subset, barcode_subset, TENX_STRAND_TRIAL_READS, skip)
        result["reads"] = reads
        if reads == 0:
            return {**result, "status": "unavailable", "reason": "the FASTQs held no complete record pairs"}
        cb_start = int(profile["cell_barcode_start"])
        cb_len = int(profile["cell_barcode_length"])
        whitelist = str(profile.get("starsolo_whitelist") or "None")
        solo_args = [
            "--soloType", "CB_UMI_Simple",
            "--soloCBstart", str(cb_start),
            "--soloCBlen", str(cb_len),
            "--soloUMIstart", str(profile["umi_start"]),
            "--soloUMIlen", str(profile["umi_length"]),
            "--soloCBwhitelist", whitelist,
            "--soloBarcodeReadLength", "0",
        ]
        # as starsolo_script decides it for the mapping (the barcode FASTQs, not the subset)
        if whitelist != "None" and barcode_read_n_fraction(
            [barcode for _cdna, barcode in pairs], offset=cb_start - 1, length=cb_len,
        ) >= BARCODE_N_BASE_RESCUE_MIN_FRACTION:
            solo_args += ["--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts"]
        result["whitelist"] = Path(whitelist).name
        return {**result, **starsolo_strand_trial(
            ["--readFilesIn", str(cdna_subset), str(barcode_subset)], solo_args, args, temporary,
        )}
    finally:
        shutil.rmtree(temporary, ignore_errors=True)


def bam_strand_trial(
    bams: list[Path],
    args: argparse.Namespace,
    quality_tags: str,
    cb_len: int,
    umi_len: int,
    whitelist_arg: str,
    nbase_matching: bool,
) -> dict:
    """STARsolo Forward/Reverse trial of a tagged BAM whose strand probe was inconclusive, with the STARsolo input the
    mapping uses (raw CR/UR tags, the selected whitelist) on records spread over the first part of the BAM."""
    result: dict[str, object] = {
        "method": "starsolo_forward_reverse_subset",
        "source": "bam",
        "max_reads": TENX_STRAND_TRIAL_READS,
        "window_records": TENX_STRAND_TRIAL_BAM_WINDOW,
    }
    index = str(getattr(args, "star_index", "") or "")
    if not index or not (Path(index) / "SA").is_file() or not (Path(index) / "geneInfo.tab").is_file():
        return {**result, "status": "unavailable", "reason": "no annotated STAR index for the strand trial"}
    if not bams:
        return {**result, "status": "unavailable", "reason": "no BAM"}
    temporary = Path(tempfile.mkdtemp(prefix="uniscflow_strand_trial_bam_"))
    try:
        subset = temporary / "bam_reads.sam"
        flag_filter = bam_flag_filter(bams)
        if flag_filter != BAM_PRIMARY_FLAG_FILTER:
            result["samtools_flag_filter"] = flag_filter
        try:
            header, kept = bam_spread_records(bams[0], TENX_STRAND_TRIAL_READS, flag_filter=flag_filter)
        except OSError as exc:
            return {**result, "status": "failed", "reason": f"samtools view failed: {exc}"}
        result["reads"] = len(kept)
        if not kept:
            return {**result, "status": "unavailable", "reason": "no primary records could be read from the BAM"}
        subset.write_text("".join(header) + "".join(kept))
        solo_args = [
            "--readFilesType", "SAM", "SE",
            "--soloType", "CB_UMI_Simple",
            "--soloInputSAMattrBarcodeSeq", "CR", "UR",
            "--soloInputSAMattrBarcodeQual", *str(quality_tags).split(),
        ]
        if cb_len:
            solo_args += ["--soloCBlen", str(cb_len), "--soloUMIstart", str(cb_len + 1), "--soloUMIlen", str(umi_len)]
        solo_args += ["--soloCBwhitelist", str(whitelist_arg or "None"), "--soloBarcodeReadLength", "0"]
        if nbase_matching:
            solo_args += ["--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts"]
        solo_args += ["--readFilesSAMattrKeep", "None"]
        return {**result, **starsolo_strand_trial(["--readFilesIn", str(subset)], solo_args, args, temporary),
                "bam": str(bams[0])}
    finally:
        shutil.rmtree(temporary, ignore_errors=True)


# A BAM whose first records lack CR tags is not read to its end: at most this many records per wanted record.
BAM_WHITELIST_PROBE_MAX_SCAN_FACTOR = 10
BAM_WHITELIST_PROBE_REPORTED_CANDIDATES = 5
# STARsolo's --soloCBlen when the BAM manifest recorded no raw CR/UR lengths (the command then omits it).
STARSOLO_DEFAULT_CB_LEN = 16
# A sample whose records come from fewer barcodes than this (the head of a CB-sorted BAM) scores those
# few barcodes only; the decision is kept and a warning recorded.
BAM_WHITELIST_PROBE_MIN_DISTINCT_BARCODES = 50
# (size, mtime_ns) of each Cell Ranger list when the BAM selection first scored it from _WHITELIST_CACHE;
# the list is frozen only while it still has that stat (FASTQ binds scored and frozen content by digest).
_BAM_WHITELIST_SCORED_STAT: dict[Path, tuple[int, int]] = {}
# normalized digest of a Cell Ranger list by (path, size, mtime_ns): computed for the selected list only.
_BAM_WHITELIST_DIGEST_CACHE: dict[tuple[str, int, int], str] = {}
# frozen STARsolo list by (source path, size, mtime_ns, output root) -> (frozen path, its size, its mtime_ns)
_BAM_FROZEN_WHITELIST_CACHE: dict[tuple[str, int, int, str], tuple[str, int, int]] = {}
# lists already in use (frozen STARsolo lists) loaded for the mixed-route check
_BAM_CHECK_WHITELIST_CACHE: dict[Path, set[str]] = {}


def file_stat_key(path: Path) -> tuple[int, int]:
    info = path.stat()
    return int(info.st_size), int(info.st_mtime_ns)


def bam_record_quotas(file_count: int, max_files: int, max_records: int) -> list[int]:
    """Records of each BAM in the pooled score: the per-file split of read_infer.sample_fastq_records."""
    if file_count <= 0 or max_records <= 0:
        return [0] * max(0, file_count)
    detailed_count = max(1, min(max_files, file_count))
    remaining = max(0, max_records - file_count)
    extra_per_file, extra_remainder = divmod(remaining, detailed_count)
    quotas = []
    for index in range(file_count):
        quota = 1
        if index < detailed_count:
            quota += extra_per_file + (1 if index < extra_remainder else 0)
        quotas.append(quota)
    return quotas


def sample_bam_raw_barcode_records(
    bams: list[Path],
    quality_tags: str,
    records_per_bam: int,
) -> tuple[dict[str, list[dict]], dict]:
    """The first primary records of every tagged BAM: raw CR/UR barcode/UMI, their quality tags and the read.

    Each BAM is sampled on its own (`samtools view -F 0x900`, or -F 0x940 for the cDNA mate of a paired-end BAM: the
    stream STARsolo reads), up to records_per_bam records carrying CR, as each FASTQ file is sampled for the
    per-file checks.
    Returns {bam: records} in sorted BAM order and the sampling counts.
    """
    cb_quality_tag, umi_quality_tag = (str(quality_tags or "").split() + ["", ""])[:2]
    samtools = env_executable("samtools")
    quota = max(1, int(records_per_bam))
    by_bam: dict[str, list[dict]] = {}
    per_bam: list[dict] = []
    missing = 0
    flag_filter = bam_flag_filter(bams)
    for bam in sorted(bams):
        records: list[dict] = []
        scanned = 0
        process = subprocess.Popen(
            [samtools, "view", "-F", flag_filter, str(bam)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            errors="replace",
        )
        try:
            for line in process.stdout or []:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 11:
                    continue
                scanned += 1
                tags: dict[str, str] = {}
                for field in fields[11:]:
                    if len(field) >= 5 and field[2:5] == ":Z:":
                        tags.setdefault(field[:2], field[5:])
                # Upper-cased as FASTQ reads are for scoring; STARsolo reads CR as written (Cell Ranger
                # writes upper case).
                barcode = tags.get("CR", "").upper()
                if barcode:
                    records.append({
                        "bam": str(bam),
                        "barcode": barcode,
                        "barcode_quality": tags.get(cb_quality_tag) if cb_quality_tag else None,
                        "umi": tags.get("UR", "").upper(),
                        "umi_quality": tags.get(umi_quality_tag) if umi_quality_tag else None,
                        "sequence": fields[9].upper() if fields[9] != "*" else "",
                        "quality": fields[10] if fields[10] != "*" else None,
                    })
                else:
                    missing += 1
                if len(records) >= quota or scanned >= quota * BAM_WHITELIST_PROBE_MAX_SCAN_FACTOR:
                    break
        finally:
            process.kill()
            if process.stdout is not None:
                process.stdout.close()
            process.wait()
        by_bam[str(bam)] = records
        per_bam.append({"bam": str(bam), "records_requested": quota, "records_with_raw_barcode": len(records),
                        "records_scanned": scanned})
    return by_bam, {"records_without_raw_barcode": missing, "per_bam": per_bam}


def pooled_bam_records(by_bam: dict[str, list[dict]], max_files: int, max_records: int) -> list[dict]:
    """The pooled sample of the sample-level score: the FASTQ per-file split taken from each BAM's sample."""
    quotas = bam_record_quotas(len(by_bam), max_files, max_records)
    pooled: list[dict] = []
    for records, quota in zip(by_bam.values(), quotas):
        pooled.extend(records[:quota])
    return pooled


def bam_barcode_streams(records: list[dict], file_count: int) -> tuple[dict, dict, dict]:
    """Pseudo read streams for read_infer.evaluate_chemistry built from tagged BAM records.

    "1" is the barcode read as Cell Ranger sequenced it (CR then UR, with their quality tags), "2" the
    cDNA read (SEQ/QUAL) and "3" the UMI alone, so 3'/5' kits (barcode and UMI in R1) and 3' v1 (barcode
    in I1, UMI in R2) resolve their read roles exactly as they would on FASTQs.
    """
    barcode_reads, barcode_qualities = [], []
    cdna_reads, cdna_qualities = [], []
    umi_reads, umi_qualities = [], []
    for record in records:
        barcode, umi = record["barcode"], record["umi"]
        barcode_quality, umi_quality = record.get("barcode_quality"), record.get("umi_quality")
        umi_quality = umi_quality if umi_quality is not None and len(umi_quality) == len(umi) else None
        if barcode_quality is not None and len(barcode_quality) == len(barcode):
            joined_quality = barcode_quality + (umi_quality or "")
        else:
            joined_quality = None
        barcode_reads.append(barcode + umi)
        barcode_qualities.append(joined_quality)
        cdna_reads.append(record["sequence"])
        cdna_qualities.append(record.get("quality"))
        umi_reads.append(umi)
        umi_qualities.append(umi_quality)
    sequences = {"1": barcode_reads, "2": cdna_reads, "3": umi_reads}
    qualities = {"1": barcode_qualities, "2": cdna_qualities, "3": umi_qualities}
    stats = {}
    for suffix, values in sequences.items():
        lengths = [len(value) for value in values] or [0]
        stats[suffix] = {
            "files": file_count,
            "records_sampled": len(values),
            "median": statistics_median(lengths),
            "min": min(lengths),
            "max": max(lengths),
        }
    return stats, sequences, qualities


def bam_whitelist_candidates(
    chemistry_data: dict,
    allowed: set[str] | None,
    cell_barcode_length: int,
    stats: dict,
    sequences: dict,
    qualities: dict,
    barcodes_dir: Path,
) -> list[dict]:
    """Score the GEX chemistries whose single gel-bead barcode has the BAM's CR length (read_infer rule).

    Whitelists are loaded once per process (_WHITELIST_CACHE, as for FASTQs); their digests are computed
    only for the list that is selected (bam_whitelist_digest).
    """
    candidates = []
    for name, chem, feature_capture in tenx_chemistry_candidate_definitions(chemistry_data, allowed):
        if feature_capture:
            # Never a GEX candidate, as in the FASTQ selection. A Cell Ranger BAM holds the GEX reads of
            # its library: a Capture Sequence (translated-whitelist) feature library has no BAM to rescue.
            continue
        primary = [
            barcode for barcode in chem.get("barcode") or []
            if isinstance(barcode, dict) and str(barcode.get("kind") or "") != "overhang"
        ]
        if (
            len(primary) != 1
            or not (primary[0].get("whitelist") or {}).get("name")
            or int(primary[0].get("offset") or 0) != 0
            or int(primary[0].get("length") or 0) != int(cell_barcode_length)
        ):
            # CR holds the gel-bead barcode only; probe/spot barcodes and other lengths are not in it
            continue
        candidate = read_infer.evaluate_chemistry(
            name,
            chem,
            stats=stats,
            sequences_by_suffix=sequences,
            barcodes_dir=barcodes_dir,
            whitelist_cache=_WHITELIST_CACHE,
            qualities_by_suffix=qualities,
            protected_index_suffixes=set(),
        )
        if not candidate:
            continue
        for barcode_test in candidate.get("barcode_tests") or []:
            path = Path(str(barcode_test.get("whitelist_path") or ""))
            if path in _WHITELIST_CACHE and path not in _BAM_WHITELIST_SCORED_STAT:
                _BAM_WHITELIST_SCORED_STAT[path] = file_stat_key(path)
        candidate = dict(candidate)
        candidate["chemistry_def"] = chem
        candidates.append(candidate)
    return candidates


def bam_whitelist_digest(path: Path) -> str:
    """read_infer's normalized digest of a whitelist, computed once per (path, size, mtime_ns)."""
    key = (str(path.resolve()), *file_stat_key(path))
    if key not in _BAM_WHITELIST_DIGEST_CACHE:
        _BAM_WHITELIST_DIGEST_CACHE[key] = str(read_infer.inspect_barcode_whitelist(path)["normalized_sha256"])
    return _BAM_WHITELIST_DIGEST_CACHE[key]


def bam_frozen_whitelist(path: Path, out_root: Path) -> tuple[str, str]:
    """prepare_starsolo_whitelist (the FASTQ freezing step) for a scored list; (frozen path, digest).

    The list must still have the stat it had when it was scored. A frozen list made earlier in this run is
    reused while it exists with the stat it had when frozen (no re-read).
    """
    scored = _BAM_WHITELIST_SCORED_STAT.get(path)
    current = file_stat_key(path)
    if scored is not None and scored != current:
        raise RuntimeError(f"whitelist changed after it was scored: {path}")
    key = (str(path.resolve()), *current, str(out_root))
    cached = _BAM_FROZEN_WHITELIST_CACHE.get(key)
    digest = bam_whitelist_digest(path)
    if cached is not None:
        frozen_path, size, mtime_ns = cached
        frozen = Path(frozen_path)
        if frozen.is_file() and file_stat_key(frozen) == (size, mtime_ns):
            return frozen_path, digest
    frozen_path = str(prepare_starsolo_whitelist(str(path), out_root, expected_normalized_sha256=digest))
    _BAM_FROZEN_WHITELIST_CACHE[key] = (frozen_path, *file_stat_key(Path(frozen_path)))
    return frozen_path, digest


def candidate_whitelist(candidate: dict, barcodes_dir: Path) -> tuple[Path, set[str]]:
    """The whitelist file and barcode set a scored candidate was matched against."""
    barcode = primary_barcode_test(candidate)
    if barcode is None:
        raise RuntimeError(f"chemistry {candidate.get('chemistry')} reported no primary barcode test")
    path = Path(str(barcode.get("whitelist_path") or ""))
    if path not in _WHITELIST_CACHE:
        path, _whitelist, _rejected = read_infer.resolve_valid_whitelist(
            barcodes_dir, str(barcode.get("whitelist") or ""), _WHITELIST_CACHE,
        )
    return path, _WHITELIST_CACHE[path]


def candidate_required_cb_umi_end(candidate: dict) -> int:
    """End of barcode+UMI in the barcode read, as selected_chemistry_per_file_checks computes it."""
    barcode = primary_barcode_test(candidate) or {}
    required_end = int(barcode.get("offset") or 0) + int(barcode.get("length") or 0)
    for umi in (candidate.get("chemistry_def") or {}).get("umi", []) or []:
        if umi.get("read_type") == barcode.get("read_type") and umi.get("length") is not None:
            required_end = max(required_end, int(umi.get("offset") or 0) + int(umi["length"]))
    return required_end


def bam_per_bam_checks(
    by_bam: dict[str, list[dict]],
    whitelist: set[str],
    length: int,
    threshold: float,
    required_end: int | None = None,
) -> list[dict]:
    """The FASTQ per-file checks on each BAM's own sample (CR then UR as the barcode read).

    passed: at least BARCODE_READ_MIN_USABLE_FRACTION of the records reach the CB+UMI end; a match rate
    below the threshold is a low_whitelist_match warning only, as for each FASTQ file.
    """
    checks = []
    for bam, records in by_bam.items():
        _stats, sequences, qualities = bam_barcode_streams(records, 1)
        match = read_infer.barcode_prefix_match_stats(
            sequences["1"], whitelist, offset=0, length=int(length), qualities=qualities["1"],
        )
        rate = float(match["match_rate"])
        end = int(required_end or length)
        lengths = [len(sequence) for sequence in sequences["1"]]
        usable = sum(1 for value in lengths if value >= end)
        usable_fraction = usable / len(lengths) if lengths else 0.0
        name = Path(bam).name
        warnings = []
        if rate < threshold:
            warnings.append(f"low_whitelist_match: {name} matched {rate:.1%}; expected >= {threshold:.1%}")
        if BARCODE_READ_MIN_USABLE_FRACTION <= usable_fraction < BARCODE_READ_WARNING_FRACTION:
            warnings.append(
                f"short_barcode_read: {name} has {usable_fraction:.1%} records whose CR+UR reach "
                f"the required CB+UMI end {end}"
            )
        checks.append({
            "bam": bam,
            "records_sampled": len(records),
            "barcode_match_rate": round(rate, 6),
            "exact_matches": int(match["exact_matches"]),
            "n_rescued_matches": int(match["n_rescued_matches"]),
            "low_quality_rescued_matches": int(match["low_quality_rescued_matches"]),
            "required_cb_umi_end": end,
            "usable_barcode_fraction": round(usable_fraction, 6),
            "warnings": warnings,
            "passed": bool(lengths) and usable_fraction >= BARCODE_READ_MIN_USABLE_FRACTION,
        })
    return checks


def per_bam_failure_text(checks: list[dict]) -> str:
    return "; ".join(
        f"{Path(check['bam']).name}: {float(check['usable_barcode_fraction']):.1%} of "
        f"{check['records_sampled']} records reach CB+UMI end {check['required_cb_umi_end']}"
        for check in checks
        if not check["passed"]
    ) + f" (required >= {BARCODE_READ_MIN_USABLE_FRACTION:.0%})"


def bam_candidate_summary(candidate: dict) -> dict:
    barcode = primary_barcode_test(candidate) or {}
    return {
        "chemistry": str(candidate.get("chemistry") or ""),
        "whitelist": str(barcode.get("whitelist") or ""),
        "score": round(float(candidate.get("score") or 0.0), 6),
        "min_match_rate": round(float(candidate.get("min_match_rate") or 0.0), 6),
    }


def select_bam_10x_chemistry(
    bams: list[Path],
    args: argparse.Namespace,
    sample: str,
    quality_tags: str,
    cell_barcode_length: int,
    threshold: float,
) -> dict:
    """The sample-level 10x selection of evaluate_sample_10x_chemistry applied to raw CR barcodes of BAMs.

    Same candidate definitions, same scoring of the pooled sample (read_infer.evaluate_chemistry: exact,
    one-N and low-quality one-mismatch rescue), same ordering by (score, min_match_rate), the same
    non-blocking metadata tie-break and the same retry schedule. Each candidate at or above the threshold
    faces the FASTQ per-file checks on every BAM: a BAM whose CR+UR do not reach the CB+UMI end sends the
    selection to the next candidate; a BAM matching below the threshold only adds low_whitelist_match.
    """
    chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
    allowed = set(getattr(args, "cellranger_chemistry", None) or []) or None
    barcodes_dir = Path(args.cellranger_barcodes_dir)
    metadata_hint = sample_10x_metadata_hint(args, sample) if getattr(args, "platform_inference_json", None) else None
    max_files = int(getattr(args, "infer_max_files", 3) or 3)
    outcome: dict = {"selected": None, "best": None, "per_bam_failure": None, "metadata_tiebreak": {},
                     "candidates": [], "sharing": [], "records": [], "by_bam": {}, "sampling": {},
                     "cell_barcode_length": int(cell_barcode_length or 0)}
    for max_records in sample_level_10x_retry_records(args):
        by_bam, sampling = sample_bam_raw_barcode_records(bams, quality_tags, max_records)
        records = pooled_bam_records(by_bam, max_files, max_records)
        outcome.update(records=records, by_bam=by_bam, sampling={**sampling, "records_requested": max_records},
                       per_bam_failure=None)
        if not records:
            # the head of the BAMs carried no CR tag; a larger window may reach tagged records
            continue
        measured = int(cell_barcode_length or 0) or collections.Counter(
            len(record["barcode"]) for record in records
        ).most_common(1)[0][0]
        outcome["cell_barcode_length"] = measured
        stats, sequences, qualities = bam_barcode_streams(records, len(bams))
        candidates = bam_whitelist_candidates(
            chemistry_data, allowed, measured, stats, sequences, qualities, barcodes_dir,
        )
        if not candidates:
            continue
        candidates.sort(key=lambda item: (item["score"], item["min_match_rate"]), reverse=True)
        preferred, metadata_tiebreak = read_infer.select_metadata_preferred_chemistry(
            candidates, chemistry_data, threshold, metadata_hint,
        )
        candidates = [preferred] + [candidate for candidate in candidates if candidate is not preferred]
        outcome["candidates"] = [
            bam_candidate_summary(item) for item in candidates[:BAM_WHITELIST_PROBE_REPORTED_CANDIDATES]
        ]
        outcome["metadata_tiebreak"] = metadata_tiebreak
        best = outcome["best"]
        if best is None or (preferred["score"], preferred["min_match_rate"]) > (best["score"], best["min_match_rate"]):
            outcome["best"] = preferred
        failed = None
        for candidate in candidates:
            if float(candidate["score"]) < threshold:
                break
            _path, whitelist = candidate_whitelist(candidate, barcodes_dir)
            checks = bam_per_bam_checks(
                by_bam, whitelist, measured, threshold, candidate_required_cb_umi_end(candidate),
            )
            candidate["per_bam_checks"] = checks
            if all(check["passed"] for check in checks):
                summary = bam_candidate_summary(candidate)
                outcome["sharing"] = [
                    str(item.get("chemistry") or "")
                    for item in candidates
                    if item is not candidate
                    and bam_candidate_summary(item)["whitelist"] == summary["whitelist"]
                    and abs(float(item["score"]) - float(candidate["score"])) < 1e-12
                ]
                outcome["selected"] = candidate
                outcome["best"] = candidate
                return outcome
            failed = failed or candidate
        outcome["per_bam_failure"] = failed
    return outcome


def bam_barcode_composition(by_bam: dict[str, list[dict]], length: int) -> dict:
    """N-base fraction (as barcode_read_n_fraction for FASTQs) and distinct barcodes of the sampled CRs."""
    segments = [
        record["barcode"][:length]
        for records in by_bam.values()
        for record in records
        if length and len(record["barcode"]) >= length
    ]
    with_n = sum(1 for segment in segments if "N" in segment)
    return {
        "barcode_n_fraction": round(with_n / len(segments), 6) if segments else 0.0,
        "distinct_barcodes": len(set(segments)),
        "barcodes_sampled": len(segments),
    }


def bam_whitelist_probe(
    bams: list[Path],
    args: argparse.Namespace,
    sample: str,
    quality_tags: str,
    cell_barcode_length: int,
    out_root: Path | None,
) -> dict:
    """Choose the STARsolo whitelist of a tagged BAM by the FASTQ rule: Cell Ranger chemistry barcode score.

    The raw CR barcodes of the first records are scored against the Cell Ranger whitelists of the measured
    barcode length; a list that reaches --min-barcode-match-rate in the pooled sample and passes the
    per-file checks on every BAM is frozen with prepare_starsolo_whitelist exactly like a FASTQ selection.
    Unlike FASTQs, --force-platform 10x does not lower the threshold: a FASTQ sample without a list halts,
    a BAM sample keeps every read under --soloCBwhitelist None, which a poorly matching list would discard.
    Never raises: without a selection the caller keeps its previous whitelist (None).
    """
    threshold = float(getattr(args, "min_barcode_match_rate", 0.5))
    result: dict = {
        "method": "cellranger_chemistry_barcode_score",
        "source": "bam",
        "bams": [str(path) for path in bams],
        "raw_barcode_tag": "CR",
        "raw_quality_tags": str(quality_tags or ""),
        "min_barcode_match_rate": threshold,
        "starsolo_whitelist": None,
        "warnings": [],
    }
    if not (getattr(args, "cellranger_chemistry_defs", None) and getattr(args, "cellranger_barcodes_dir", None)):
        return {**result, "status": "unavailable", "reason": "Cell Ranger chemistry_defs/barcodes were not provided"}
    if not bams:
        return {**result, "status": "unavailable", "reason": "no BAM"}
    if out_root is None:
        # the list is frozen under <project output>/_whitelists; without it no list is chosen
        return {**result, "status": "unavailable", "reason": "no project output directory was given for the list"}
    try:
        outcome = select_bam_10x_chemistry(bams, args, sample, quality_tags, cell_barcode_length, threshold)
        records = outcome["records"]
        composition = bam_barcode_composition(outcome["by_bam"], int(outcome["cell_barcode_length"] or 0))
        warnings: list[str] = []
        if (
            composition["distinct_barcodes"] < BAM_WHITELIST_PROBE_MIN_DISTINCT_BARCODES
            and composition["barcodes_sampled"] >= 2 * BAM_WHITELIST_PROBE_MIN_DISTINCT_BARCODES
        ):
            warnings.append(
                f"few_distinct_barcodes: the {composition['barcodes_sampled']} sampled records carry only "
                f"{composition['distinct_barcodes']} distinct CR barcodes (a barcode-sorted BAM?); the whitelist "
                "score rests on those barcodes"
            )
        result.update({
            "cell_barcode_length": outcome["cell_barcode_length"],
            "cell_barcode_length_source": "bam_manifest" if cell_barcode_length else "sampled_cr_tags",
            "records_sampled": len(records),
            "records_without_raw_barcode": int(outcome["sampling"].get("records_without_raw_barcode") or 0),
            "records_requested": int(outcome["sampling"].get("records_requested") or 0),
            "sampling_per_bam": outcome["sampling"].get("per_bam") or [],
            **composition,
            "candidates": outcome["candidates"],
            "metadata_tiebreak": outcome["metadata_tiebreak"],
            "warnings": warnings,
        })
        if not records:
            return {**result, "status": "unavailable", "reason": "no primary BAM record carried a raw CR barcode tag"}
        best = outcome["best"]
        selected = outcome["selected"]
        if selected is None:
            failed = outcome.get("per_bam_failure")
            if failed is not None:
                checks = failed.get("per_bam_checks") or []
                return {**result, "status": "per_bam_check_failed", **bam_candidate_summary(failed),
                        "per_bam": checks,
                        "reason": f"Cell Ranger chemistry {failed['chemistry']} scored {float(failed['score']):.1%} "
                                  f"but the barcode reads are too short: {per_bam_failure_text(checks)}"}
            if best is None:
                return {**result, "status": "no_candidate",
                        "reason": f"no Cell Ranger chemistry has a {outcome['cell_barcode_length']}-nt gel-bead "
                                  "barcode whitelist that could be evaluated"}
            forced_note = (
                "; --force-platform 10x does not lower the threshold for BAMs (None keeps every read)"
                if forced_10x(args) else ""
            )
            return {**result, "status": "below_threshold", **bam_candidate_summary(best),
                    "reason": f"best Cell Ranger chemistry {best['chemistry']} scored {float(best['score']):.1%}; "
                              f"required >= {threshold:.1%}{forced_note}"}
        summary = bam_candidate_summary(selected)
        checks = selected.get("per_bam_checks") or []
        if is_flex_chemistry(summary["chemistry"]):
            # as for FASTQs a Flex chemistry is not mapped with STARsolo's simple barcode; here it is not
            # a halt: the list is withheld
            return {**result, "status": "flex_chemistry", **summary, "per_bam": checks,
                    "reason": f"the raw CR barcodes match the 10x Flex/Fixed RNA Profiling chemistry "
                              f"{summary['chemistry']}; its whitelist is not passed to STARsolo"}
        whitelist_path, _whitelist = candidate_whitelist(selected, Path(args.cellranger_barcodes_dir))
        starsolo_whitelist, digest = bam_frozen_whitelist(whitelist_path, out_root)
        warnings.extend(warning for check in checks for warning in check.get("warnings") or [])
        barcode = primary_barcode_test(selected) or {}
        return {
            **result,
            "status": "selected",
            **summary,
            # chemistries with the same list and score: the list, not the name, is the decision
            "chemistries_sharing_whitelist": outcome.get("sharing") or [],
            "exact_score": float(selected.get("exact_score") or 0.0),
            "n_rescued_score": float(selected.get("n_rescued_score") or 0.0),
            "low_quality_rescued_score": float(selected.get("low_quality_rescued_score") or 0.0),
            "whitelist_path": str(whitelist_path),
            "whitelist_normalized_sha256": digest,
            "starsolo_whitelist": starsolo_whitelist,
            "barcode_match_stats": {key: barcode.get(key) for key in (
                "matches", "records_sampled", "match_rate", "exact_matches", "n_rescued_matches",
                "low_quality_rescued_matches", "tier2_enabled", "tier2_disabled_reason",
            )},
            "per_bam": checks,
            "warnings": warnings,
        }
    except Exception as exc:  # the whitelist probe never becomes a routing gate
        return {**result, "status": "failed", "reason": f"{type(exc).__name__}: {exc}"}


def bam_whitelist_check(
    bams: list[Path],
    args: argparse.Namespace,
    quality_tags: str,
    cell_barcode_length: int,
    whitelist: str,
) -> dict:
    """Each BAM's raw CR barcodes matched against a list chosen elsewhere (the FASTQ part of a mixed GSM)."""
    threshold = float(getattr(args, "min_barcode_match_rate", 0.5))
    result: dict = {"method": "bam_cr_match_against_list_in_use", "source": "bam", "whitelist": str(whitelist),
                    "bams": [str(path) for path in bams], "min_barcode_match_rate": threshold}
    try:
        path = Path(str(whitelist))
        if path not in _BAM_CHECK_WHITELIST_CACHE:
            _BAM_CHECK_WHITELIST_CACHE[path] = read_infer.load_whitelist_set(path)
        by_bam: dict[str, list[dict]] = {}
        sampling: dict = {"records_without_raw_barcode": 0}
        records_per_bam = 0
        for records_per_bam in sample_level_10x_retry_records(args):
            by_bam, sampling = sample_bam_raw_barcode_records(bams, quality_tags, records_per_bam)
            if all(by_bam.values()):
                break
        checks = bam_per_bam_checks(by_bam, _BAM_CHECK_WHITELIST_CACHE[path], int(cell_barcode_length), threshold)
    except Exception as exc:  # a check, never a halt
        return {**result, "status": "failed", "reason": f"{type(exc).__name__}: {exc}"}
    result.update(records_requested=records_per_bam, per_bam=checks,
                  records_without_raw_barcode=sampling["records_without_raw_barcode"])
    if not all(check["records_sampled"] for check in checks):
        return {**result, "status": "failed", "reason": "a BAM yielded no record with a raw CR barcode tag"}
    low = [warning for check in checks for warning in check["warnings"] if warning.startswith("low_whitelist_match")]
    if not low:
        return {**result, "status": "passed"}
    return {**result, "status": "below_threshold", "reason": "; ".join(low)}


def bam_whitelist_decision_warning(sample: str, probe: dict, fallback: str | None) -> str:
    """The warning of a tagged BAM that gets no Cell Ranger list ("" when one was selected)."""
    if probe.get("status") == "selected":
        return ""
    kept = (
        f"the given whitelist {fallback}"
        if fallback
        else "--soloCBwhitelist None (raw CR barcodes, no 1-mismatch correction)"
    )
    return (
        f"bam_whitelist_not_selected: {sample}: no Cell Ranger whitelist was selected for the raw CR "
        f"barcodes of the tagged BAM ({probe.get('status')}: {probe.get('reason', '')}); STARsolo uses {kept}"
    )


def report_bam_whitelist_probe(sample: str, probe: dict, fallback: str | None) -> list[str]:
    """stderr lines for a tagged-BAM whitelist decision; returns the warnings (never a halt)."""
    warnings = [str(value) for value in probe.get("warnings") or []]
    for warning in warnings:
        print(f"[WARNING] {sample}: {warning}", file=sys.stderr)
    if probe.get("status") == "selected":
        print(
            f"[INFO] {sample}: raw CR barcodes of the tagged BAM match the Cell Ranger whitelist "
            f"{probe.get('whitelist')} ({probe.get('chemistry')}, score {float(probe.get('score') or 0.0):.1%} "
            f"of {probe.get('records_sampled')} records); STARsolo corrects barcodes against it",
            file=sys.stderr,
        )
        return warnings
    decision = bam_whitelist_decision_warning(sample, probe, fallback)
    print(f"[WARNING] {decision}", file=sys.stderr)
    return warnings + [decision]


def write_bam_whitelist_probe(mapper_dir: Path, sample: str, probe: dict, solo_cb_whitelist: str) -> None:
    """bam_whitelist_probe.json next to bam_strand_probe.json: the decision, its scores and the list passed."""
    try:
        write_json(
            mapper_dir / "bam_whitelist_probe.json",
            {"sample": sample, **probe, "soloCBwhitelist": solo_cb_whitelist},
        )
    except OSError:
        pass


def resolve_tenx_strand_ambiguity(sample: str, selected: dict, cdna_paths: list[Path], args: argparse.Namespace) -> dict:
    """Choose between barcode-identical 10x chemistries by the measured cDNA read orientation.

    The measurement overrides a metadata tie-break. When the probe ran but could not decide, a STARsolo
    Forward/Reverse trial on reads from inside the files decides, and the sample is refused (RuntimeError naming
    the --solo-strand rerun) when the trial cannot decide either. Without a probe (no annotated index)
    the barcode/metadata choice is kept and a warning is recorded. --cellranger-chemistry naming the selected
    chemistry and none of its alternatives is the user's choice of orientation: nothing is measured.
    """
    alternatives = list(selected.get("strand_alternatives") or [])
    if not alternatives:
        return selected
    given = getattr(args, "solo_strand", None)
    if given in {"Forward", "Reverse"}:
        return tenx_strand_from_solo_strand(sample, selected, alternatives, given, args)
    named = set(getattr(args, "cellranger_chemistry", None) or [])
    if named and str(selected.get("chemistry") or "") in named:
        alternatives = [item for item in alternatives if item.get("chemistry") in named]
        if not alternatives:
            print(
                f"[INFO] {sample}: --cellranger-chemistry names {selected.get('chemistry')}; its cDNA read "
                "orientation is used without the strand probe",
                file=sys.stderr,
            )
            return dict(selected, strand_choice={"source": "--cellranger-chemistry",
                                                 "chemistry": str(selected.get("chemistry") or "")})
    selected = dict(selected)
    own = tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2")
    probe = tenx_strand_probe(cdna_paths, args, sample, skip=tenx_strand_skip_reads(len(cdna_paths)))
    probe["alternatives"] = [item["chemistry"] for item in alternatives]
    probe["barcode_selected_chemistry"] = str(selected.get("chemistry") or "")
    decided = probe.get("strand") if probe.get("status") == "decided" else ""
    # Cell Ranger detects the chemistry itself (its command names none), so a Cell Ranger target keeps the earlier
    # behaviour: the probe's decision, or the barcode/metadata choice with a warning
    if probe.get("status") in {"decided", "inconclusive"} and getattr(args, "target", None) != "cellranger":
        # Barcodes cannot tell these chemistries apart, so the STARsolo trial checks every probe that ran: a decided
        # probe can come from unrepresentative reads (for example, sense 0.87 by the probe for a 5' library).
        if probe.get("status") == "inconclusive":
            raise_if_vdj_probe_before_trial(sample, selected, alternatives, probe, args)
        trial = tenx_strand_trial(sample, selected, cdna_paths, args)
        probe["trial"] = trial
        if trial.get("status") == "decided":
            trial_strand = str(trial.get("strand") or "")
            if decided != trial_strand:
                print(
                    f"[INFO] {sample}: the cDNA strand probe was {probe.get('status')} "
                    f"({probe.get('reason') or 'strand ' + str(decided)}); a STARsolo trial on {trial.get('reads')} reads "
                    f"from inside the files assigned {float(trial['forward_gene_unique']):.1%} (Forward) and "
                    f"{float(trial['reverse_gene_unique']):.1%} (Reverse) of them uniquely to genes, so its orientation is used",
                    file=sys.stderr,
                )
            decided = trial_strand
        elif decided not in {"+", "-"}:
            raise RuntimeError(tenx_strand_undetermined_reason(sample, selected, alternatives, probe, trial))
    if decided not in {"+", "-"}:
        warning = (
            f"tenx_strand_undetermined: {sample} cannot be told apart from "
            f"{', '.join(probe['alternatives'])} by barcode geometry and the cDNA strand probe was "
            f"{probe.get('status')} ({probe.get('reason', '')}); keeping {selected.get('chemistry')}"
        )
        print(f"[WARNING] {warning}", file=sys.stderr)
        selected["input_warnings"] = list(selected.get("input_warnings") or []) + [warning]
        probe["selected_chemistry"] = str(selected.get("chemistry") or "")
        selected["strand_probe"] = probe
        return selected
    if decided == own:
        probe["selected_chemistry"] = str(selected.get("chemistry") or "")
        selected["strand_probe"] = probe
        return selected
    matching = sorted(
        (item for item in alternatives if item.get("cdna_strand") == decided),
        key=lambda item: str(item.get("chemistry") or ""),
    )
    chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
    replacement = matching[0]["chemistry"] if matching else ""
    if not replacement or replacement not in chemistry_data:
        warning = f"tenx_strand_mismatch_unresolved: {sample} measured cDNA strand {decided} matches no candidate"
        print(f"[WARNING] {warning}", file=sys.stderr)
        selected["input_warnings"] = list(selected.get("input_warnings") or []) + [warning]
        probe["selected_chemistry"] = str(selected.get("chemistry") or "")
        selected["strand_probe"] = probe
        return selected
    previous = str(selected.get("chemistry") or "")
    definition = chemistry_data[replacement]
    selected["chemistry"] = replacement
    selected["chemistry_def"] = definition
    if definition.get("description"):
        selected["description"] = definition.get("description")
    probe["selected_chemistry"] = replacement
    selected["strand_probe"] = probe
    print(
        f"[INFO] {sample}: barcode evidence cannot separate {previous} from {replacement}; the cDNA read maps "
        f"{'with' if decided == '+' else 'against'} the gene orientation (sense fraction "
        f"{probe.get('sense_fraction')}), so {replacement} is used",
        file=sys.stderr,
    )
    return selected


def tenx_strand_from_solo_strand(sample: str, selected: dict, alternatives: list[dict], given: str,
                                 args: argparse.Namespace) -> dict:
    """--solo-strand: the barcode-identical chemistry of the given orientation is used without the probe or trial."""
    wanted = "+" if given == "Forward" else "-"
    selected = dict(selected, strand_choice={"source": "--solo-strand", "solo_strand": given})
    if tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2") == wanted:
        replacement = ""
    else:
        replacement = next((str(item.get("chemistry") or "") for item in sorted(
            alternatives, key=lambda item: str(item.get("chemistry") or "")) if item.get("cdna_strand") == wanted), "")
    if replacement:
        definition = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs)).get(replacement)
        if definition:
            selected["chemistry"] = replacement
            selected["chemistry_def"] = definition
            if definition.get("description"):
                selected["description"] = definition.get("description")
    print(f"[INFO] {sample}: --solo-strand {given}: {selected.get('chemistry')} is used without the strand probe",
          file=sys.stderr)
    return selected


def raise_if_vdj_probe_before_trial(sample: str, selected: dict, alternatives: list[dict], probe: dict,
                                    args: argparse.Namespace | None = None) -> None:
    """A probe that could not tell the orientation still measured the receptor shares: a library that could be 5' and
    whose shares (with its record's library name) make it V(D)J stops as V(D)J (non-target) rather than as an
    undetermined orientation."""
    if tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2") != "-" and not any(
        item.get("cdna_strand") == "-" for item in alternatives
    ):
        return
    five_prime = {"chemistry": selected.get("chemistry"), "chemistry_def": {"strandedness": "-", "rna": {"read_type": "R2"}},
                  "strand_probe": probe}
    evidence = tenx_vdj_library_evidence(five_prime, lambda: sample_library_declarations(args, sample, None))
    if evidence:
        note = mixed_run_note(args, sample, None, None)
        if note:
            evidence = {**evidence, "mixed_runs_note": note}
        raise NonGexLibraryDetected(
            "vdj",
            f"{sample}: the cDNA reads are a V(D)J library, not gene expression: {vdj_run_evidence_text(evidence)}{note}",
            evidence,
        )


def tenx_strand_chemistry_choices(selected: dict, alternatives: list[dict]) -> tuple[str, str]:
    """(chemistry reading the cDNA in the gene orientation, chemistry reading it against the gene) among the
    selected chemistry and its barcode-identical alternatives; '' when a side has none."""
    by_strand: dict[str, str] = {}
    own = tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2")
    if own in {"+", "-"}:
        by_strand[own] = str(selected.get("chemistry") or "")
    for item in sorted(alternatives, key=lambda item: str(item.get("chemistry") or "")):
        by_strand.setdefault(str(item.get("cdna_strand") or ""), str(item.get("chemistry") or ""))
    return by_strand.get("+", ""), by_strand.get("-", "")


def tenx_strand_override_text(forward_chemistry: str, reverse_chemistry: str) -> str:
    return (
        f"name the orientation to map it: --solo-strand Forward (3', --cellranger-chemistry {forward_chemistry or 'SC3Pv2'}) "
        f"or --solo-strand Reverse (5', --cellranger-chemistry {reverse_chemistry or 'SC5P-R2'})"
    )


def tenx_strand_undetermined_reason(sample: str, selected: dict, alternatives: list[dict], probe: dict, trial: dict) -> str:
    forward_chemistry, reverse_chemistry = tenx_strand_chemistry_choices(selected, alternatives)
    return (
        f"10x cDNA strand undetermined: {sample} cannot be told apart from "
        f"{', '.join(str(item.get('chemistry')) for item in alternatives)} by barcode geometry; the cDNA strand probe was "
        f"inconclusive ({probe.get('reason', '')}) and the STARsolo trial on {trial.get('reads', 0)} reads from inside "
        f"the files was {trial.get('status')} ({trial.get('reason', '')}); "
        + tenx_strand_override_text(forward_chemistry, reverse_chemistry)
    )


def tenx_library_probe(sample: str, selected: dict, cdna_paths: list[Path], args: argparse.Namespace) -> dict:
    """Map a subset of a 5' sample's cDNA reads when the strand step did not already do so.

    V(D)J libraries exist only for 5' kits; the probe's receptor-gene share is what separates them from GEX.
    """
    if "strand_probe" in selected or tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2") != "-":
        return selected
    return {**selected, "library_probe": tenx_strand_probe(cdna_paths, args, sample)}


def tenx_vdj_library_evidence(selected: dict, declarations=None) -> dict | None:
    """Evidence that a 5' sample is a V(D)J library: nearly all gene-assigned reads in TR_*/IG_* genes, a TCR share of
    gene-assigned reads no gene-expression library reaches, or a receptor library named by the sample's own record
    (declarations: "field: value" of TENX_VDJ_DECLARATION_FIELDS) with a receptor share above gene expression."""
    if tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2") != "-":
        return None
    probe = selected.get("strand_probe") or selected.get("library_probe") or {}
    assigned = int(probe.get("sense_reads") or 0) + int(probe.get("antisense_reads") or 0)
    share = probe.get("receptor_share")
    if assigned < TENX_STRAND_PROBE_MIN_ASSIGNED_READS or not isinstance(share, (int, float)):
        return None
    declared = ""
    if not is_vdj_receptor_share(share, probe.get("tcr_share")):
        if share < TENX_VDJ_DECLARED_MIN_RECEPTOR_SHARE:
            return None
        if callable(declarations):
            declarations = declarations()
        declared = next((text for text in declarations or [] if is_receptor_library_declaration(text.partition(": ")[2])), "")
        if not declared:
            return None
    evidence = {
        "receptor_share": share,
        "tcr_share": probe.get("tcr_share"),
        "assigned_reads": assigned,
        "genome_mapped_fraction": probe.get("genome_mapped_fraction"),
        "chemistry": str(selected.get("chemistry") or ""),
    }
    if declared:
        evidence["declared"] = declared
    return evidence


def is_receptor_library_declaration(value: str) -> bool:
    """A record field naming a receptor library (TENX_VDJ_LIBRARY_NAME_RE / _SUFFIX_RE) and not gene expression."""
    if TENX_VDJ_GEX_DECLARATION_RE.search(value):
        return False
    if TENX_VDJ_RNA_ASSAY_RE.search(value) and TENX_VDJ_RECEPTOR_ASSAY_RE.search(value):
        return False
    if TENX_VDJ_LIBRARY_NAME_RE.search(value):
        return True
    return bool(TENX_VDJ_LIBRARY_SUFFIX_RE.search(value)) and not TENX_VDJ_RNA_SUFFIX_RE.search(value)


def is_vdj_receptor_share(receptor_share, tcr_share) -> bool:
    """Receptor-gene shares of a probe's gene-assigned reads that make a 5' library a V(D)J library."""
    if isinstance(receptor_share, (int, float)) and receptor_share >= TENX_VDJ_MIN_RECEPTOR_SHARE:
        return True
    return isinstance(tcr_share, (int, float)) and tcr_share >= TENX_VDJ_MIN_TCR_SHARE


def filereport_library_declarations(filereport: Path | None, aliases: set[str], runs: set[str] | None = None) -> list[str]:
    """'field: value' of the library-naming fields (TENX_VDJ_DECLARATION_FIELDS) of a sample's filereport rows (only
    the rows of `runs` when given: a GSM's V(D)J run must not name its GEX run)."""
    if filereport is None or not Path(filereport).is_file() or not aliases:
        return []
    wanted = {alias.upper() for alias in aliases if alias}
    declarations: list[str] = []
    try:
        with Path(filereport).open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                row_aliases = {
                    value.strip().upper()
                    for key in (".uniscflow_resolved_sample_alias", "sample_alias", "secondary_sample_accession",
                                "sample_accession")
                    for value in re.split(r"[,;]", row.get(key) or "")
                    if value.strip()
                }
                if not wanted & row_aliases:
                    continue
                if runs is not None and (row.get("run_accession") or "").strip().upper() not in runs:
                    continue
                for field in TENX_VDJ_DECLARATION_FIELDS:
                    value = str(row.get(field) or "").strip()
                    if value and value.upper() != "NA" and f"{field}: {value}" not in declarations:
                        declarations.append(f"{field}: {value}")
    except (OSError, csv.Error):
        return []
    return declarations


def sample_library_declarations(args: argparse.Namespace | None, sample: str, sample_dir: Path | None,
                                runs: set[str] | None = None) -> list[str]:
    if args is None:
        return []
    aliases = {sample}
    if sample_dir is not None:
        aliases.add(sample_dir.name)
        try:
            aliases.update(
                source for source, directory in sample_alias_directory_map(sample_dir.parent).items()
                if directory == sample_dir.name
            )
        except (OSError, RuntimeError, ValueError, csv.Error):
            pass
    if runs is None and sample_dir is not None:
        runs = {run.upper() for run in sample_raw_run_accessions(sample_dir)} or None
    return filereport_library_declarations(getattr(args, "filereport", None), aliases, runs)


# A V(D)J library is usually sequenced far shallower than its gene-expression library; when the runs of a refused GSM
# differ this much in spots, the refusal says that it may mix both kinds of runs (for example, two GEX runs of
# 214 M spots and two TCR runs of 12 M under one GSM).
TENX_VDJ_MIXED_RUN_SPOT_RATIO = 0.25


def filereport_run_sizes(filereport: Path | None, aliases: set[str], runs: set[str] | None = None) -> list[tuple[str, int, int]]:
    """(run, spots, bases) of a sample's filereport rows (only `runs` when given)."""
    if filereport is None or not Path(filereport).is_file() or not aliases:
        return []
    wanted = {alias.upper() for alias in aliases if alias}
    sizes: dict[str, tuple[int, int]] = {}
    try:
        with Path(filereport).open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                row_aliases = {
                    value.strip().upper()
                    for key in (".uniscflow_resolved_sample_alias", "sample_alias", "secondary_sample_accession",
                                "sample_accession")
                    for value in re.split(r"[,;]", row.get(key) or "")
                    if value.strip()
                }
                run = (row.get("run_accession") or "").strip().upper()
                if not run or not wanted & row_aliases or (runs is not None and run not in runs):
                    continue
                try:
                    sizes[run] = (int(row.get("read_count") or 0), int(row.get("base_count") or 0))
                except ValueError:
                    continue
    except (OSError, csv.Error):
        return []
    return [(run, spots, bases) for run, (spots, bases) in sorted(sizes.items())]


def mixed_run_note(args: argparse.Namespace | None, sample: str, sample_dir: Path | None, runs: set[str] | None) -> str:
    """'' or a note that a refused GSM's runs differ so much in depth that it may mix gene-expression and V(D)J runs,
    naming every run (spots, bases per spot) and the shallow ones."""
    if args is None:
        return ""
    aliases = {sample} | ({sample_dir.name} if sample_dir is not None else set())
    if runs is None and sample_dir is not None:
        try:
            runs = {run.upper() for run in sample_raw_run_accessions(sample_dir)} or None
        except OSError:
            runs = None
    sizes = filereport_run_sizes(getattr(args, "filereport", None), aliases, runs)
    deepest = max((spots for _run, spots, _bases in sizes), default=0)
    shallow = [run for run, spots, _bases in sizes if spots < TENX_VDJ_MIXED_RUN_SPOT_RATIO * deepest]
    if len(sizes) < 2 or not shallow:
        return ""
    listed = ", ".join(f"{run} {spots / 1e6:.1f} M spots x {bases / max(spots, 1):.0f} nt" for run, spots, bases in sizes)
    return (
        f"; its runs differ widely in depth ({listed}): the GSM may mix gene-expression and V(D)J (or tag) runs, the "
        f"shallow run(s) {', '.join(shallow)} possibly being the V(D)J ones; the GSM is refused as a whole"
    )


def raise_if_vdj_library(sample: str, selected: dict, args: argparse.Namespace | None = None,
                         sample_dir: Path | None = None, runs: set[str] | None = None) -> None:
    evidence = tenx_vdj_library_evidence(selected, lambda: sample_library_declarations(args, sample, sample_dir, runs))
    if evidence:
        note = mixed_run_note(args, sample, sample_dir, runs)
        if note:
            evidence = {**evidence, "mixed_runs_note": note}
        raise NonGexLibraryDetected(
            "vdj",
            f"{sample}: the cDNA reads are a V(D)J library, not gene expression: {vdj_run_evidence_text(evidence)}{note}",
            evidence,
        )


def feature_barcode_read_screen(path: Path) -> dict:
    """Alignment-free screen of one cDNA FASTQ for a feature-barcode construct (see FEATURE_BARCODE_*)."""
    sequences: list[str] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    try:
        with opener(path, "rt", errors="replace") as handle:
            for index, line in enumerate(handle):
                if index % 4 == 1:
                    sequences.append(line.strip())
                    if len(sequences) >= FEATURE_BARCODE_SCREEN_READS:
                        break
    except (OSError, EOFError):
        pass
    result: dict[str, object] = {"path": str(path), "reads": len(sequences), "flagged": False}
    if len(sequences) < FEATURE_BARCODE_SCREEN_MIN_READS:
        return {**result, "reason": "too few reads for the feature-barcode screen"}
    k = FEATURE_BARCODE_SCREEN_KMER
    tso_10mers = {
        SMART_TEMPLATE_SWITCH_OLIGO[i:i + 10] for i in range(len(SMART_TEMPLATE_SWITCH_OLIGO) - 9)
    }

    def ignored(kmer: str) -> bool:
        # TSO-started cDNA reads, oligo-dT read-in and poly-G / poly-T / N runs repeat at fixed offsets without being
        # constructs
        return (
            "N" in kmer or kmer.count("G") >= k - 1 or kmer.count("T") >= k - 1 or kmer in TENX_POLYDT_RT_PRIMER
            or any(kmer[i:i + 10] in tso_10mers for i in range(k - 9))
        )

    best_share, best_offset, best_kmer = 0.0, -1, ""
    for offset in FEATURE_BARCODE_SCREEN_OFFSETS:
        counts = collections.Counter(seq[offset:offset + k] for seq in sequences if len(seq) >= offset + k)
        for kmer, count in counts.most_common(3):
            if ignored(kmer):
                continue
            if count / len(sequences) > best_share:
                best_share, best_offset, best_kmer = count / len(sequences), offset, kmer
            break
    tso_share = sum(1 for seq in sequences if 0 <= seq.find(TENX_TSO_REVERSE_COMPLEMENT) < 60) / len(sequences)
    poly_a_tag_share = sum(1 for seq in sequences if FEATURE_BARCODE_POLYA_TAG.match(seq)) / len(sequences)
    tso_10x_10mers = {
        TENX_TSO_REVERSE_COMPLEMENT[i:i + 10] for i in range(len(TENX_TSO_REVERSE_COMPLEMENT) - 9)
    }
    tag_concentration, tag_offset = 0.0, -1
    for offset in FEATURE_BARCODE_TAG_OFFSETS:
        counts = collections.Counter(seq[offset:offset + k] for seq in sequences if len(seq) >= offset + k)
        kept = [
            count for kmer, count in counts.most_common(FEATURE_BARCODE_TAG_TOP_KMERS * 2)
            if not ignored(kmer) and "AAAAAAAAAA" not in kmer
            and not any(kmer[i:i + 10] in tso_10x_10mers for i in range(k - 9))
        ][:FEATURE_BARCODE_TAG_TOP_KMERS]
        share = sum(kept) / len(sequences)
        if share > tag_concentration:
            tag_concentration, tag_offset = share, offset
    if poly_a_tag_share >= FEATURE_BARCODE_POLYA_TAG_MIN_SHARE:
        construct = "poly_a_tag"
    elif tso_share >= FEATURE_BARCODE_TSO_TAG_MIN_SHARE and tag_concentration >= FEATURE_BARCODE_TAG_MIN_CONCENTRATION:
        construct = "tso_tag"
    elif best_share >= FEATURE_BARCODE_CONSTANT_MIN_SHARE:
        construct = "constant"
    else:
        construct = ""
    return {
        **result,
        "constant_share": round(best_share, 4),
        "constant_offset": best_offset,
        "constant_kmer": best_kmer,
        "tso_rc_share": round(tso_share, 4),
        "poly_a_tag_share": round(poly_a_tag_share, 4),
        "tag_concentration": round(tag_concentration, 4),
        "tag_offset": tag_offset,
        "construct": construct,
        "flagged": bool(construct),
    }


def feature_barcode_file_evidence(path: Path, args: argparse.Namespace, label: str) -> dict | None:
    """Screen one cDNA FASTQ and, when flagged, confirm with STAR that its reads are not gene expression.

    A flagged construct is confirmed when its reads do not map to the genome, or when they map but almost none of
    them fall on genes (FEATURE_BARCODE_MAX_GENE_ASSIGNED).
    """
    screen = feature_barcode_read_screen(path)
    if not screen.get("flagged"):
        return None
    probe = tenx_strand_probe([path], args, label, max_reads=FEATURE_BARCODE_PROBE_READS)
    mapped = probe.get("genome_mapped_fraction")
    screen["probe"] = {key: probe.get(key) for key in ("status", "reason", "reads", "genome_mapped_fraction")}
    reads = int(probe.get("reads") or 0)
    if reads and isinstance(probe.get("sense_reads"), int) and isinstance(probe.get("antisense_reads"), int):
        screen["probe"]["gene_assigned_fraction"] = round(
            (probe["sense_reads"] + probe["antisense_reads"]) / reads, 4
        )
    if not isinstance(mapped, (int, float)):
        print(
            f"[WARNING] feature_barcode_unconfirmed: {label}: {path.name} looks like a feature-barcode construct "
            f"but the genome probe was {probe.get('status')} ({probe.get('reason', '')}); keeping it",
            file=sys.stderr,
        )
        return None
    limit = (
        FEATURE_BARCODE_POLYA_TAG_MAX_GENOME_MAPPED
        if screen.get("construct") == "poly_a_tag"
        else FEATURE_BARCODE_MAX_GENOME_MAPPED
    )
    gene_assigned = screen["probe"].get("gene_assigned_fraction")
    off_genes = (
        isinstance(gene_assigned, float)
        and reads >= FEATURE_BARCODE_SCREEN_MIN_READS
        and gene_assigned < FEATURE_BARCODE_MAX_GENE_ASSIGNED
    )
    if mapped >= limit and not off_genes:
        return None
    return screen


def feature_barcode_evidence_text(evidence: dict) -> str:
    mapped = (evidence.get("probe") or {}).get("genome_mapped_fraction")
    construct = evidence.get("construct") or "constant"
    if construct == "poly_a_tag":
        shape = f"poly(A) after a 12-20 nt tag in {float(evidence.get('poly_a_tag_share') or 0):.0%} of reads"
    elif construct == "tso_tag":
        shape = (
            f"10x TSO after a repeated tag in {float(evidence.get('tso_rc_share') or 0):.0%} of reads "
            f"({float(evidence.get('tag_concentration') or 0):.0%} of reads on "
            f"{FEATURE_BARCODE_TAG_TOP_KMERS} tag k-mers at offset {evidence.get('tag_offset')})"
        )
    else:
        shape = (
            f"{evidence.get('constant_kmer')} at offset {evidence.get('constant_offset')} in "
            f"{float(evidence.get('constant_share') or 0):.0%} of reads"
        )
    text = f"{shape}; {float(mapped or 0):.1%} of probe reads map to the genome"
    gene_assigned = (evidence.get("probe") or {}).get("gene_assigned_fraction")
    if isinstance(gene_assigned, float) and gene_assigned < FEATURE_BARCODE_MAX_GENE_ASSIGNED:
        text += f" but only {gene_assigned:.1%} fall on genes"
    return text


def feature_barcode_runs_in_sample(sample: str, sample_dir: Path, selected: dict, args: argparse.Namespace) -> dict:
    """Runs of a sample whose cDNA files are all confirmed feature-barcode constructs."""
    cdna_role = role_for_selected_read(selected, "Read2")
    files = source_fastq_files(sample_dir, cdna_role) if cdna_role else []
    by_run: dict[str, list[Path]] = collections.defaultdict(list)
    for path in files:
        by_run[raw_srr_stem(path) or path.name].append(path)
    evidence: dict[str, list[dict]] = {}
    for run, paths in sorted(by_run.items()):
        found = []
        for path in paths:
            result = feature_barcode_file_evidence(path, args, f"{sample} {run}")
            if result is None:
                break
            found.append(result)
        else:
            evidence[run] = found
    return {
        "runs": sorted(evidence),
        "evidence": evidence,
        "all_runs": bool(by_run) and set(evidence) == set(by_run),
        "splittable": all(raw_srr_stem(path) for path in files),
    }


def could_be_5prime_chemistry(selected: dict) -> bool:
    """V(D)J libraries exist only for 5' kits; a 3' v2 call may still be resolved to 5' by the strand probe."""
    if tenx_cdna_read_strand(selected.get("chemistry_def") or {}, "R2") == "-":
        return True
    return any(item.get("cdna_strand") == "-" for item in selected.get("strand_alternatives") or [])


def vdj_run_evidence_text(evidence: dict) -> str:
    share = float(evidence.get("receptor_share") or 0)
    if evidence.get("declared"):
        return (
            f"{share:.0%} of {evidence.get('assigned_reads')} gene-assigned probe reads fall in T/B-cell receptor "
            f"genes (>= {TENX_VDJ_DECLARED_MIN_RECEPTOR_SHARE:.0%}) and the sample's record names a receptor library "
            f"({evidence['declared']})"
        )
    if share >= TENX_VDJ_MIN_RECEPTOR_SHARE:
        return (
            f"{share:.0%} of {evidence.get('assigned_reads')} gene-assigned probe "
            f"reads fall in T/B-cell receptor genes (>= {TENX_VDJ_MIN_RECEPTOR_SHARE:.0%})"
        )
    return (
        f"{float(evidence.get('tcr_share') or 0):.0%} of {evidence.get('assigned_reads')} gene-assigned probe "
        f"reads fall in T-cell receptor genes (>= {TENX_VDJ_MIN_TCR_SHARE:.0%})"
    )


def vdj_runs_in_sample(sample: str, sample_dir: Path, selected: dict, args: argparse.Namespace) -> dict:
    """Runs of a multi-run 5' sample whose cDNA reads are a V(D)J library.

    A V(D)J run deposited under the GEX sample (for example, one GEX and one TCR run) shares the cell
    barcodes and read geometry, and it dilutes the pooled receptor share below the V(D)J limit, so the sample-level
    test keeps it. When the pooled probe shows receptor reads, every run is probed on its own.
    """
    empty = {"runs": [], "evidence": {}, "all_runs": False, "splittable": False, "pooled_probe": None}
    if not could_be_5prime_chemistry(selected):
        return empty
    cdna_role = role_for_selected_read(selected, "Read2")
    files = source_fastq_files(sample_dir, cdna_role) if cdna_role else []
    by_run: dict[str, list[Path]] = collections.defaultdict(list)
    for path in files:
        by_run[raw_srr_stem(path) or path.name].append(path)
    if len(by_run) < 2:
        return empty
    pooled = tenx_strand_probe(files, args, f"{sample} pooled receptor screen", max_reads=TENX_VDJ_RUN_PROBE_READS)
    share = pooled.get("receptor_share")
    if not isinstance(share, (int, float)) or share < TENX_VDJ_RUN_SCREEN_MIN_SHARE:
        return {**empty, "pooled_probe": pooled}
    evidence: dict[str, dict] = {}
    for run, paths in sorted(by_run.items()):
        probe = tenx_strand_probe(paths, args, f"{sample} {run}", max_reads=TENX_VDJ_RUN_PROBE_READS)
        assigned = int(probe.get("sense_reads") or 0) + int(probe.get("antisense_reads") or 0)
        run_share = probe.get("receptor_share")
        if (assigned >= TENX_STRAND_PROBE_MIN_ASSIGNED_READS and isinstance(run_share, (int, float))
                and is_vdj_receptor_share(run_share, probe.get("tcr_share"))):
            evidence[run] = {"receptor_share": run_share, "tcr_share": probe.get("tcr_share"), "assigned_reads": assigned,
                             "genome_mapped_fraction": probe.get("genome_mapped_fraction")}
    return {
        "runs": sorted(evidence),
        "evidence": evidence,
        "all_runs": bool(by_run) and set(evidence) == set(by_run),
        "splittable": all(raw_srr_stem(path) for path in files),
        "pooled_probe": pooled,
    }


def sample_profile_from_10x_selection(profile: dict, selected: dict, args: argparse.Namespace, out_root: Path) -> dict:
    adjusted = dict(profile)
    barcode = primary_barcode_test(selected)
    if barcode is None:
        raise RuntimeError("sample-level 10x chemistry did not report a primary barcode whitelist test")

    cb_start = int(barcode.get("offset") or 0) + 1
    cb_len = int(barcode["length"])
    adjusted["cell_barcode_read"] = "R1"
    adjusted["cell_barcode_start"] = cb_start
    adjusted["cell_barcode_length"] = cb_len
    adjusted["umi_read"] = "R1"
    adjusted["cdna_read"] = "R2"

    chemistry = selected.get("chemistry_def") or {}
    umi_items = [item for item in chemistry.get("umi", []) or [] if item.get("read_type") == barcode.get("read_type")]
    if umi_items:
        umi = umi_items[0]
        adjusted["umi_start"] = int(umi.get("offset") or cb_len) + 1
        adjusted["umi_length"] = int(umi["length"])
    else:
        adjusted["umi_start"] = cb_start + cb_len
    effective_geometry = selected.get("effective_umi_geometry")
    if effective_geometry:
        adjusted["umi_length"] = int(effective_geometry["effective_length"])
        adjusted["effective_umi_geometry"] = copy.deepcopy(effective_geometry)

    whitelist_path, _whitelist, rejected_candidates = selected_barcode_whitelist(barcode, args)
    adjusted["starsolo_whitelist"] = prepare_starsolo_whitelist(
        str(whitelist_path),
        out_root,
        expected_normalized_sha256=str(
            barcode.get("whitelist_normalized_sha256") or ""
        ),
    )
    adjusted["sample_level_10x_inference"] = {
        "chemistry": selected.get("chemistry", ""),
        "description": selected.get("description", ""),
        "score": selected.get("score", 0.0),
        "min_match_rate": selected.get("min_match_rate", 0.0),
        "barcode_whitelist": str(barcode["whitelist"]),
        "barcode_whitelist_path": str(whitelist_path),
        "rejected_whitelist_candidates": rejected_candidates,
        "raw_barcode_role": role_for_selected_read(selected, "Read1") or "",
        "raw_cdna_role": role_for_selected_read(selected, "Read2") or "",
        "role_summary": selected.get("role_summary", ""),
        "metadata_tiebreak": selected.get("metadata_tiebreak") or {},
    }
    # 5' R2 kits read the cDNA against the mRNA; STARsolo counts only same-strand reads unless told
    # otherwise. 3' chemistries keep STAR's default (Forward) and an unchanged profile.
    cdna_strand = tenx_cdna_read_strand(chemistry, adjusted["cdna_read"])
    if cdna_strand == "-":
        adjusted["solo_strand"] = "Reverse"
    given = getattr(args, "solo_strand", None)
    if given in {"Forward", "Reverse"}:
        # --solo-strand is used as given, also for chemistries without a barcode-identical alternative
        if given == "Reverse":
            adjusted["solo_strand"] = "Reverse"
        else:
            adjusted.pop("solo_strand", None)
        adjusted["sample_level_10x_inference"]["solo_strand_given"] = given
    if cdna_strand == "-" or selected.get("strand_probe"):
        adjusted["sample_level_10x_inference"]["cdna_strand"] = cdna_strand or "undetermined"
        adjusted["sample_level_10x_inference"]["solo_strand"] = "Reverse" if cdna_strand == "-" else "Forward"
    if given in {"Forward", "Reverse"}:
        adjusted["sample_level_10x_inference"]["solo_strand"] = given
    if selected.get("strand_probe"):
        adjusted["sample_level_10x_inference"]["strand_probe"] = copy.deepcopy(selected["strand_probe"])
    input_warnings = [str(value) for value in selected.get("input_warnings") or [] if str(value).strip()]
    if input_warnings:
        adjusted["input_warnings"] = list(dict.fromkeys(input_warnings))
    return adjusted


def replace_symlink(source: Path, destination: Path) -> None:
    if destination.exists() or destination.is_symlink():
        destination.unlink()
    os.symlink(source.resolve(), destination)


def reset_directory(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def write_canonical_fastq_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "canonical_role",
        "lane",
        "run_accession",
        "canonical_path",
        "source_role",
        "source_path",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_source_fastq_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = ["source_role", "lane", "source_link_path", "source_path"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def load_read_structure_assignment(project_dir: Path) -> dict[str, str]:
    tsv = project_dir / "read_structure_assignment.tsv"
    if tsv.exists():
        with tsv.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            mapping = {
                (row.get("canonical_role") or "").strip(): (row.get("source_suffix") or "").strip()
                for row in reader
            }
        return {role: source for role, source in mapping.items() if role in CANONICAL_FASTQ_ROLES and source}

    json_path = project_dir / "read_structure_assignment.json"
    if not json_path.exists():
        return {}
    try:
        payload = json.loads(json_path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}
    return {
        "I1": str(payload.get("index1") or "NULL"),
        "I2": str(payload.get("index2") or "NULL"),
        "R1": str(payload.get("Read1") or "NULL"),
        "R2": str(payload.get("Read2") or "NULL"),
    }


def load_sample_read_structure_assignment(sample_dir: Path) -> dict[str, str]:
    return load_read_structure_assignment(sample_dir) or load_read_structure_assignment(sample_dir.parent)


def load_sample_read_structure_warnings(sample_dir: Path) -> list[str]:
    for directory in (sample_dir, sample_dir.parent):
        path = directory / "read_structure_inference.json"
        if not path.is_file():
            continue
        try:
            payload = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError):
            continue
        values = payload.get("input_warnings") or []
        if isinstance(values, str):
            values = [values]
        return list(dict.fromkeys(str(value).strip() for value in values if str(value).strip()))
    return []


def link_role_fastqs(
    sample: str,
    sample_dir: Path,
    canonical_dir: Path,
    source_role: str,
    canonical_role: str,
) -> list[dict[str, str]]:
    rows = []
    for index, source in enumerate(source_fastq_files(sample_dir, source_role), start=1):
        lane = f"L{index:03d}"
        destination = canonical_dir / f"{sample}_S1_{lane}_{canonical_role}_001.fastq.gz"
        replace_symlink(source, destination)
        rows.append(
            {
                "canonical_role": canonical_role,
                "lane": lane,
                "canonical_path": str(destination),
                "source_role": source_role,
                "source_path": str(source),
            }
        )
    return rows


def create_assignment_canonical_fastqs(
    sample: str,
    sample_dir: Path,
    canonical_dir: Path,
    assignment: dict[str, str],
    require_r2: bool = False,
    profile_validated_roles: set[str] | None = None,
    reviewed_full_length: bool = False,
) -> tuple[Path, str]:
    validate_read_structure_assignment(
        sample_dir,
        assignment,
        profile_validated_roles=profile_validated_roles,
        reviewed_full_length=reviewed_full_length,
    )
    if require_r2 and any(
        raw_source_role(assignment.get(role, "NULL")).upper() == "NULL"
        for role in ("R1", "R2")
    ):
        raise RuntimeError(
            f"{sample_dir}: droplet-UMI mapping requires canonical R1 barcode/UMI and R2 cDNA FASTQs"
        )
    reset_directory(canonical_dir)
    rows = []
    for canonical_role in CANONICAL_FASTQ_ROLES:
        source_role = assignment.get(canonical_role, "NULL")
        if str(source_role).upper() == "NULL":
            continue
        linked = link_role_fastqs(sample, sample_dir, canonical_dir, source_role, canonical_role)
        rows.extend(linked)
    write_canonical_fastq_manifest(canonical_dir / "canonical_fastqs.tsv", rows)
    roles = sorted({row["canonical_role"] for row in rows})
    if "R1" not in roles:
        raise RuntimeError(f"{sample_dir}: read-structure assignment did not produce canonical R1")
    if require_r2 and "R2" not in roles:
        raise RuntimeError(
            f"{sample_dir}: droplet-UMI mapping requires canonical R1 barcode/UMI and R2 cDNA FASTQs"
        )
    return canonical_dir, "canonical FASTQ links from read_structure_assignment.tsv: " + ",".join(roles)


def create_existing_role_canonical_fastqs(
    sample: str,
    sample_dir: Path,
    canonical_dir: Path,
    require_r1: bool = True,
    require_r2: bool = False,
) -> tuple[Path, str]:
    r1_files = source_fastq_files(sample_dir, "R1")
    r2_files = source_fastq_files(sample_dir, "R2")
    if r1_files:
        validate_role_length_consistency(r1_files, f"{sample_dir}: canonical R1")
    if r2_files:
        validate_role_length_consistency(r2_files, f"{sample_dir}: canonical R2")
    if require_r2 and (not r1_files or not r2_files):
        raise RuntimeError(
            f"{sample_dir}: droplet-UMI mapping requires canonical R1 barcode/UMI and R2 cDNA FASTQs"
        )
    fallback = []
    if require_r1 and not r1_files:
        fallback = any_fastq_files(sample_dir)
        if len(fallback) != 1:
            raise RuntimeError(
                f"{sample_dir}: prepared FASTQ roles did not produce canonical R1 and "
                f"single-end fallback resolved to {len(fallback)} files"
            )
    if r1_files and r2_files:
        validate_paired_source_fastq_files(
            sample_dir,
            "R1",
            "R2",
            r1_files,
            r2_files,
            "existing canonical read roles",
        )
    selected_paths = [
        path
        for role in CANONICAL_FASTQ_ROLES
        for path in source_fastq_files(sample_dir, role)
    ] + fallback
    validate_fastq_record_shapes(selected_paths, f"{sample_dir}: existing canonical read roles")

    reset_directory(canonical_dir)
    rows = []
    for role in CANONICAL_FASTQ_ROLES:
        rows.extend(link_role_fastqs(sample, sample_dir, canonical_dir, role, role))

    if require_r1 and not fastq_files(canonical_dir, "R1"):
        destination = canonical_dir / f"{sample}_S1_L001_R1_001.fastq.gz"
        replace_symlink(fallback[0], destination)
        rows.append(
            {
                "canonical_role": "R1",
                "lane": "L001",
                "canonical_path": str(destination),
                "source_role": "single_end",
                "source_path": str(fallback[0]),
            }
        )

    write_canonical_fastq_manifest(canonical_dir / "canonical_fastqs.tsv", rows)
    roles = sorted({row["canonical_role"] for row in rows})
    if require_r1 and "R1" not in roles:
        raise RuntimeError(f"{sample_dir}: prepared FASTQ roles did not produce canonical R1")
    if require_r2 and "R2" not in roles:
        raise RuntimeError(
            f"{sample_dir}: droplet-UMI mapping requires canonical R1 barcode/UMI and R2 cDNA FASTQs"
        )
    return canonical_dir, "canonical FASTQ links from prepared roles: " + ",".join(roles)


def validate_10x_canonical_transcript_sources(canonical_dir: Path) -> None:
    """Reject a 10x mapper directory whose R2 resolves to an I1/I2 input."""
    transcript_paths = {
        path.resolve()
        for path in fastq_files(canonical_dir, "R2")
    }
    index_paths = {
        path.resolve()
        for role in ("I1", "I2")
        for path in fastq_files(canonical_dir, role)
    }
    overlap = sorted(str(path) for path in transcript_paths & index_paths)
    if overlap:
        raise RuntimeError(
            f"{canonical_dir}: refusing 10x canonical inputs that reuse index "
            "FASTQ source(s) as R2: " + ", ".join(overlap[:8])
        )


def create_source_role_fastq_links(sample: str, sample_dir: Path, source_dir: Path) -> tuple[Path, str]:
    reset_directory(source_dir)
    rows = []
    for source_role in detected_source_roles(sample_dir):
        for index, source in enumerate(source_fastq_files(sample_dir, source_role), start=1):
            lane = f"L{index:03d}"
            role_label = safe_path_part(f"SRC{source_role}")
            destination = source_dir / f"{sample}_S1_{lane}_{role_label}_001.fastq.gz"
            replace_symlink(source, destination)
            rows.append(
                {
                    "source_role": source_role,
                    "lane": lane,
                    "source_link_path": str(destination),
                    "source_path": str(source),
                }
            )
    write_source_fastq_manifest(source_dir / "source_fastqs.tsv", rows)
    roles = sorted({row["source_role"] for row in rows})
    return source_dir, "standardized source FASTQ links from detected roles: " + ",".join(roles)


def create_10x_canonical_fastq_links(
    sample: str,
    sample_dir: Path,
    mapper_dir: Path,
    selected: dict,
) -> Path:
    barcode_role = role_for_selected_read(selected, "Read1")
    cdna_role = role_for_selected_read(selected, "Read2")
    if not barcode_role or not cdna_role:
        raise RuntimeError("sample-level 10x inference did not identify both barcode and cDNA reads")
    protected_index_roles = {
        str(role)
        for role in selected.get("protected_index_raw_roles") or []
    }
    if cdna_role in protected_index_roles:
        raise RuntimeError(
            f"{sample_dir}: refusing to use protected index source role {cdna_role} "
            "as the 10x transcript read"
        )

    barcode_files = source_fastq_files(sample_dir, barcode_role)
    cdna_files = source_fastq_files(sample_dir, cdna_role)
    if not barcode_files or not cdna_files:
        raise RuntimeError(
            f"sample-level 10x inference selected barcode={barcode_role}, cDNA={cdna_role}, "
            "but one of those roles has no FASTQ files"
        )
    if len(barcode_files) != len(cdna_files):
        raise RuntimeError(
            f"sample-level 10x inference selected barcode={barcode_role} ({len(barcode_files)} files) "
            f"and cDNA={cdna_role} ({len(cdna_files)} files); file counts differ"
        )
    protected_index_paths = {
        path.resolve()
        for role in protected_index_roles
        for path in source_fastq_files(sample_dir, role)
    }
    reused_index_paths = sorted(
        str(path)
        for path in cdna_files
        if path.resolve() in protected_index_paths
    )
    if reused_index_paths:
        raise RuntimeError(
            f"{sample_dir}: refusing to use protected index FASTQ source(s) as 10x "
            "transcript input: " + ", ".join(reused_index_paths[:8])
        )
    validate_role_length_consistency(barcode_files, f"{sample_dir}: selected 10x barcode role {barcode_role}")
    validate_role_length_consistency(cdna_files, f"{sample_dir}: selected 10x cDNA role {cdna_role}")
    validate_paired_source_fastq_files(
        sample_dir,
        barcode_role,
        cdna_role,
        barcode_files,
        cdna_files,
        "sample-level 10x inference",
    )
    validate_fastq_record_shapes(
        barcode_files + cdna_files,
        f"{sample_dir}: sample-level 10x selected source FASTQs",
    )

    canonical_dir = mapper_dir / "fastqs"
    reset_directory(canonical_dir)
    rows = []

    for index, (barcode_path, cdna_path) in enumerate(zip(barcode_files, cdna_files), start=1):
        lane = f"L{index:03d}"
        barcode_destination = canonical_dir / f"{sample}_S1_{lane}_R1_001.fastq.gz"
        cdna_destination = canonical_dir / f"{sample}_S1_{lane}_R2_001.fastq.gz"
        replace_symlink(barcode_path, barcode_destination)
        replace_symlink(cdna_path, cdna_destination)
        rows.extend(
            [
                {
                    "canonical_role": "R1",
                    "lane": lane,
                    "canonical_path": str(barcode_destination),
                    "source_role": barcode_role,
                    "source_path": str(barcode_path),
                },
                {
                    "canonical_role": "R2",
                    "lane": lane,
                    "canonical_path": str(cdna_destination),
                    "source_role": cdna_role,
                    "source_path": str(cdna_path),
                },
            ]
        )

    for read_key, canonical_role in [("index1", "I1"), ("index2", "I2")]:
        raw_role = role_for_selected_read(selected, read_key)
        if not raw_role:
            continue
        rows.extend(link_role_fastqs(sample, sample_dir, canonical_dir, raw_role, canonical_role))

    write_canonical_fastq_manifest(canonical_dir / "canonical_fastqs.tsv", rows)
    validate_10x_canonical_transcript_sources(canonical_dir)
    return canonical_dir


def sample_raw_run_accessions(sample_dir: Path) -> list[str]:
    runs = {
        run
        for path in sample_dir.iterdir()
        if path.is_file()
        if path_in_active_run_scope(path)
        if (run := raw_srr_stem(path))
    }
    return sorted(runs)


RAW_BAM_STEM_RE = re.compile(r"^(SRR\d+)__.*\.bam$", re.IGNORECASE)


def sample_raw_input_run_accessions(sample_dir: Path) -> list[str]:
    """Runs backed by any raw input in the sample directory: public FASTQs or rescued submitted BAMs.

    Some runs of a sample can arrive as ENA FASTQs and another (a paired run that ENA exposes as
    a single FASTQ) as the submitted possorted BAM.  Counting only FASTQ-backed runs would make
    the scope check raise "raw-input SRR scope differs" before the mapper could report its
    actual decision (raw-tag BAM and FASTQ inputs split across one sample -> halt).
    """
    runs = set(sample_raw_run_accessions(sample_dir))
    for path in bam_files(sample_dir):
        match = RAW_BAM_STEM_RE.match(path.name)
        if match:
            runs.add(match.group(1).upper())
    return sorted(runs)


def filereport_run_accessions_for_aliases(filereport: Path | None, aliases: set[str]) -> list[str]:
    if filereport is None or not filereport.is_file() or not aliases:
        return []
    runs = set()
    with filereport.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            row_aliases = {
                value.strip()
                for key in ("secondary_sample_accession", "sample_alias", "sample_accession")
                for value in re.split(r"[,;]", row.get(key) or "")
                if value.strip()
            }
            run = (row.get("run_accession") or "").strip().upper()
            if run and aliases & row_aliases:
                runs.add(run)
    return sorted(runs)


def filereport_sample_alias_scope(filereport: Path | None) -> set[str]:
    """Reconstruct the selected GSM scope independently from the current filereport."""
    if filereport is None or not filereport.is_file():
        return set()
    aliases: set[str] = set()
    with filereport.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            primary = []
            for key in (".uniscflow_resolved_sample_alias", "sample_alias"):
                primary.extend(
                    value.strip()
                    for value in re.split(r"[,;]", row.get(key) or "")
                    if value.strip()
                )
            if primary:
                aliases.update(value.upper() for value in primary)
                continue
            for key in ("secondary_sample_accession", "sample_accession", "sample"):
                for value in re.split(r"[,;]", row.get(key) or ""):
                    value = value.strip()
                    if re.fullmatch(r"GSM\d+", value, flags=re.I):
                        aliases.add(value.upper())
    return aliases


def current_mapper_sample_scope(args: argparse.Namespace) -> set[str]:
    filereport = getattr(args, "filereport", None)
    filereport_scope = filereport_sample_alias_scope(filereport)
    # The selection may name a sample by BioSample / secondary accession (SAMN…, SRS…)
    # when ENA carries no GSM alias for its runs; compare the resolved GSM alias of the
    # same filereport rows, exactly as the platform-inference scope check does.
    requested = canonical_requested_sample_aliases(
        Path(filereport) if filereport else None,
        requested_sample_aliases(getattr(args, "sample_alias", None)),
    )
    if requested:
        if not filereport_scope or not requested.issubset(filereport_scope):
            raise SystemExit(
                "--sample-alias scope is not an exact subset of the current filereport GSM scope"
            )
        return requested
    if not filereport_scope:
        raise SystemExit(
            "sample-platform routing requires a current filereport with structured GSM aliases"
        )
    return filereport_scope


def selected_run_assignment_scope(sample_dir: Path) -> tuple[list[str], list[str]] | None:
    path = sample_dir / "run_read_structure_assignment.tsv"
    if not path.is_file():
        return None
    selected = set()
    excluded = set()
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run = (row.get("run_accession") or "").strip().upper()
            if not run:
                continue
            if str(row.get("selected_for_mapping") or "").strip().lower() == "true":
                selected.add(run)
            else:
                excluded.add(run)
    return sorted(selected), sorted(excluded)


def mapper_row_run_scope(
    sample_dir: Path,
    filereport: Path | None,
    aliases: set[str],
) -> tuple[list[str], list[str]]:
    runs = sample_raw_run_accessions(sample_dir)
    # Runs rescued as submitted BAMs (SRR…__*.bam) are raw inputs too; a sample whose FASTQ
    # runs plus BAM runs cover the filereport scope is in scope, and
    # the mapper's own mixed-input policy then decides what to do with it.
    input_runs = sample_raw_input_run_accessions(sample_dir)
    metadata_runs = filereport_run_accessions_for_aliases(filereport, aliases)
    assignment = selected_run_assignment_scope(sample_dir)
    if assignment is not None:
        selected, excluded = assignment
        if not selected or (metadata_runs and set(selected) | set(excluded) != set(metadata_runs)):
            raise RuntimeError(
                f"{sample_dir}: run-level mapper assignment does not cover the selected filereport scope"
            )
        return selected, excluded
    if runs and metadata_runs and set(input_runs) != set(metadata_runs):
        raise RuntimeError(
            f"{sample_dir}: raw-input SRR scope differs from the selected filereport "
            f"(raw={','.join(input_runs)} metadata={','.join(metadata_runs)})"
        )
    return metadata_runs or runs, []


def sample_has_heterogeneous_run_layout(sample_dir: Path) -> bool:
    runs: dict[str, dict[str, float]] = collections.defaultdict(dict)
    for role in raw_numeric_source_roles(sample_dir):
        for path in source_fastq_files(sample_dir, role):
            run = raw_srr_stem(path)
            median = read_infer.median_read_length(path)
            if run and median is not None:
                runs[run][role] = median
    if len(runs) < 2:
        return False
    if len({tuple(sorted(values)) for values in runs.values()}) > 1:
        return True
    suffixes = {suffix for values in runs.values() for suffix in values}
    return any(len({values[suffix] for values in runs.values() if suffix in values}) > 1 for suffix in suffixes)


def sample_has_mixed_run_chemistry_candidate(sample_dir: Path, aggregate_failure: str) -> bool:
    """True when a multi-run sample failed only on the aggregate whitelist score.

    A per-file inconsistency (short barcode read, stream mismatch) or a single-run
    sample is not a candidate: run-level evaluation could not add anything there.
    """
    if len(sample_raw_run_accessions(sample_dir)) < 2:
        return False
    text = str(aggregate_failure or "")
    if "was inconsistent across FASTQ streams" in text:
        return False
    return "scored" in text and "required >=" in text


def scope_matched_run_level_10x_fallback_for_sample(
    sample: str,
    sample_dir: Path,
    args: argparse.Namespace,
) -> dict | None:
    """Return an auditable run-level trigger without trusting its run calls.

    The mapper re-evaluates every run.  This report entry only preserves the
    inference layer's decision that aggregate sample-level interpretation was
    unsafe, including cases where run suffixes and read lengths look uniform.
    """
    report_path = getattr(args, "platform_inference_json", None)
    report = load_platform_inference_report(report_path)
    if not report:
        return None

    aliases = sample_alias_directory_map(sample_dir.parent)
    route_names = {
        str(sample).strip().upper(),
        sample_dir.name.strip().upper(),
        *{
            source.strip().upper()
            for source, directory in aliases.items()
            if directory == sample_dir.name and source.strip()
        },
    }
    routing = report.get("sample_platform_routing") or {}
    fallback = None
    complete_raw_route = None
    source = ""
    if isinstance(routing, dict) and routing.get("routing_applied"):
        matching_routes = [
            row
            for row in routing.get("routes") or []
            if str(row.get("sample") or "").strip().upper() in route_names
            and normalize_platform(str(row.get("selected_platform") or "")) == "10x"
            and row.get("endpoint") == "automatic_mapping"
        ]
        if len(matching_routes) > 1:
            raise RuntimeError(
                f"{sample_dir}: scope-matched platform report contains multiple automatic 10x routes "
                f"for {sample}"
            )
        if matching_routes:
            fallback = (
                ((matching_routes[0].get("fastq") or {}).get("extra") or {})
                .get("run_level_10x_fallback")
            )
            complete_raw_route = matching_routes[0].get("complete_independent_raw_route") or (
                ((matching_routes[0].get("fastq") or {}).get("extra") or {})
                .get("complete_independent_raw_route")
            )
            source = "sample-platform route"
    else:
        fastq_extra = ((report.get("fastq") or {}).get("extra") or {})
        fallback = fastq_extra.get("run_level_10x_fallback")
        complete_raw_route = fastq_extra.get("complete_independent_raw_route")
        source = "project platform inference"

    if isinstance(complete_raw_route, dict) and not isinstance(fallback, dict):
        raise RuntimeError(
            f"{sample_dir}: scope-matched metadata-free raw route lost its required "
            "run-level 10x evidence"
        )
    if not isinstance(fallback, dict):
        return None
    if isinstance(complete_raw_route, dict):
        fallback = dict(fallback)
        fallback["complete_independent_raw_route"] = complete_raw_route
    if not platform_inference_report_matches_scope(report, args):
        raise RuntimeError(
            f"{sample_dir}: refusing to reuse a run-level 10x decision from an out-of-scope "
            "platform inference report"
        )

    rows = fallback.get("runs") or []
    if not rows or not all(isinstance(row, dict) for row in rows):
        raise RuntimeError(
            f"{sample_dir}: scope-matched {source} has an invalid run-level 10x record"
        )
    report_runs = [
        str(row.get("run_accession") or "").strip().upper()
        for row in rows
    ]
    if any(not run for run in report_runs) or len(set(report_runs)) != len(report_runs):
        raise RuntimeError(
            f"{sample_dir}: scope-matched {source} has missing or duplicate run accessions"
        )
    current_runs = set(sample_raw_run_accessions(sample_dir))
    if not current_runs:
        raise RuntimeError(
            f"{sample_dir}: scope-matched {source} requires run-level validation, but no current "
            "SRR-named FASTQs were found"
        )
    if set(report_runs) != current_runs:
        missing = sorted(current_runs - set(report_runs))
        stale = sorted(set(report_runs) - current_runs)
        if missing or source != "project platform inference":
            raise RuntimeError(
                f"{sample_dir}: scope-matched {source} run set does not match current mapper inputs; "
                f"missing_from_report={','.join(missing) or '-'}; "
                f"absent_from_inputs={','.join(stale) or '-'}"
            )
        # A project-scope run-level record covers every selected run of the project; keep only
        # this sample's runs (every one of them is present in the record) for the mapper.
        fallback = dict(fallback)
        fallback["runs"] = [
            row for row in rows
            if str(row.get("run_accession") or "").strip().upper() in current_runs
        ]
        fallback["project_scope_runs_ignored"] = stale
    if not any(str(row.get("status") or "") == "mappable" for row in rows):
        raise RuntimeError(
            f"{sample_dir}: scope-matched {source} requested automatic mapping but recorded no "
            "mappable run"
        )
    return fallback


def run_source_fastq(sample_dir: Path, run: str, suffix: str) -> Path:
    paths = [
        path
        for path in raw_suffix_fastq_files(sample_dir, suffix)
        if raw_srr_stem(path) == run
    ]
    if len(paths) != 1:
        raise RuntimeError(
            f"{sample_dir}: run-level 10x assignment expected one {run}_{suffix} FASTQ, found {len(paths)}"
        )
    return paths[0]


def run_mapping_signature(selected: dict) -> tuple:
    barcode = primary_barcode_test(selected)
    if barcode is None:
        raise RuntimeError("run-level 10x chemistry did not provide a primary barcode definition")
    chemistry = selected.get("chemistry_def") or {}
    umi_items = [
        item
        for item in chemistry.get("umi", []) or []
        if item.get("read_type") == barcode.get("read_type") and item.get("length") is not None
    ]
    if not umi_items:
        raise RuntimeError("run-level 10x chemistry did not provide a UMI definition on the barcode read")
    umi = umi_items[0]
    return (
        str(selected.get("chemistry") or ""),
        int(barcode.get("offset") or 0),
        int(barcode["length"]),
        str(barcode.get("whitelist") or ""),
        int(umi.get("offset") or 0),
        int(umi["length"]),
    )


def audited_run_chemistry_signature(
    chemistry: str,
    roles: dict,
    selected: dict,
    chemistry_definition_sha256: str = "",
) -> tuple:
    barcode_digests = sorted(
        (
            str(record.get("whitelist") or ""),
            str(record.get("whitelist_normalized_sha256") or ""),
        )
        for key in ("tests", "barcode_tests")
        for record in selected.get(key) or []
        if record.get("whitelist")
    )
    return (
        str(chemistry or selected.get("chemistry") or ""),
        str(
            chemistry_definition_sha256
            or hashlib.sha256(
                json.dumps(
                    selected.get("chemistry_def") or {},
                    sort_keys=True,
                    separators=(",", ":"),
                ).encode()
            ).hexdigest()
        ),
        tuple(sorted((str(key), str(value)) for key, value in roles.items())),
        tuple(sorted(
            (str(key), str(value))
            for key, value in (selected.get("logical_read_map") or {}).items()
        )),
        tuple(barcode_digests),
    )


def evaluate_run_level_10x(
    sample_dir: Path,
    run: str,
    args: argparse.Namespace,
    chemistry_data: dict,
    sample: str | None = None,
) -> dict:
    sample = sample or sample_dir.name
    report = read_infer.build_report(
        sample_dir,
        args.infer_max_files,
        args.infer_max_records,
        None,
        args.min_barcode_match_rate,
        Path(args.cellranger_chemistry_defs),
        Path(args.cellranger_barcodes_dir),
        set(args.cellranger_chemistry or []) or None,
        max(args.infer_max_records, read_infer.CHEMISTRY_RETRY_MAX_RECORDS),
        {run},
        sample_10x_metadata_hint(args, sample),
        forced_10x=forced_10x(args),
    )
    selected = dict(((report.get("cellranger_chemistry") or {}).get("selected") or {}))
    if selected.get("forced_below_threshold"):
        print(f"[WARNING] {sample} {run}: {read_infer.forced_10x_warning(selected)}", file=sys.stderr)
    chemistry_name = str(selected.get("chemistry") or "")
    if not chemistry_name or chemistry_name not in chemistry_data:
        raise RuntimeError(f"{run}: no usable Cell Ranger chemistry definition was selected")
    if is_flex_chemistry(chemistry_name):
        raise RuntimeError(
            f"{run}: 10x Flex/Fixed RNA Profiling chemistry {chemistry_name} requires Cell Ranger multi"
        )
    selected["chemistry_def"] = chemistry_data[chemistry_name]
    selected["pseudo_to_raw_role"] = {
        str(suffix): str(suffix)
        for suffix in (report.get("suffix_stats") or {})
    }
    selected["role_summary"] = "; ".join(
        f"_{suffix}:median={values.get('median', 0):g}"
        for suffix, values in sorted(
            (report.get("suffix_stats") or {}).items(),
            key=lambda item: int(item[0]),
        )
    )
    roles = dict(report.get("roles") or {})
    barcode_suffix = str(roles.get("Read1") or "")
    cdna_suffix = str(roles.get("Read2") or "")
    if not barcode_suffix or not cdna_suffix or barcode_suffix == "NULL" or cdna_suffix == "NULL":
        raise RuntimeError(f"{run}: chemistry inference did not identify both barcode and cDNA streams")
    transcript_audit = dict(report.get("transcript_read_audit") or {})
    if transcript_audit.get("status") == "index_only":
        raise RuntimeError(
            f"{run}: refusing to reuse index-only suffix _{cdna_suffix} as a transcript read; "
            "automatic mapping requires a distinct transcript-read candidate"
        )
    barcode_path = run_source_fastq(sample_dir, run, barcode_suffix)
    cdna_path = run_source_fastq(sample_dir, run, cdna_suffix)
    validate_paired_fastq_streams(
        barcode_path,
        cdna_path,
        f"{sample_dir}: run-level 10x inference for {run}",
    )
    validate_fastq_record_shapes(
        [barcode_path, cdna_path],
        f"{sample_dir}: run-level 10x selected source FASTQs for {run}",
    )
    return {
        "run_accession": run,
        "status": "mappable",
        "selected": selected,
        "signature": run_mapping_signature(selected),
        "roles": roles,
        "barcode_path": barcode_path,
        "cdna_path": cdna_path,
        "reason": "; ".join(report.get("reasons") or []),
    }


RUN_ASSIGNMENT_FIELDS = [
    "sample",
    "run_accession",
    "status",
    "selected_for_mapping",
    "chemistry",
    "chemistry_score",
    "chemistry_min_match_rate",
    "index1",
    "index2",
    "Read1",
    "Read2",
    "barcode_whitelist",
    "cell_barcode_start",
    "cell_barcode_length",
    "umi_start",
    "umi_length",
    "reason",
]


def run_assignment_manifest_row(sample: str, row: dict, selected_for_mapping: bool) -> dict[str, object]:
    selected = row.get("selected") or {}
    roles = row.get("roles") or {}
    barcode = primary_barcode_test(selected) if selected else None
    chemistry = selected.get("chemistry_def") or {}
    umi_items = [
        item
        for item in chemistry.get("umi", []) or []
        if barcode and item.get("read_type") == barcode.get("read_type") and item.get("length") is not None
    ]
    umi = umi_items[0] if umi_items else {}
    return {
        "sample": sample,
        "run_accession": row.get("run_accession", ""),
        "status": row.get("status", "unmappable"),
        "selected_for_mapping": "true" if selected_for_mapping else "false",
        "chemistry": selected.get("chemistry", ""),
        "chemistry_score": selected.get("score", ""),
        "chemistry_min_match_rate": selected.get("min_match_rate", ""),
        "index1": roles.get("index1", ""),
        "index2": roles.get("index2", ""),
        "Read1": roles.get("Read1", ""),
        "Read2": roles.get("Read2", ""),
        "barcode_whitelist": barcode.get("whitelist", "") if barcode else "",
        "cell_barcode_start": int(barcode.get("offset") or 0) + 1 if barcode else "",
        "cell_barcode_length": barcode.get("length", "") if barcode else "",
        "umi_start": int(umi.get("offset") or 0) + 1 if umi else "",
        "umi_length": umi.get("length", "") if umi else "",
        "reason": row.get("reason", ""),
    }


def write_run_assignment_manifest(path: Path, rows: list[dict[str, object]]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUN_ASSIGNMENT_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def prepare_run_level_10x_fastqs(
    sample: str,
    sample_dir: Path,
    mapper_dir: Path,
    profile: dict,
    args: argparse.Namespace,
    out_root: Path,
    fallback_trigger: str,
    *,
    aggregate_failure: str | None = None,
    complete_raw_route: dict | None = None,
    feature_barcode_runs: dict | None = None,
    vdj_runs: dict | None = None,
) -> tuple[Path, dict, str]:
    chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
    run_rows = []
    for run in sample_raw_run_accessions(sample_dir):
        try:
            run_rows.append(evaluate_run_level_10x(sample_dir, run, args, chemistry_data, sample))
        except Exception as exc:
            run_rows.append(
                {
                    "run_accession": run,
                    "status": "unmappable",
                    "selected": {},
                    "roles": {},
                    "reason": str(exc),
                }
            )

    feature_barcode_runs = dict(feature_barcode_runs or {})
    for row in run_rows:
        if row.get("status") != "mappable":
            continue
        run = str(row["run_accession"])
        if run not in feature_barcode_runs:
            if not row.get("cdna_path"):
                continue
            evidence = feature_barcode_file_evidence(Path(row["cdna_path"]), args, f"{sample} {run}")
            if evidence is None:
                continue
            feature_barcode_runs[run] = [evidence]
        row["status"] = "feature_barcode_library"
        row["reason"] = (
            "feature-barcode construct in the cDNA read, not gene expression: "
            + feature_barcode_evidence_text(feature_barcode_runs[run][0])
        )
    vdj_runs = dict(vdj_runs or {})
    for row in run_rows:
        run = str(row.get("run_accession") or "")
        if row.get("status") == "mappable" and run in vdj_runs:
            row["status"] = "vdj_library"
            row["reason"] = "V(D)J library in the cDNA read, not gene expression: " + vdj_run_evidence_text(vdj_runs[run])
    # Runs whose barcode read passes only a translated -CS1 whitelist are Capture Sequence feature-barcode
    # libraries; a sample made only of such runs (with or without construct-detected ones) is a
    # feature-barcode sample, not a GEX sample without mappable runs.
    capture_runs = {
        str(row["run_accession"]): str(row.get("reason") or "")
        for row in run_rows
        if row.get("status") == "unmappable"
        and str(row.get("reason") or "").startswith("feature_barcode_capture_library")
    }
    if capture_runs and all(
        row.get("status") == "feature_barcode_library" or str(row["run_accession"]) in capture_runs
        for row in run_rows
    ):
        raise NonGexLibraryDetected(
            "feature_barcode",
            f"{sample}: every run is a feature-barcode library, not gene expression ("
            + "; ".join(f"{row['run_accession']}: {row['reason']}" for row in run_rows)
            + ")",
            {"runs": feature_barcode_runs, "capture_sequence_runs": capture_runs},
        )
    if run_rows and all(row.get("status") == "feature_barcode_library" for row in run_rows):
        raise NonGexLibraryDetected(
            "feature_barcode",
            f"{sample}: every run is a feature-barcode construct, not gene expression ("
            + "; ".join(f"{row['run_accession']}: {row['reason']}" for row in run_rows)
            + ")",
            {"runs": feature_barcode_runs},
        )
    if run_rows and all(
        row.get("status") in {"feature_barcode_library", "vdj_library"}
        or str(row["run_accession"]) in capture_runs
        for row in run_rows
    ):
        raise NonGexLibraryDetected(
            "vdj",
            f"{sample}: no run is gene expression ("
            + "; ".join(f"{row['run_accession']}: {row['reason']}" for row in run_rows)
            + ")",
            {"runs": {**feature_barcode_runs, **vdj_runs}, "capture_sequence_runs": capture_runs},
        )

    mappable = [row for row in run_rows if row.get("status") == "mappable"]
    if not mappable:
        aggregate_detail = (
            f"; aggregate_failure={aggregate_failure}"
            if aggregate_failure
            else ""
        )
        raise RuntimeError(
            f"{sample_dir}: run-level 10x fallback found no mappable runs; "
            f"trigger={fallback_trigger}{aggregate_detail}"
        )

    groups: dict[tuple, list[dict]] = collections.defaultdict(list)
    for row in mappable:
        groups[row["signature"]].append(row)
    ranked = sorted(groups.values(), key=lambda rows: (-len(rows), str(rows[0]["signature"])))
    if len(ranked) > 1 and len(ranked[0]) == len(ranked[1]):
        raise RuntimeError(
            f"{sample_dir}: run-level 10x fallback found equally represented incompatible chemistries; "
            "automatic partial selection is unsafe"
        )
    selected_rows = ranked[0]
    selected_runs = {str(row["run_accession"]) for row in selected_rows}
    if complete_raw_route:
        expected_runs = {
            str(value).strip().upper()
            for value in complete_raw_route.get("expected_runs") or []
            if str(value).strip()
        }
        current_runs = {
            str(row.get("run_accession") or "").strip().upper()
            for row in run_rows
            if str(row.get("run_accession") or "").strip()
        }
        expected_evidence = {
            str(record.get("run_accession") or "").strip().upper(): record
            for record in complete_raw_route.get("run_chemistry_evidence") or []
            if str(record.get("run_accession") or "").strip()
        }
        current_evidence = {
            str(row.get("run_accession") or "").strip().upper(): row
            for row in run_rows
            if str(row.get("run_accession") or "").strip()
        }
        evidence_matches = bool(expected_evidence) and set(expected_evidence) == current_runs
        if evidence_matches:
            for run in sorted(current_runs):
                expected_record = expected_evidence[run]
                current_record = current_evidence[run]
                if audited_run_chemistry_signature(
                    str(expected_record.get("chemistry") or ""),
                    dict(expected_record.get("roles") or {}),
                    dict(expected_record.get("selected") or {}),
                    str(expected_record.get("chemistry_definition_sha256") or ""),
                ) != audited_run_chemistry_signature(
                    str((current_record.get("selected") or {}).get("chemistry") or ""),
                    dict(current_record.get("roles") or {}),
                    dict(current_record.get("selected") or {}),
                ):
                    evidence_matches = False
                    break
        if (
            complete_raw_route.get("status") != "complete"
            or complete_raw_route.get("route_source") != "per_run_10x_whitelist"
            or not expected_runs
            or current_runs != expected_runs
            or {value.upper() for value in selected_runs} != expected_runs
            or len(selected_rows) != len(run_rows)
            or not evidence_matches
        ):
            raise RuntimeError(
                f"{sample_dir}: metadata-missing raw route no longer has exact all-run "
                "10x chemistry coverage; partial mapper selection is forbidden"
            )
    for row in mappable:
        if str(row["run_accession"]) not in selected_runs:
            row["status"] = "conflicting_chemistry"
            row["reason"] = "mapping signature conflicts with the dominant compatible run group"

    canonical_dir = mapper_dir / "fastqs"
    reset_directory(canonical_dir)
    canonical_rows = []
    for lane_number, row in enumerate(sorted(selected_rows, key=lambda value: str(value["run_accession"])), start=1):
        run = str(row["run_accession"])
        lane = f"L{lane_number:03d}"
        for canonical_role, source_key, source_path_key in (
            ("R1", "Read1", "barcode_path"),
            ("R2", "Read2", "cdna_path"),
        ):
            source = Path(row[source_path_key])
            destination = canonical_dir / f"{sample}_S1_{lane}_{canonical_role}_001.fastq.gz"
            replace_symlink(source, destination)
            canonical_rows.append(
                {
                    "canonical_role": canonical_role,
                    "lane": lane,
                    "run_accession": run,
                    "canonical_path": str(destination),
                    "source_role": str((row.get("roles") or {}).get(source_key) or ""),
                    "source_path": str(source),
                }
            )
    write_canonical_fastq_manifest(canonical_dir / "canonical_fastqs.tsv", canonical_rows)

    manifest_rows = [
        run_assignment_manifest_row(sample, row, str(row.get("run_accession")) in selected_runs)
        for row in run_rows
    ]
    write_run_assignment_manifest(mapper_dir / "run_read_structure_assignment.tsv", manifest_rows)
    write_run_assignment_manifest(sample_dir / "run_read_structure_assignment.tsv", manifest_rows)

    representative = selected_rows[0]["selected"]
    strand_alternatives = tenx_strand_alternatives(
        str(representative.get("chemistry") or ""),
        representative.get("chemistry_def") or {},
        chemistry_data,
    )
    if strand_alternatives:
        representative = resolve_tenx_strand_ambiguity(
            sample,
            dict(representative, strand_alternatives=strand_alternatives),
            fastq_files(canonical_dir, "R2"),
            args,
        )
    representative = tenx_library_probe(sample, representative, fastq_files(canonical_dir, "R2"), args)
    raise_if_vdj_library(sample, representative, args, sample_dir, {str(run).upper() for run in selected_runs})
    sample_profile = sample_profile_from_10x_selection(profile, representative, args, out_root)
    inference_details = sample_profile.setdefault("sample_level_10x_inference", {})
    inference_details.update(
        {
            "mode": "run_level_fallback",
            "raw_barcode_role": "run-specific",
            "raw_cdna_role": "run-specific",
            "selected_runs": sorted(selected_runs),
            "total_runs": len(run_rows),
        }
    )
    unresolved = [row for row in run_rows if str(row.get("run_accession")) not in selected_runs]
    resolved_label = (
        "mixed_run_chemistry_resolved"
        if "per-run chemistry evaluation" in str(fallback_trigger)
        else "heterogeneous_run_layout_resolved"
    )
    warnings = [
        f"{resolved_label}: {sample} used run-level 10x inference and jointly mapped "
        f"{len(selected_rows)}/{len(run_rows)} compatible runs"
    ]
    if unresolved:
        warnings.append(
            f"partial_run_coverage: {sample} retained but excluded {len(unresolved)} run(s): "
            + ", ".join(
                f"{row.get('run_accession')} ({row.get('reason')})"
                for row in unresolved
            )
        )
    forced_rows = [row for row in selected_rows if (row.get("selected") or {}).get("forced_below_threshold")]
    forced_note = (
        f"--force-platform 10x: {len(forced_rows)} run(s) mapped below --min-barcode-match-rate "
        f"{float(args.min_barcode_match_rate):.1%}: "
        + ", ".join(
            f"{row.get('run_accession')} ({row['selected'].get('chemistry')}, whitelist score "
            f"{float(row['selected'].get('score') or 0.0):.1%})"
            for row in forced_rows
        )
        if forced_rows else ""
    )
    if forced_note:
        warnings.append(forced_note)
    sample_profile["input_warnings"] = list(
        dict.fromkeys([str(value) for value in sample_profile.get("input_warnings") or []] + warnings)
    )
    inference_payload = {
        "sample": sample,
        "source_fastq_dir": str(sample_dir),
        "canonical_fastq_dir": str(canonical_dir),
        "mode": "run_level_fallback",
        "fallback_trigger": fallback_trigger,
        "selected_runs": sorted(selected_runs),
        "runs": manifest_rows,
        "profile_overrides": inference_details,
        "input_warnings": warnings,
    }
    if aggregate_failure:
        inference_payload["aggregate_failure"] = aggregate_failure
    write_json(mapper_dir / "sample_level_10x_inference.json", inference_payload)
    return canonical_dir, sample_profile, warnings[0] + (f"; {forced_note}" if forced_note else "")


def prepare_sample_level_10x_fastqs(
    sample: str,
    sample_dir: Path,
    mapper_dir: Path,
    profile: dict,
    args: argparse.Namespace,
    out_root: Path,
) -> tuple[Path, dict, str]:
    report_fallback = scope_matched_run_level_10x_fallback_for_sample(
        sample,
        sample_dir,
        args,
    )
    if report_fallback is not None:
        return prepare_run_level_10x_fastqs(
            sample,
            sample_dir,
            mapper_dir,
            profile,
            args,
            out_root,
            "scope-matched platform inference selected run-level 10x validation",
            complete_raw_route=report_fallback.get("complete_independent_raw_route"),
        )

    diagnostics: dict = {}
    try:
        selected, reason = evaluate_sample_10x_chemistry(sample_dir, args, sample, diagnostics=diagnostics)
    except (RuntimeError, ValueError) as exc:
        selected, reason = None, str(exc)
    if selected is None:
        if sample_has_heterogeneous_run_layout(sample_dir):
            return prepare_run_level_10x_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
                "aggregate sample-level 10x inference failed for heterogeneous run layouts",
                aggregate_failure=reason,
            )
        if sample_has_mixed_run_chemistry_candidate(sample_dir, reason):
            # 3' v3 runs and a Multiome (ARC-v1) GEX run can be deposited under one GSM
            # with identical suffix layouts, so the aggregate whitelist score (e.g. 64 %)
            # falls below the threshold although every run is a clean 10x library.
            # Re-evaluate per run: the dominant compatible run group is
            # mapped and the discordant run(s) are recorded as excluded (partial run
            # coverage) instead of refusing the whole sample.
            return prepare_run_level_10x_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
                "aggregate sample-level 10x inference failed for a multi-run sample; "
                "per-run chemistry evaluation",
                aggregate_failure=reason,
            )
        if str(reason or "").startswith("feature_barcode_capture_library"):
            # The aggregate is dominated by Capture Sequence feature-barcode reads.  Per run, any
            # whitelist-validated GEX run is still mapped, and a sample whose every run is a
            # feature-barcode library is recorded as one instead of failing.
            return prepare_run_level_10x_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
                "aggregate sample-level 10x inference found a Capture Sequence feature-barcode library; "
                "per-run chemistry evaluation",
                aggregate_failure=reason,
            )
        if forced_10x(args) and diagnostics.get("below_threshold"):
            selected, reason = forced_10x_sample_chemistry(sample_dir, args, sample)
        if selected is None:
            raise RuntimeError(reason)
    if is_flex_chemistry(str(selected.get("chemistry") or "")):
        write_json(
            mapper_dir / "sample_level_10x_inference.json",
            {
                "sample": sample,
                "source_fastq_dir": str(sample_dir),
                "routing_platform": "10x_flex",
                "selected": {
                    key: value
                    for key, value in selected.items()
                    if key not in {"chemistry_def"}
                },
                "halt_reason": (
                    "10x Flex/Fixed RNA Profiling requires Cell Ranger multi with a matching probe set "
                    "and sample/probe-barcode configuration; STARsolo command was not generated"
                ),
            },
        )
        raise RuntimeError(
            f"{sample_dir}: 10x Flex/Fixed RNA Profiling chemistry {selected.get('chemistry')} detected; "
            "Cell Ranger multi with a matching probe set and sample/probe-barcode configuration is required; "
            "STARsolo command was not generated"
        )

    feature = feature_barcode_runs_in_sample(sample, sample_dir, selected, args)
    if feature["runs"]:
        detail = "; ".join(
            f"{run}: {feature_barcode_evidence_text(items[0])}" for run, items in feature["evidence"].items()
        )
        if feature["all_runs"]:
            raise NonGexLibraryDetected(
                "feature_barcode",
                f"{sample}: every cDNA read file is a feature-barcode construct, not gene expression ({detail})",
                {"runs": feature["evidence"]},
            )
        if feature["splittable"]:
            # MULTI-seq or antibody-barcode runs deposited under the GEX sample carry the
            # same cell barcodes, so they pass every barcode test; only the per-run route can leave them out.
            return prepare_run_level_10x_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
                "feature-barcode run(s) found in a GEX sample by read content",
                feature_barcode_runs=feature["evidence"],
            )
        warning = (
            f"feature_barcode_files_kept: {sample} holds feature-barcode cDNA files that cannot be told apart by run "
            f"({detail}); they stay in the GEX input and will not map"
        )
        print(f"[WARNING] {warning}", file=sys.stderr)
        selected["input_warnings"] = list(selected.get("input_warnings") or []) + [warning]

    vdj = vdj_runs_in_sample(sample, sample_dir, selected, args)
    if vdj["runs"]:
        detail = "; ".join(f"{run}: {vdj_run_evidence_text(item)}" for run, item in vdj["evidence"].items())
        if vdj["all_runs"]:
            raise NonGexLibraryDetected(
                "vdj",
                f"{sample}: every run is a V(D)J library, not gene expression ({detail})",
                {"runs": vdj["evidence"]},
            )
        if vdj["splittable"]:
            return prepare_run_level_10x_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
                "V(D)J run(s) found in a GEX sample by read content",
                vdj_runs=vdj["evidence"],
            )
        warning = (
            f"vdj_files_kept: {sample} holds V(D)J cDNA files that cannot be told apart by run ({detail}); they stay in "
            "the GEX input"
        )
        print(f"[WARNING] {warning}", file=sys.stderr)
        selected["input_warnings"] = list(selected.get("input_warnings") or []) + [warning]

    canonical_dir = create_10x_canonical_fastq_links(sample, sample_dir, mapper_dir, selected)
    if selected.get("strand_alternatives"):
        selected = resolve_tenx_strand_ambiguity(sample, selected, fastq_files(canonical_dir, "R2"), args)
    selected = tenx_library_probe(sample, selected, fastq_files(canonical_dir, "R2"), args)
    raise_if_vdj_library(sample, selected, args, sample_dir)
    sample_profile = sample_profile_from_10x_selection(profile, selected, args, out_root)
    write_json(
        mapper_dir / "sample_level_10x_inference.json",
        {
            "sample": sample,
            "source_fastq_dir": str(sample_dir),
            "canonical_fastq_dir": str(canonical_dir),
            "selected": {
                key: value
                for key, value in selected.items()
                if key not in {"chemistry_def"}
            },
            "profile_overrides": sample_profile.get("sample_level_10x_inference", {}),
        },
    )
    return canonical_dir, sample_profile, reason


def prepare_canonical_mapper_fastqs(
    sample: str,
    sample_dir: Path,
    mapper_dir: Path,
    profile: dict,
    args: argparse.Namespace,
    out_root: Path,
) -> tuple[Path, dict, str]:
    sample_profile = copy.deepcopy(profile)
    warnings = load_sample_read_structure_warnings(sample_dir)
    if warnings:
        sample_profile["input_warnings"] = list(
            dict.fromkeys(
                [str(value) for value in sample_profile.get("input_warnings") or [] if str(value).strip()]
                + warnings
            )
        )

    if sample_profile.get("name") == "10x" and args.cellranger_chemistry_defs and args.cellranger_barcodes_dir:
        return prepare_sample_level_10x_fastqs(
            sample,
            sample_dir,
            mapper_dir,
            sample_profile,
            args,
            out_root,
        )

    require_r2 = str(sample_profile.get("family") or "").startswith("droplet_umi_")
    assignment = load_sample_read_structure_assignment(sample_dir)
    assignment_from_report = False
    if not assignment:
        assignment = scope_validated_droplet_assignment(sample, sample_dir, sample_profile, args)
        assignment_from_report = bool(assignment)
    if assignment:
        if sample_profile.get("name") == "10x":
            validate_10x_assignment_transcript_source(sample_dir, assignment)
        profile_validated_roles, profile_warnings = profile_defined_droplet_validation_for_sample(
            sample_profile,
            args,
            sample_dir,
            assignment,
        )
        trimmed_roles = paired_trimmed_smartseq_validation_for_sample(sample_profile, args, sample_dir, assignment)
        profile_validated_roles |= trimmed_roles
        if profile_warnings:
            sample_profile["input_warnings"] = list(
                dict.fromkeys(
                    [str(value) for value in sample_profile.get("input_warnings") or [] if str(value).strip()]
                    + profile_warnings
                )
            )
        canonical_dir, reason = create_assignment_canonical_fastqs(
            sample,
            sample_dir,
            mapper_dir / "fastqs",
            assignment,
            require_r2=require_r2,
            profile_validated_roles=profile_validated_roles,
            reviewed_full_length=forced_smartseq2(sample_profile, args),
        )
        if sample_profile.get("name") == "10x":
            validate_10x_canonical_transcript_sources(canonical_dir)
        if assignment_from_report:
            reason = "canonical FASTQ links from scope-matched profile-defined droplet roles: R1,R2"
        if trimmed_roles:
            reason += "; reused scope-matched paired trimmed Smart-seq prefix validation"
        elif profile_validated_roles:
            reason += "; reused scope-matched profile-defined droplet run validation"
        if warnings:
            reason += "; " + "; ".join(warnings)
        return canonical_dir, sample_profile, reason

    canonical_dir, reason = create_existing_role_canonical_fastqs(
        sample,
        sample_dir,
        mapper_dir / "fastqs",
        require_r2=require_r2,
    )
    if sample_profile.get("name") == "10x":
        validate_10x_canonical_transcript_sources(canonical_dir)
    if warnings:
        reason += "; " + "; ".join(warnings)
    return canonical_dir, sample_profile, reason


def canonical_fastq_roles(canonical_dir: Path) -> set[str]:
    manifest = canonical_dir / "canonical_fastqs.tsv"
    if not manifest.exists():
        return set()
    with manifest.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {(row.get("canonical_role") or "").strip() for row in reader if row.get("canonical_role")}


def prepare_manual_review_inputs(
    sample: str,
    sample_dir: Path,
    mapper_dir: Path,
    profile: dict,
    args: argparse.Namespace,
    out_root: Path,
    has_fastq: bool,
    has_bam: bool,
) -> tuple[dict, str]:
    notes = []
    review_profile = profile

    if has_fastq:
        try:
            canonical_dir, review_profile, reason = prepare_canonical_mapper_fastqs(
                sample,
                sample_dir,
                mapper_dir,
                profile,
                args,
                out_root,
            )
            roles = canonical_fastq_roles(canonical_dir)
            if roles:
                notes.append(f"{reason}; directory={canonical_dir}")
            else:
                source_dir, source_reason = create_source_role_fastq_links(sample, sample_dir, mapper_dir / "fastqs" / "source")
                notes.append(
                    "canonical R1/R2/I1/I2 assignment is not available; "
                    f"{source_reason}; directory={source_dir}"
                )
        except (RuntimeError, SystemExit) as exc:
            source_dir, source_reason = create_source_role_fastq_links(sample, sample_dir, mapper_dir / "fastqs" / "source")
            notes.append(
                "canonical R1/R2/I1/I2 assignment could not be prepared safely "
                f"({exc}); {source_reason}; directory={source_dir}"
            )

    if has_bam:
        notes.append("BAM inputs are preserved in the source sample directory; no FASTQ symlink layer was generated for BAM input.")

    if not notes:
        notes.append("No FASTQ or BAM input files were available to organize for manual review.")

    return review_profile, " ".join(notes)


def first_existing_column(fieldnames: list[str], candidates: list[str]) -> str | None:
    by_lower = {name.lower(): name for name in fieldnames}
    for candidate in candidates:
        if candidate.lower() in by_lower:
            return by_lower[candidate.lower()]
    return None


def load_sample_map(path: Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    if not path.exists():
        raise SystemExit(f"--sample-map-tsv does not exist: {path}")

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        gsm_col = first_existing_column(fieldnames, ["gsm_accession", "gsm", "sample_alias", "geo_accession"])
        sample_col = first_existing_column(fieldnames, ["sample_id", "biological_sample", "sample_name", "group_id", "sample"])
        cell_col = first_existing_column(fieldnames, ["cell_id", "well_id", "well", "cell", "library_id"])
        condition_col = first_existing_column(fieldnames, ["condition", "treatment", "group"])
        unit_col = first_existing_column(fieldnames, ["cell_unit"])

        if not gsm_col:
            raise SystemExit(
                "--sample-map-tsv requires a GSM column named one of: "
                "gsm_accession, gsm, sample_alias, geo_accession"
            )
        if not sample_col:
            raise SystemExit(
                "--sample-map-tsv requires a sample group column named one of: "
                "sample_id, biological_sample, sample_name, group_id, sample"
            )

        mapping: dict[str, dict[str, str]] = {}
        sample_safe_names: dict[str, str] = {}
        cell_safe_names: dict[tuple[str, str], str] = {}
        for row_number, row in enumerate(reader, start=2):
            gsm = (row.get(gsm_col) or "").strip()
            sample_id = (row.get(sample_col) or "").strip()
            if not gsm or not sample_id:
                raise SystemExit(f"--sample-map-tsv row {row_number} has empty {gsm_col} or {sample_col}")
            if gsm in mapping:
                raise SystemExit(f"--sample-map-tsv contains duplicate GSM/sample_alias: {gsm}")
            cell_id = (row.get(cell_col) or "").strip() if cell_col else ""
            cell_unit = (row.get(unit_col) or "").strip().lower() if unit_col else ""
            if cell_unit and cell_unit not in smartseq_granularity.REVIEWED_CELL_UNITS:
                raise SystemExit(
                    f"--sample-map-tsv row {row_number}: cell_unit must be 'gsm' (the GSM is one cell) or 'run' "
                    f"(each run of the GSM is one cell), not {cell_unit!r}"
                )
            sample_dir_name = safe_path_part(sample_id)
            prior_sample = sample_safe_names.get(sample_dir_name)
            if prior_sample is not None and prior_sample != sample_id:
                raise SystemExit(
                    "--sample-map-tsv sample names collide after path sanitization: "
                    f"{prior_sample!r} and {sample_id!r} both become {sample_dir_name!r}"
                )
            sample_safe_names[sample_dir_name] = sample_id
            resolved_cell_id = cell_id or gsm
            cell_dir_name = safe_path_part(resolved_cell_id)
            cell_key = (sample_id, cell_dir_name)
            prior_cell = cell_safe_names.get(cell_key)
            if prior_cell is not None and prior_cell != resolved_cell_id:
                raise SystemExit(
                    "--sample-map-tsv cell names collide after path sanitization within sample "
                    f"{sample_id!r}: {prior_cell!r} and {resolved_cell_id!r} both become {cell_dir_name!r}"
                )
            cell_safe_names[cell_key] = resolved_cell_id
            mapping[gsm] = {
                "gsm_accession": gsm,
                "sample_id": sample_id,
                "cell_id": resolved_cell_id,
                "cell_unit": cell_unit,
                "condition": (row.get(condition_col) or "").strip() if condition_col else "",
                "sample_dir_name": sample_dir_name,
                "cell_dir_name": cell_dir_name,
            }
    return mapping


def sample_layout(out_root: Path, sample: str, sample_map: dict[str, dict[str, str]], target: str) -> tuple[str, Path, dict[str, str]]:
    if sample not in sample_map:
        safe_sample = safe_path_part(sample)
        return safe_sample, out_root / safe_sample / "mapper_inputs" / target, {
            "sample_id": sample,
            "cell_id": sample,
            "sample_group_dir": "",
        }

    entry = sample_map[sample]
    sample_group_dir = out_root / entry["sample_dir_name"]
    cell_root = sample_group_dir / entry["cell_dir_name"]
    metadata = {
        "sample_id": entry["sample_id"],
        "cell_id": entry["cell_id"],
        "sample_group_dir": str(sample_group_dir),
        "condition": entry.get("condition", ""),
    }
    return entry["cell_dir_name"], cell_root / "mapper_inputs" / target, metadata


def write_sample_group_manifests(out_root: Path, rows: list[dict[str, str]]) -> None:
    grouped_rows = [row for row in rows if row.get("sample_group_dir")]
    if not grouped_rows:
        return

    fieldnames = [
        "project_id",
        "sample_id",
        "cell_id",
        "gsm_accession",
        "condition",
        "platform",
        "target",
        "fastq_dir",
        "mapper_input_dir",
        "mapper_output_dir",
        "status",
    ]
    project_manifest = out_root / "sample_groups.tsv"
    with project_manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(grouped_rows)

    by_sample: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    by_sample_dir: dict[str, str] = {}
    for row in grouped_rows:
        by_sample[row["sample_id"]].append(row)
        by_sample_dir[row["sample_id"]] = row["sample_group_dir"]

    for sample_id, sample_rows in sorted(by_sample.items()):
        sample_dir = Path(by_sample_dir[sample_id])
        sample_dir.mkdir(parents=True, exist_ok=True)
        with (sample_dir / "sample_map.tsv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(sample_rows)
        (sample_dir / "README.txt").write_text(
            "UniScFlow sample group directory.\n"
            "Each row in sample_map.tsv represents one GSM/well/cell assigned to this biological sample.\n"
            "For Smart-seq2/full-length data with a sample map, UniScFlow combines child FASTQs in a "
            "sample-level STARsolo SmartSeq manifest while preserving cell identity.\n"
        )


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def valid_starsolo_whitelist(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size <= 0:
        return False
    try:
        inspected = read_infer.inspect_barcode_whitelist(path)
    except (OSError, UnicodeError, ValueError):
        return False
    return inspected["column_count"] == 1


def prepare_starsolo_whitelist(
    path: str | None,
    out_root: Path,
    *,
    expected_normalized_sha256: str | None = None,
) -> str | None:
    if not path or path == "None":
        return path
    source = Path(path)
    source_info = read_infer.inspect_barcode_whitelist(source)
    if (
        expected_normalized_sha256
        and source_info["normalized_sha256"] != expected_normalized_sha256
    ):
        raise RuntimeError(
            f"whitelist content no longer matches inference digest: {source}"
        )
    column_count = int(source_info["column_count"])
    whitelist_dir = out_root / "_whitelists"
    whitelist_dir.mkdir(parents=True, exist_ok=True)
    output_name = source.name[:-3] if source.name.endswith(".gz") else source.stem
    source_digest = sha256_path(source)
    output = whitelist_dir / f"{output_name}.{source_digest[:16]}"
    if valid_starsolo_whitelist(output):
        cached_info = read_infer.inspect_barcode_whitelist(output)
        if (
            cached_info["row_count"] == source_info["row_count"]
            and cached_info["normalized_sha256"] == source_info["normalized_sha256"]
            and (
                not expected_normalized_sha256
                or cached_info["normalized_sha256"] == expected_normalized_sha256
            )
        ):
            return str(output)

    temporary: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            "w",
            encoding="utf-8",
            dir=whitelist_dir,
            prefix=f".{output.name}.",
            suffix=".tmp",
            delete=False,
        ) as writer:
            temporary = Path(writer.name)
            for _line_number, columns in read_infer.iter_barcode_whitelist_columns(source):
                # Cell Ranger translation tables store the sequenced/raw barcode
                # first. STARsolo must match that input sequence, not column two.
                writer.write(columns[0] + "\n")
        if not valid_starsolo_whitelist(temporary):
            raise RuntimeError(f"STARsolo whitelist is empty or malformed after normalization: {source}")
        temporary_info = read_infer.inspect_barcode_whitelist(temporary)
        if (
            expected_normalized_sha256
            and temporary_info["normalized_sha256"] != expected_normalized_sha256
        ):
            raise RuntimeError(
                f"whitelist changed while being frozen for STARsolo: {source}"
            )
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return str(output)


def script_header() -> str:
    return "#!/usr/bin/env bash\nset -euo pipefail\n\n"


def star_open_file_limit_block() -> str:
    return (
        "UNISCFLOW_OPEN_FILE_LIMIT=\"${UNISCFLOW_OPEN_FILE_LIMIT:-65536}\"\n"
        "current_open_file_limit=\"$(ulimit -n)\"\n"
        "if [ \"$current_open_file_limit\" != unlimited ] && "
        "[ \"$current_open_file_limit\" -lt \"$UNISCFLOW_OPEN_FILE_LIMIT\" ]; then\n"
        "  ulimit -n \"$UNISCFLOW_OPEN_FILE_LIMIT\" 2>/dev/null || true\n"
        "fi\n"
        "current_open_file_limit=\"$(ulimit -n)\"\n"
        "if [ \"$current_open_file_limit\" != unlimited ] && [ \"$current_open_file_limit\" -lt 4096 ]; then\n"
        "  echo \"[uniscflow] WARNING: open-file limit is $current_open_file_limit; "
        "STAR BAM sorting may fail. Run 'ulimit -n 65536' before mapping if your system permits it.\" >&2\n"
        "else\n"
        "  echo \"[uniscflow] open-file limit: $current_open_file_limit\"\n"
        "fi\n\n"
    )


def star_index_lock_block(star_index: str | Path) -> str:
    index = Path(str(star_index))
    lock_path = index.parent / f".{index.name}.uniscflow-build.lock"
    quoted = shlex.quote(str(lock_path))
    return (
        f"if [ -r {quoted} ]; then\n"
        f"  exec 9<{quoted}\n"
        "  flock -s 9\n"
        f"  echo {shlex.quote(f'[uniscflow] acquired shared STAR index lock: {lock_path}')}\n"
        "else\n"
        f"  echo {shlex.quote(f'[uniscflow] WARNING: STAR index lock sidecar is absent; proceeding with the existing read-only index: {lock_path}')} >&2\n"
        "fi\n\n"
    )


def require_command_block(*commands: str) -> str:
    lines = []
    for command in commands:
        quoted = shlex.quote(command)
        lines.append(
            f"command -v {quoted} >/dev/null 2>&1 || "
            f"{{ echo '[uniscflow] ERROR: required command not found: {command}' >&2; exit 127; }}"
        )
    return "\n".join(lines) + "\n\n"


def reset_output_dir_block(out_dir: Path) -> str:
    quoted = shlex.quote(str(out_dir))
    return f"rm -rf -- {quoted}\nmkdir -p {quoted}\n\n"


def env_executable(name: str) -> str:
    candidate = Path(sys.executable).parent / name
    if candidate.exists():
        return str(candidate)
    return shutil.which(name) or name


def mapper_writes_bam(args: argparse.Namespace, target: str) -> bool:
    if args.bam_policy == "with_bam":
        return True
    if args.bam_policy == "no_bam":
        return False
    return target == "star_featurecounts"


def mapper_keeps_bam(args: argparse.Namespace) -> bool:
    return args.bam_policy == "with_bam"


def cellranger_script(sample: str, sample_dir: Path, out_dir: Path, args: argparse.Namespace) -> str:
    transcriptome = args.cellranger_transcriptome or args.transcriptome or "/path/to/cellranger_reference"
    localcores = args.localcores or args.threads
    localmem = args.localmem or 128
    command = (
        script_header()
        + require_command_block("cellranger")
        + reset_output_dir_block(out_dir)
        + f"cd {shlex.quote(str(out_dir))}\n"
        + "cellranger count \\\n"
        + f"  --id={shlex.quote(sample + '_output')} \\\n"
        + f"  --transcriptome={shlex.quote(str(transcriptome))} \\\n"
        + f"  --fastqs={shlex.quote(str(sample_dir))} \\\n"
        + f"  --sample={shlex.quote(sample)} \\\n"
        + f"  --localcores={localcores} \\\n"
        + f"  --localmem={localmem}"
    )
    if not mapper_writes_bam(args, "cellranger"):
        command += " \\\n  --no-bam"
    return command + "\n"


def starsolo_script(sample: str, sample_dir: Path, out_dir: Path, profile: dict, args: argparse.Namespace) -> str:
    r1_files = [str(path) for path in fastq_files(sample_dir, "R1")]
    r2_files = [str(path) for path in fastq_files(sample_dir, "R2")]
    r1 = " ".join(shlex.quote(path) for path in r1_files) if r1_files else shell_glob(sample_dir, "*_R1_001.fastq.gz")
    r2 = " ".join(shlex.quote(path) for path in r2_files) if r2_files else shell_glob(sample_dir, "*_R2_001.fastq.gz")
    if profile.get("name") == "generic_droplet_umi":
        barcode_role = str(profile.get("cell_barcode_read") or "")
        cdna_role = str(profile.get("cdna_read") or "")
        role_inputs = {"R1": r1, "R2": r2}
        if barcode_role not in role_inputs or cdna_role not in role_inputs or barcode_role == cdna_role:
            raise SystemExit(
                "generic_droplet_umi requires distinct logical R1/R2 assignments for barcode/UMI and cDNA"
            )
        barcode_input = role_inputs[barcode_role]
        cdna_input = role_inputs[cdna_role]
    else:
        barcode_input = r1
        cdna_input = r2
    star_index = args.star_index or "/path/to/star_index"
    cb_start = profile.get("cell_barcode_start", 1)
    cb_len = profile.get("cell_barcode_length", 12)
    umi_start = profile.get("umi_start", cb_start + cb_len)
    umi_len = profile.get("umi_length", 8)
    cb_umi_end = max(int(cb_start) + int(cb_len) - 1, int(umi_start) + int(umi_len) - 1)
    solo_barcode_read_length, length_reason, input_warnings = barcode_read_length(
        sample_dir,
        profile,
        cb_umi_end,
    )
    whitelist = profile.get("starsolo_whitelist") or args.resolved_starsolo_whitelist or args.starsolo_whitelist or args.barcode_whitelist
    whitelist_arg = whitelist if whitelist else "None"
    if not profile.get("sample_level_10x_inference"):
        input_warnings.extend(
            whitelist_stream_warnings(
                fastq_files(sample_dir, str(profile.get("cell_barcode_read") or "R1")),
                whitelist,
                offset=int(cb_start) - 1,
                length=int(cb_len),
                minimum_match_rate=args.min_barcode_match_rate,
            )
        )
    if input_warnings:
        profile["input_warnings"] = list(
            dict.fromkeys(
                [str(value) for value in profile.get("input_warnings") or []]
                + input_warnings
            )
        )
    # A systematic N inside the barcode (dead sequencing cycle) needs STARsolo's N-base
    # whitelist matching; otherwise no read is assigned to a cell and the matrix is empty.
    cb_match_type_line = ""
    try:
        barcode_role = str(profile.get("cell_barcode_read") or "R1")
        n_fraction = barcode_read_n_fraction(
            fastq_files(sample_dir, barcode_role), offset=int(cb_start) - 1, length=int(cb_len),
        )
    except Exception:
        n_fraction = 0.0
    if n_fraction >= BARCODE_N_BASE_RESCUE_MIN_FRACTION:
        cb_match_type_line = "  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \\\n"
        profile["barcode_n_base_rescue"] = {
            "barcode_reads_with_n_fraction": round(n_fraction, 4),
            "solo_cb_match_wl_type": "1MM_multi_Nbase_pseudocounts",
            "reason": "an N base is present in most sampled cell-barcode segments (dead sequencing cycle); "
                      "STARsolo default 1MM_multi would discard every read",
        }
    star_exe = env_executable("STAR")
    read_files_command = args.read_files_command or f"{env_executable('gzip')} -cd"
    writes_bam = mapper_writes_bam(args, "starsolo")
    sam_output = "BAM SortedByCoordinate" if writes_bam else "None"
    sam_attributes = "  --outSAMattributes CR UR CY UY CB UB \\\n" if writes_bam else ""
    return (
        script_header()
        + star_open_file_limit_block()
        + require_command_block(star_exe, "flock")
        + star_index_lock_block(star_index)
        + reset_output_dir_block(out_dir)
        + "# STARsolo reads geneInfo.tab/transcriptInfo.tab from --genomeDir.\n"
        + "# Build the STAR index with --sjdbGTFfile; do not pass GTF again during mapping.\n"
        + f"# {length_reason}\n"
        + f"{shlex.quote(star_exe)} \\\n"
        + f"  --runThreadN {args.threads} \\\n"
        + f"  --genomeDir {shlex.quote(str(star_index))} \\\n"
        + f"  --readFilesIn <({read_files_command} {cdna_input}) <({read_files_command} {barcode_input}) \\\n"
        + "  --soloType CB_UMI_Simple \\\n"
        + f"  --soloCBstart {cb_start} \\\n"
        + f"  --soloCBlen {cb_len} \\\n"
        + f"  --soloUMIstart {umi_start} \\\n"
        + f"  --soloUMIlen {umi_len} \\\n"
        + f"  --soloCBwhitelist {shlex.quote(str(whitelist_arg))} \\\n"
        + f"  --soloBarcodeReadLength {solo_barcode_read_length} \\\n"
        + cb_match_type_line
        + ("  --soloStrand Reverse \\\n" if (getattr(args, "solo_strand", None) or profile.get("solo_strand")) == "Reverse" else "")
        + "  --soloFeatures Gene GeneFull \\\n"
        + f"  --outSAMtype {sam_output} \\\n"
        + sam_attributes
        + f"  --outFileNamePrefix {shlex.quote(str(out_dir) + '/')}\n"
    )


def manifest_row_raw_lengths(row: dict[str, str]) -> tuple[int, int]:
    """Uniform CR/UR lengths recorded by the BAM inspector, or (0, 0) when unknown."""
    try:
        cb_len = int((row.get("raw_barcode_length") or "0").strip() or 0)
        umi_len = int((row.get("raw_umi_length") or "0").strip() or 0)
    except ValueError:
        return 0, 0
    if cb_len > 0 and umi_len > 0:
        return cb_len, umi_len
    return 0, 0


def bam_raw_input_schema(project_dir: Path, sample: str, bams: list[Path]) -> tuple[str, int, int]:
    selected = {path.resolve() for path in bams}
    covered = set()
    quality_schemas = set()
    geometries = set()
    recorded_paths = set()
    for row in bam_manifest_rows(project_dir).get(sample, []):
        path = Path(row.get("bam", ""))
        if not path.is_absolute():
            path = project_dir / path
        path = path.resolve()
        if path not in selected or row.get("status") not in {"downloaded", "skipped_existing"}:
            continue
        if not manifest_row_has_complete_raw_tags(row):
            continue
        qualities = (row.get("raw_quality_tags") or "CY,UY").strip()
        cb_len, umi_len = manifest_row_raw_lengths(row)
        if qualities == "CQ,UQ":
            cb_len = int(row["raw_barcode_length"])
            umi_len = int(row["raw_umi_length"])
        quality_schemas.add(qualities.replace(",", " "))
        geometries.add((cb_len, umi_len))
        if cb_len and umi_len:
            recorded_paths.add(path)
        covered.add(path)
    # A manifest can hold an older row for the same BAM that was written before the inspector recorded CR/UR
    # lengths (0, 0) next to a newer row that recorded them. When every selected BAM has a recorded geometry
    # and all recorded geometries agree, the unrecorded rows describe the same files and do not conflict.
    recorded = geometries - {(0, 0)}
    if len(recorded) == 1 and recorded_paths == selected:
        geometries = recorded
    if covered != selected or len(quality_schemas) != 1 or len(geometries) != 1:
        raise SystemExit(f"{sample}: BAM rescue requires one validated raw quality schema and geometry across selected BAMs")
    cb_len, umi_len = next(iter(geometries))
    return next(iter(quality_schemas)), cb_len, umi_len


def refuse_flex_bams(sample: str, sample_dir: Path, mapper_dir: Path, bams: list[Path]) -> None:
    """Last guard before a BAM reaches STARsolo: a Cell Ranger Fixed RNA Profiling (Flex) BAM holds probe reads.

    Platform inference routes Flex BAMs to the Flex halt; this check also covers routes that reach the
    mapper without that decision (BAMs next to FASTQs, Flex mixed with other BAMs, --force-platform).
    """
    flex = []
    for bam in bams:
        evidence = inspect_bam_flex_probe(bam)
        if evidence.get("is_flex"):
            flex.append({"bam": str(bam), **{key: evidence.get(key) for key in
                         ("probe_sets", "probe_tag_records", "records", "status")}})
    if not flex:
        return
    write_json(
        mapper_dir / "bam_flex_probe.json",
        {
            "sample": sample,
            "routing_platform": "10x_flex",
            "flex_bams": flex,
            "halt_reason": (
                "10x Flex/Fixed RNA Profiling requires Cell Ranger multi with a matching probe set "
                "and sample/probe-barcode configuration; STARsolo command was not generated"
            ),
        },
    )
    raise RuntimeError(
        f"{sample_dir}: submitted BAM {Path(flex[0]['bam']).name} is a 10x Flex/Fixed RNA Profiling BAM "
        f"(probe set {', '.join(flex[0].get('probe_sets') or []) or 'not declared'}; probe tags on "
        f"{flex[0].get('probe_tag_records', 0)} of {flex[0].get('records', 0)} inspected reads); Cell Ranger multi "
        "with a matching probe set is required; STARsolo command was not generated"
    )


def named_chemistry_cdna_strand(args: argparse.Namespace) -> str:
    """The cDNA read orientation ("+" or "-") shared by every chemistry --cellranger-chemistry names; '' otherwise."""
    named = list(getattr(args, "cellranger_chemistry", None) or [])
    if not named or not getattr(args, "cellranger_chemistry_defs", None):
        return ""
    try:
        chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
    except (OSError, ValueError):
        return ""
    strands = {tenx_cdna_read_strand(chemistry_data.get(name) or {}, "R2") for name in named}
    return strands.pop() if len(strands) == 1 and strands <= {"+", "-"} else ""


def bam_list_cdna_strands(whitelist_probe: dict, args: argparse.Namespace) -> set[str]:
    """cDNA orientations ("+"/"-" of the read STARsolo counts) of the standard 10x GEX chemistries that use the barcode
    list(s) of the chemistry a tagged BAM's raw CR barcodes selected: {"+", "-"} for 737K-august-2016 (3' v2 and 5'),
    one orientation for 3M-february-2018 (3' v3) or 3M-5pgex-jan-2023 (5' v3); empty without a selected list."""
    chemistry = str(whitelist_probe.get("chemistry") or "")
    if not chemistry or not whitelist_probe.get("starsolo_whitelist") or not getattr(args, "cellranger_chemistry_defs", None):
        return set()
    try:
        chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
    except (OSError, ValueError):
        return set()
    definition = chemistry_data.get(chemistry) or {}
    if not read_infer.is_standard_10x_gex_definition(chemistry, definition):
        return set()
    whitelists = _tenx_whitelist_names(definition)
    strands = set()
    for name, other in (chemistry_data or {}).items():
        if not isinstance(other, dict) or _tenx_whitelist_names(other) != whitelists:
            continue
        if not read_infer.is_standard_10x_gex_definition(name, other):
            continue
        strand = tenx_cdna_read_strand(other, "R2")
        if strand in {"+", "-"}:
            strands.add(strand)
    return strands


def bam_strand_undetermined_reason(sample: str, probe: dict, trial: dict, whitelist_probe: dict,
                                   args: argparse.Namespace) -> str:
    forward_chemistry = reverse_chemistry = ""
    chemistry = str(whitelist_probe.get("chemistry") or "")
    if chemistry and getattr(args, "cellranger_chemistry_defs", None):
        try:
            chemistry_data = load_cellranger_chemistry_defs(Path(args.cellranger_chemistry_defs))
        except (OSError, ValueError):
            chemistry_data = {}
        definition = chemistry_data.get(chemistry) or {}
        forward_chemistry, reverse_chemistry = tenx_strand_chemistry_choices(
            {"chemistry": chemistry, "chemistry_def": definition},
            tenx_strand_alternatives(chemistry, definition, chemistry_data),
        )
    return (
        f"10x cDNA strand undetermined: {sample}: the cDNA strand probe of the tagged BAM was inconclusive "
        f"({probe.get('reason', '')}) and the STARsolo trial on {trial.get('reads', 0)} records was {trial.get('status')} "
        f"({trial.get('reason', '')}); " + tenx_strand_override_text(forward_chemistry, reverse_chemistry)
    )


def starsolo_bam_script(
    sample: str,
    sample_dir: Path,
    out_dir: Path,
    raw_project_dir: Path,
    args: argparse.Namespace,
    out_root: Path | None = None,
    input_warnings: list[str] | None = None,
) -> str:
    """STARsolo over a sample's tagged BAM(s). out_root (the project output, where the chosen Cell Ranger list
    is frozen) enables the whitelist selection; input_warnings, when given, receives its warnings."""
    bams = raw_tag_bam_files(raw_project_dir, sample)
    if not bams:
        raise SystemExit(f"{sample_dir}: no validated BAMs with complete raw barcode/UMI sequence and quality tags were found")
    refuse_flex_bams(sample, sample_dir, out_dir.parent, bams)
    tag_mode, tag_reason = sample_bam_tag_mode(raw_project_dir, sample)
    if tag_mode not in {"raw_cr_ur", "mixed"}:
        raise SystemExit(
            f"{sample_dir}: BAM rescue requires validated raw barcode/UMI sequence and quality tags for automatic STARsolo remapping; "
            f"detected {tag_mode}. {tag_reason}"
        )

    quality_tags, cb_len, umi_len = bam_raw_input_schema(raw_project_dir, sample, bams)
    mate_selection = bam_mate_selection(bams)
    mate_warnings = report_bam_mate_selection(sample, mate_selection, out_dir.parent)
    if input_warnings is not None:
        input_warnings.extend(mate_warnings)
    flag_filter = str(mate_selection.get("flag_filter") or BAM_PRIMARY_FLAG_FILTER)
    given = getattr(args, "solo_strand", None)
    # --solo-strand, or --cellranger-chemistry naming chemistries of one cDNA orientation, is the user's choice of
    # orientation: as for FASTQs, nothing is measured
    named_strand = "" if given in {"Forward", "Reverse"} else named_chemistry_cdna_strand(args)
    if given in {"Forward", "Reverse"}:
        strand_probe = {"method": "--solo-strand", "source": "bam", "status": "decided",
                        "strand": "+" if given == "Forward" else "-"}
        print(f"[INFO] {sample}: --solo-strand {given}: the tagged BAM is counted with it, without the strand probe",
              file=sys.stderr)
    elif named_strand:
        strand_probe = {"method": "--cellranger-chemistry", "source": "bam", "status": "decided", "strand": named_strand,
                        "named_chemistry": sorted(getattr(args, "cellranger_chemistry", None) or [])}
        print(
            f"[INFO] {sample}: --cellranger-chemistry {', '.join(strand_probe['named_chemistry'])} reads the cDNA "
            f"{'with' if named_strand == '+' else 'against'} the gene orientation; the tagged BAM is counted with "
            f"--soloStrand {'Forward' if named_strand == '+' else 'Reverse'}, without the strand probe",
            file=sys.stderr,
        )
    else:
        strand_probe = bam_strand_probe(bams, args, sample)
    try:
        write_json(out_dir.parent / "bam_strand_probe.json", {"sample": sample, **strand_probe})
    except OSError:
        pass
    strand_reverse = strand_probe.get("status") == "decided" and strand_probe.get("strand") == "-"
    measured = strand_probe.get("method") not in {"--solo-strand", "--cellranger-chemistry"}
    if measured and strand_reverse:
        print(
            f"[INFO] {sample}: the tagged BAM reads map against the gene orientation (sense fraction "
            f"{strand_probe.get('sense_fraction')}); STARsolo counts them with --soloStrand Reverse",
            file=sys.stderr,
        )
    geometry_args = ""
    if cb_len:
        geometry_args = (
            f"  --soloCBlen {cb_len} \\\n"
            f"  --soloUMIstart {cb_len + 1} \\\n"
            f"  --soloUMIlen {umi_len} \\\n"
        )

    star_index = args.star_index or "/path/to/star_index"
    # The whitelist is chosen as for FASTQs: the Cell Ranger chemistry whose whitelist the raw CR barcodes
    # match best (>= --min-barcode-match-rate), frozen under <out_root>/_whitelists; the given list otherwise.
    given_whitelist = args.resolved_starsolo_whitelist or args.starsolo_whitelist or args.barcode_whitelist
    whitelist_probe = bam_whitelist_probe(bams, args, sample, quality_tags, cb_len, out_root)
    if (
        whitelist_probe.get("starsolo_whitelist")
        and not cb_len
        and int(whitelist_probe.get("cell_barcode_length") or 0) != STARSOLO_DEFAULT_CB_LEN
    ):
        # Without a recorded geometry the command keeps STARsolo's default 16-nt barcode; a list of
        # another length would not match it.
        whitelist_probe = {
            **whitelist_probe,
            "status": "geometry_unrecorded",
            "selected_starsolo_whitelist": whitelist_probe["starsolo_whitelist"],
            "starsolo_whitelist": None,
            "reason": (
                f"the selected {whitelist_probe.get('cell_barcode_length')}-nt list differs from the default "
                f"{STARSOLO_DEFAULT_CB_LEN}-nt barcode of a BAM whose raw CR/UR lengths were not recorded"
            ),
        }
    probe_warnings = report_bam_whitelist_probe(sample, whitelist_probe, given_whitelist)
    if input_warnings is not None:
        input_warnings.extend(probe_warnings)
    whitelist = whitelist_probe.get("starsolo_whitelist") or given_whitelist
    whitelist_arg = whitelist if whitelist else "None"
    # As for FASTQs (starsolo_script): an N inside most sampled barcodes (dead sequencing cycle) needs
    # STARsolo's N-base whitelist matching, otherwise no read is assigned to a cell. It applies to whatever
    # list is passed, a given one included; when the selection sampled nothing (no Cell Ranger definitions),
    # the CRs are sampled here for it.
    cb_match_type_line = ""
    if whitelist and "barcode_n_fraction" not in whitelist_probe:
        try:
            sampled, _sampling = sample_bam_raw_barcode_records(
                bams, quality_tags, sample_level_10x_retry_records(args)[0],
            )
            length = int(cb_len or 0) or STARSOLO_DEFAULT_CB_LEN
            whitelist_probe = {**whitelist_probe, **bam_barcode_composition(sampled, length)}
        except Exception:
            pass
    n_fraction = float(whitelist_probe.get("barcode_n_fraction") or 0.0)
    if whitelist and n_fraction >= BARCODE_N_BASE_RESCUE_MIN_FRACTION:
        cb_match_type_line = "  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \\\n"
        whitelist_probe = {**whitelist_probe, "solo_cb_match_wl_type": "1MM_multi_Nbase_pseudocounts"}
        print(
            f"[INFO] {sample}: {n_fraction:.0%} of the sampled raw CR barcodes contain an N base; STARsolo matches "
            "them with --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts",
            file=sys.stderr,
        )
    write_bam_whitelist_probe(out_dir.parent, sample, whitelist_probe, str(whitelist_arg))
    list_strands = bam_list_cdna_strands(whitelist_probe, args)
    listed_strand = next(iter(list_strands)) if len(list_strands) == 1 else ""
    if measured and listed_strand and strand_probe.get("strand") != listed_strand:
        # the barcode list belongs to chemistries of one orientation only (3M-february-2018: 3' v3), so the reads cannot
        # be the other orientation; a probe that says so measured unrepresentative records (for example, sense 0.24 at
        # the head of a coordinate-sorted 3' v3 BAM)
        strand_reverse = listed_strand == "-"
        strand_probe = {**strand_probe, "listed_chemistry": whitelist_probe.get("chemistry"), "listed_strand": listed_strand}
        try:
            write_json(out_dir.parent / "bam_strand_probe.json", {"sample": sample, **strand_probe})
        except OSError:
            pass
        print(
            f"[INFO] {sample}: the raw CR barcodes of the tagged BAM fit {whitelist_probe.get('chemistry')}, whose barcode "
            f"list no chemistry of the other orientation uses; STARsolo counts with "
            f"--soloStrand {'Reverse' if strand_reverse else 'Forward'} (strand probe: {strand_probe.get('status')})",
            file=sys.stderr,
        )
    elif measured and strand_probe.get("status") in {"decided", "inconclusive"} and list_strands == {"+", "-"}:
        # as for FASTQs, the trial checks every probe of a BAM whose barcodes fit both orientations
        trial = bam_strand_trial(bams, args, quality_tags, cb_len, umi_len, str(whitelist_arg), bool(cb_match_type_line))
        strand_probe = {**strand_probe, "trial": trial}
        try:
            write_json(out_dir.parent / "bam_strand_probe.json", {"sample": sample, **strand_probe})
        except OSError:
            pass
        if trial.get("status") != "decided" and strand_probe.get("status") != "decided":
            raise RuntimeError(bam_strand_undetermined_reason(sample, strand_probe, trial, whitelist_probe, args))
        if trial.get("status") == "decided":
            strand_reverse = trial.get("strand") == "-"
        print(
            f"[INFO] {sample}: the strand probe of the tagged BAM was {strand_probe.get('status')} "
            f"({strand_probe.get('reason') or 'strand ' + str(strand_probe.get('strand'))}); a STARsolo trial was "
            f"{trial.get('status')}; "
            f"STARsolo counts with --soloStrand {'Reverse' if strand_reverse else 'Forward'}",
            file=sys.stderr,
        )
    elif strand_probe.get("status") != "decided":
        print(
            f"[WARNING] bam_strand_undetermined: {sample}: the cDNA strand of the tagged BAM was not measured "
            f"({strand_probe.get('status')}: {strand_probe.get('reason', '')}); STARsolo keeps its default "
            "Forward strand",
            file=sys.stderr,
        )
    star_exe = env_executable("STAR")
    samtools_exe = env_executable("samtools")
    bam_args = " ".join(shlex.quote(str(path)) for path in bams)
    if len(bams) == 1:
        sam_stream = f"{shlex.quote(samtools_exe)} view -h -F {flag_filter} {bam_args}"
    else:
        sam_stream = (
            f"{shlex.quote(samtools_exe)} merge -u - {bam_args} | "
            f"{shlex.quote(samtools_exe)} view -h -F {flag_filter} -"
        )
    writes_bam = mapper_writes_bam(args, "starsolo")
    sam_output = "BAM SortedByCoordinate" if writes_bam else "None"
    sam_attributes = "  --outSAMattributes CR UR CY UY CB UB \\\n" if writes_bam else ""
    return (
        script_header()
        + star_open_file_limit_block()
        + require_command_block(star_exe, samtools_exe, "flock")
        + star_index_lock_block(star_index)
        + reset_output_dir_block(out_dir)
        + "# BAM-rescue mode: input is a submitted/alignment BAM, not raw split FASTQs.\n"
        + "# STARsolo reads raw CR/UR sequences and the manifest-validated quality tag pair.\n"
        + f"# {tag_reason}\n"
        + f"{shlex.quote(star_exe)} \\\n"
        + f"  --runThreadN {args.threads} \\\n"
        + f"  --genomeDir {shlex.quote(str(star_index))} \\\n"
        + f"  --readFilesIn <({sam_stream}) \\\n"
        + "  --readFilesType SAM SE \\\n"
        + "  --soloType CB_UMI_Simple \\\n"
        + "  --soloInputSAMattrBarcodeSeq CR UR \\\n"
        + f"  --soloInputSAMattrBarcodeQual {quality_tags} \\\n"
        + geometry_args
        + f"  --soloCBwhitelist {shlex.quote(str(whitelist_arg))} \\\n"
        + "  --soloBarcodeReadLength 0 \\\n"
        + cb_match_type_line
        + ("  --soloStrand Reverse \\\n" if strand_reverse else "")
        + "  --soloFeatures Gene GeneFull \\\n"
        + "  --readFilesSAMattrKeep None \\\n"
        + f"  --outSAMtype {sam_output} \\\n"
        + sam_attributes
        + f"  --outFileNamePrefix {shlex.quote(str(out_dir) + '/')}\n"
    )


MIXED_INPUT_BAM_GEOMETRY_PROBE_RECORDS = 1000


def tagged_sam_conversion_block(
    read_files_command: str,
    cb_start: int,
    cb_len: int,
    umi_start: int,
    umi_len: int,
    quality_tags: str,
) -> str:
    """Bash function: one barcode/cDNA FASTQ pair -> unaligned SAM records with raw tags.

    Each record carries the cDNA read as SEQ/QUAL (flag 4, unmapped, so STAR does not
    reverse-complement it) plus CR/UR barcode and UMI sequences and the quality tag pair
    used by the tagged BAM of the same sample, so STARsolo consumes FASTQ-derived and
    BAM-derived reads through one --soloInputSAMattrBarcodeSeq CR UR stream.
    """
    cell_quality, umi_quality = quality_tags.split()
    awk_program = (
        "BEGIN { OFS = \"\\t\"; need = cb_start + cb_len - 1;"
        " if (umi_start + umi_len - 1 > need) need = umi_start + umi_len - 1 }\n"
        "    {\n"
        "      if ($1 == \"\" || $2 == \"\" || $5 == \"\" || $6 == \"\") {\n"
        "        printf(\"[uniscflow] ERROR: truncated or unpaired FASTQ record at paired line %d in %s\\n\", NR, label) > \"/dev/stderr\"\n"
        "        exit 3\n"
        "      }\n"
        "      if (length($2) < need) { short++; next }\n"
        "      name = substr($5, 2); sub(/[ \\t].*$/, \"\", name)\n"
        "      print name, 4, \"*\", 0, 0, \"*\", \"*\", 0, 0, $6, $8,"
        " \"CR:Z:\" substr($2, cb_start, cb_len), cb_qual_tag \":Z:\" substr($4, cb_start, cb_len),"
        " \"UR:Z:\" substr($2, umi_start, umi_len), umi_qual_tag \":Z:\" substr($4, umi_start, umi_len)\n"
        "      emitted++\n"
        "    }\n"
        "    END { printf(\"[uniscflow] fastq_pair_to_tagged_sam %s: records=%d short_barcode_reads_skipped=%d\\n\","
        " label, emitted, short) > \"/dev/stderr\" }"
    )
    return (
        "# Convert one barcode/cDNA FASTQ pair into unaligned SAM records that carry the same\n"
        "# raw barcode/UMI tags as the sample's tagged BAM. Reads whose barcode read is shorter\n"
        "# than the barcode+UMI span are skipped and counted on stderr.\n"
        "fastq_pair_to_tagged_sam() {\n"
        "  local barcode_fastq=$1 cdna_fastq=$2\n"
        f"  paste <({read_files_command} \"$barcode_fastq\" | paste - - - -) "
        f"<({read_files_command} \"$cdna_fastq\" | paste - - - -) \\\n"
        f"  | awk -F '\\t' -v cb_start={int(cb_start)} -v cb_len={int(cb_len)} "
        f"-v umi_start={int(umi_start)} -v umi_len={int(umi_len)} "
        f"-v cb_qual_tag={cell_quality} -v umi_qual_tag={umi_quality} -v label=\"$barcode_fastq\" '\n"
        f"    {awk_program}' || return $?\n"
        "}\n\n"
    )


def bam_geometry_probe_block(samtools_exe: str, cb_len: int, umi_len: int) -> str:
    """Bash function: refuse a tagged BAM whose CR/UR lengths differ from the FASTQ geometry."""
    awk_program = (
        "{ cr = \"\"; ur = \"\"\n"
        "      for (i = 12; i <= NF; i++) {\n"
        "        if (substr($i, 1, 5) == \"CR:Z:\") cr = substr($i, 6)\n"
        "        else if (substr($i, 1, 5) == \"UR:Z:\") ur = substr($i, 6)\n"
        "      }\n"
        "      if (length(cr) != cb_len || length(ur) != umi_len) bad++\n"
        "      seen++\n"
        "      if (seen >= limit) exit }\n"
        "    END {\n"
        "      if (bad > 0 || seen == 0) {\n"
        "        printf(\"[uniscflow] ERROR: %s: %d of %d probed BAM records lack CR/UR tags of length %d/%d "
        "expected from the FASTQ chemistry of the same sample\\n\", label, bad, seen, cb_len, umi_len) > \"/dev/stderr\"\n"
        "        exit 5\n"
        "      }\n"
        "      printf(\"[uniscflow] bam_geometry_probe %s: %d records carry CR/UR of length %d/%d\\n\","
        " label, seen, cb_len, umi_len) > \"/dev/stderr\" }"
    )
    return (
        "# The tagged BAM must carry raw barcode/UMI tags of the same lengths as the FASTQ\n"
        "# chemistry so one --soloCBlen/--soloUMIlen geometry applies to both input classes.\n"
        "bam_geometry_probe() {\n"
        "  local bam=$1\n"
        "  (\n"
        "    set +o pipefail\n"
        f"    {shlex.quote(samtools_exe)} view -F 0x900 \"$bam\" 2>/dev/null \\\n"
        f"    | awk -F '\\t' -v cb_len={int(cb_len)} -v umi_len={int(umi_len)} "
        f"-v limit={MIXED_INPUT_BAM_GEOMETRY_PROBE_RECORDS} -v label=\"$bam\" '\n"
        f"    {awk_program}'\n"
        "  )\n"
        "}\n\n"
    )


def starsolo_mixed_input_script(
    sample: str,
    fastq_dir: Path,
    out_dir: Path,
    raw_project_dir: Path,
    profile: dict,
    args: argparse.Namespace,
    out_root: Path | None = None,
) -> tuple[str, dict]:
    """One STARsolo run over FASTQ-derived tagged SAM records plus the sample's tagged BAM(s).

    Mapping the two input classes separately and adding the matrices would count a UMI
    once per input class; a single SAM stream keeps UMI deduplication per cell barcode
    across every run of the sample.  Returns (script text, provenance dict).
    """
    bams = raw_tag_bam_files(raw_project_dir, sample)
    if not bams:
        raise RuntimeError(f"{fastq_dir}: no validated BAMs with complete raw barcode/UMI sequence and quality tags were found")
    tag_mode, tag_reason = sample_bam_tag_mode(raw_project_dir, sample)
    if tag_mode not in {"raw_cr_ur", "mixed"}:
        raise RuntimeError(
            f"{fastq_dir}: mixed FASTQ/BAM mapping requires validated raw barcode/UMI sequence and quality tags "
            f"in the BAM input; detected {tag_mode}. {tag_reason}"
        )
    try:
        quality_tags, bam_cb_len, bam_umi_len = bam_raw_input_schema(raw_project_dir, sample, bams)
    except SystemExit as exc:
        raise RuntimeError(str(exc)) from exc
    mate_selection = bam_mate_selection(bams)
    flag_filter = str(mate_selection.get("flag_filter") or BAM_PRIMARY_FLAG_FILTER)

    r1_files = fastq_files(fastq_dir, "R1")
    r2_files = fastq_files(fastq_dir, "R2")
    if profile.get("name") == "generic_droplet_umi":
        barcode_role = str(profile.get("cell_barcode_read") or "")
        cdna_role = str(profile.get("cdna_read") or "")
        role_files = {"R1": r1_files, "R2": r2_files}
        if barcode_role not in role_files or cdna_role not in role_files or barcode_role == cdna_role:
            raise RuntimeError("generic_droplet_umi requires distinct logical R1/R2 assignments for barcode/UMI and cDNA")
        barcode_files, cdna_files = role_files[barcode_role], role_files[cdna_role]
    else:
        barcode_files, cdna_files = r1_files, r2_files
    if not barcode_files or not cdna_files:
        raise RuntimeError(f"{fastq_dir}: mixed FASTQ/BAM mapping requires canonical barcode and cDNA FASTQ files")
    if len(barcode_files) != len(cdna_files):
        raise RuntimeError(
            f"{fastq_dir}: mixed FASTQ/BAM mapping found {len(barcode_files)} barcode and {len(cdna_files)} cDNA FASTQ files"
        )

    cb_start = int(profile.get("cell_barcode_start", 1))
    cb_len = int(profile.get("cell_barcode_length", 16))
    umi_start = int(profile.get("umi_start", cb_start + cb_len))
    umi_len = int(profile.get("umi_length", 10))
    if bam_cb_len and (bam_cb_len, bam_umi_len) != (cb_len, umi_len):
        raise RuntimeError(
            f"{fastq_dir}: tagged BAM barcode/UMI lengths {bam_cb_len}/{bam_umi_len} differ from the FASTQ "
            f"chemistry geometry {cb_len}/{umi_len}; the two input classes cannot share one STARsolo run"
        )

    star_index = args.star_index or "/path/to/star_index"
    whitelist = profile.get("starsolo_whitelist") or args.resolved_starsolo_whitelist or args.starsolo_whitelist or args.barcode_whitelist
    whitelist_probe = None
    whitelist_check = None
    mixed_warnings: list[str] = []
    mate_warnings = report_bam_mate_selection(sample, mate_selection, out_dir.parent)
    if not whitelist:
        # When the FASTQ part gave no list, it is chosen from the BAM's raw CR barcodes by the BAM rule, at
        # the FASTQ barcode length. It is applied only when the FASTQ barcode reads match it too (each file
        # >= --min-barcode-match-rate); otherwise the run keeps None as before.
        whitelist_probe = bam_whitelist_probe(bams, args, sample, quality_tags, cb_len, out_root)
        candidate_list = whitelist_probe.get("starsolo_whitelist")
        if candidate_list:
            try:
                fastq_warnings = whitelist_stream_warnings(
                    barcode_files, candidate_list, offset=cb_start - 1, length=cb_len,
                    minimum_match_rate=float(args.min_barcode_match_rate),
                )
            except Exception as exc:
                fastq_warnings = [f"fastq_whitelist_check_failed: {type(exc).__name__}: {exc}"]
            whitelist_probe["fastq_check"] = {"status": "below_threshold" if fastq_warnings else "passed",
                                              "warnings": fastq_warnings}
            if fastq_warnings:
                whitelist_probe = {
                    **whitelist_probe,
                    "status": "fastq_part_below_threshold",
                    "selected_starsolo_whitelist": candidate_list,
                    "starsolo_whitelist": None,
                    "reason": (
                        "the list chosen from the BAM's raw CR barcodes does not fit the FASTQ runs: "
                        + "; ".join(fastq_warnings)
                    ),
                }
        mixed_warnings.extend(report_bam_whitelist_probe(sample, whitelist_probe, None))
        whitelist = whitelist_probe.get("starsolo_whitelist")
    else:
        # Precedence differs from the BAM-only route on purpose: one STARsolo run takes one list for both
        # input classes, and the FASTQ selection (barcode reads, per-file checks) is the stronger evidence,
        # so a FASTQ-chosen list is kept. The BAM part is checked against it; a mismatch warns, never halts.
        whitelist_check = bam_whitelist_check(bams, args, quality_tags, cb_len, str(whitelist))
        if whitelist_check.get("status") == "below_threshold":
            mixed_warnings.append(
                f"mixed_bam_whitelist_mismatch: {sample}: the raw CR barcodes of the tagged BAM do not "
                f"match the whitelist chosen for the FASTQ runs ({whitelist_check.get('reason', '')}); STARsolo "
                "keeps that list for both input classes and drops BAM reads whose barcode is not in it"
            )
        elif whitelist_check.get("status") != "passed":
            mixed_warnings.append(
                f"mixed_bam_whitelist_check_failed: {sample}: the raw CR barcodes of the tagged BAM could not be "
                f"checked against the whitelist chosen for the FASTQ runs ({whitelist_check.get('reason', '')})"
            )
        for warning in mixed_warnings:
            print(f"[WARNING] {warning}", file=sys.stderr)
    whitelist_arg = whitelist if whitelist else "None"
    if whitelist_probe is not None:
        write_bam_whitelist_probe(out_dir.parent, sample, whitelist_probe, str(whitelist_arg))
    if whitelist_check is not None:
        write_bam_whitelist_probe(out_dir.parent, sample, whitelist_check, str(whitelist_arg))
    star_exe = env_executable("STAR")
    samtools_exe = env_executable("samtools")
    read_files_command = args.read_files_command or f"{env_executable('gzip')} -cd"
    writes_bam = mapper_writes_bam(args, "starsolo")
    sam_output = "BAM SortedByCoordinate" if writes_bam else "None"
    sam_attributes = "  --outSAMattributes CR UR CY UY CB UB \\\n" if writes_bam else ""
    stream_status = out_dir / "mixed_input_stream.status"
    stream_lines = [f"  {shlex.quote(samtools_exe)} view -H {shlex.quote(str(bams[0]))} || return $?"]
    for barcode_fastq, cdna_fastq in zip(barcode_files, cdna_files):
        stream_lines.append(
            f"  fastq_pair_to_tagged_sam {shlex.quote(str(barcode_fastq))} {shlex.quote(str(cdna_fastq))} || return $?"
        )
    for bam in bams:
        stream_lines.append(f"  {shlex.quote(samtools_exe)} view -F {flag_filter} {shlex.quote(str(bam))} || return $?")
    probe_lines = "".join(f"bam_geometry_probe {shlex.quote(str(bam))}\n" for bam in bams)
    script = (
        script_header()
        + star_open_file_limit_block()
        + require_command_block(star_exe, samtools_exe, "flock", "awk", "paste")
        + star_index_lock_block(star_index)
        + reset_output_dir_block(out_dir)
        + tagged_sam_conversion_block(read_files_command, cb_start, cb_len, umi_start, umi_len, quality_tags)
        + bam_geometry_probe_block(samtools_exe, cb_len, umi_len)
        + "# Mixed-input mode: this sample's selected runs are split between raw split FASTQs and a\n"
        + "# submitted BAM with validated raw barcode/UMI tags. Both are streamed into ONE STARsolo\n"
        + "# run so UMI deduplication spans every run; mapping them separately would double-count UMIs.\n"
        + f"# {tag_reason}\n"
        + "mixed_input_sam_stream() {\n"
        + "\n".join(stream_lines)
        + "\n}\n\n"
        + probe_lines
        + f"rm -f -- {shlex.quote(str(stream_status))}\n"
        + f"{shlex.quote(star_exe)} \\\n"
        + f"  --runThreadN {args.threads} \\\n"
        + f"  --genomeDir {shlex.quote(str(star_index))} \\\n"
        + f"  --readFilesIn <(if mixed_input_sam_stream; then echo 0 > {shlex.quote(str(stream_status))}; "
        + f"else echo $? > {shlex.quote(str(stream_status))}; fi) \\\n"
        + "  --readFilesType SAM SE \\\n"
        + "  --soloType CB_UMI_Simple \\\n"
        + "  --soloInputSAMattrBarcodeSeq CR UR \\\n"
        + f"  --soloInputSAMattrBarcodeQual {quality_tags} \\\n"
        + "  --soloCBstart 1 \\\n"
        + f"  --soloCBlen {cb_len} \\\n"
        + f"  --soloUMIstart {cb_len + 1} \\\n"
        + f"  --soloUMIlen {umi_len} \\\n"
        + f"  --soloCBwhitelist {shlex.quote(str(whitelist_arg))} \\\n"
        + "  --soloBarcodeReadLength 0 \\\n"
        + ("  --soloStrand Reverse \\\n" if (getattr(args, "solo_strand", None) or profile.get("solo_strand")) == "Reverse" else "")
        + "  --soloFeatures Gene GeneFull \\\n"
        + "  --readFilesSAMattrKeep None \\\n"
        + f"  --outSAMtype {sam_output} \\\n"
        + sam_attributes
        + f"  --outFileNamePrefix {shlex.quote(str(out_dir) + '/')}\n\n"
        + f"mixed_input_rc=$(cat {shlex.quote(str(stream_status))} 2>/dev/null || echo missing)\n"
        + "if [ \"$mixed_input_rc\" != 0 ]; then\n"
        + "  echo \"[uniscflow] ERROR: the mixed FASTQ/BAM input stream ended with status $mixed_input_rc; "
        + "the STARsolo output is incomplete\" >&2\n"
        + "  exit 1\n"
        + "fi\n"
    )
    provenance = {
        "mode": "single_starsolo_run_over_tagged_sam_stream",
        "fastq_pairs": [[str(b), str(c)] for b, c in zip(barcode_files, cdna_files)],
        "bams": [str(path) for path in bams],
        "bam_quality_tags": quality_tags,
        "barcode_geometry": {"cell_barcode_length": cb_len, "umi_length": umi_len},
        "reason": (
            "selected runs of one sample are split across raw FASTQ and tagged BAM inputs; FASTQ reads are "
            "converted to unaligned SAM records with CR/UR tags and mapped together with the BAM records in one "
            "STARsolo run so UMI deduplication spans all runs"
        ),
    }
    if whitelist_probe is not None:
        provenance["bam_whitelist_probe"] = {
            key: whitelist_probe.get(key)
            for key in ("status", "chemistry", "whitelist", "score", "starsolo_whitelist", "reason")
            if whitelist_probe.get(key) is not None
        }
    if whitelist_check is not None:
        provenance["bam_whitelist_check"] = {
            key: whitelist_check.get(key)
            for key in ("status", "whitelist", "min_barcode_match_rate", "per_bam", "reason")
            if whitelist_check.get(key) is not None
        }
    if whitelist_probe is not None and whitelist_probe.get("fastq_check"):
        provenance["bam_whitelist_probe"]["fastq_check"] = whitelist_probe["fastq_check"]
    if mate_selection.get("status") not in {"single_read", "layout_unread"}:
        provenance["bam_mate_selection"] = {
            key: mate_selection.get(key) for key in ("status", "flag_filter", "cdna_mate", "reason")
            if mate_selection.get(key) is not None
        }
    if mixed_warnings or mate_warnings:
        provenance["warnings"] = list(dict.fromkeys(mixed_warnings + mate_warnings))
    return script, provenance


def smartseq_fastq_pairs(sample_dir: Path) -> list[tuple[Path, Path | None]]:
    r1_files = fastq_files(sample_dir, "R1")
    r2_files = fastq_files(sample_dir, "R2")
    if not r1_files:
        fallback = any_fastq_files(sample_dir)
        if len(fallback) == 1:
            return [(fallback[0], None)]
        raise RuntimeError(
            f"{sample_dir}: grouped Smart-seq2 mapping requires mapper-ready *_R1_001.fastq.gz files "
            "or exactly one single-end FASTQ"
        )
    if r2_files and len(r1_files) != len(r2_files):
        raise RuntimeError(
            f"{sample_dir}: grouped Smart-seq2 mapping found {len(r1_files)} R1 files and {len(r2_files)} R2 files"
        )
    if r2_files:
        return list(zip(r1_files, r2_files))
    return [(read1, None) for read1 in r1_files]


LANE_LIST_SUFFIX = ".fastq.lanes"


def write_lane_list(path: Path, files: list[Path]) -> Path:
    path.write_text("".join(f"{file}\n" for file in files))
    return path


def write_lane_list_helper(mapper_dir: Path, args: argparse.Namespace) -> Path:
    """STAR --readFilesCommand helper that streams a lane list (one Smart-seq2 cell sequenced in several runs) as one input."""
    base = args.read_files_command or f"{env_executable('gzip')} -cd"
    helper = mapper_dir / "read_lane_lists.sh"
    helper.write_text(
        "#!/bin/sh\n"
        f"# STAR --readFilesCommand: a *{LANE_LIST_SUFFIX} file lists the FASTQ files of one mate of one Smart-seq2 cell\n"
        "# sequenced in several runs (one manifest row per cell); any other file is read as usual. STAR ignores the exit\n"
        "# status of this command, so every lane is read through once first, and a lane that cannot be read is reported as\n"
        "# a line that is not FASTQ, at a record boundary, which stops STAR. gzip exit status 2 is a warning (for example\n"
        "# trailing zeros) given after all data were written.\n"
        "lane() { " + base + ' "$1"; status=$?; [ "$status" -eq 0 ] || [ "$status" -eq 2 ]; }\n'
        'case "$1" in\n'
        f"  *{LANE_LIST_SUFFIX})\n"
        "    while IFS= read -r path; do\n"
        '      [ -z "$path" ] && continue\n'
        '      lane "$path" > /dev/null || { echo "UNISCFLOW_LANE_READ_FAILED $path"; exit 1; }\n'
        '    done < "$1"\n'
        "    while IFS= read -r path; do\n"
        '      [ -z "$path" ] && continue\n'
        '      lane "$path" || { echo "UNISCFLOW_LANE_READ_FAILED $path"; exit 1; }\n'
        '    done < "$1" ;;\n'
        f'  *) exec {base} "$1" ;;\n'
        "esac\n"
    )
    executable(helper)
    return helper


def starsolo_smartseq_script(
    manifest: Path,
    out_dir: Path,
    args: argparse.Namespace,
    lane_list_helper: Path | None = None,
) -> str:
    star_index = args.star_index or "/path/to/star_index"
    star_exe = env_executable("STAR")
    lane_lists = lane_list_helper is not None
    # STAR joins the --readFilesCommand words unquoted before each file name and runs the line in a shell (its own
    # parser drops double quotes), so the helper is run through sh with its path quoted once for command.sh and once
    # for that shell; this keeps spaces, while a path with both spaces and quote characters stops STAR with no reads
    read_files_command = (
        f"sh {shlex.quote(shlex.quote(str(lane_list_helper)))}"
        if lane_lists
        else args.read_files_command or f"{env_executable('gzip')} -cd"
    )
    sam_output = "BAM SortedByCoordinate" if mapper_writes_bam(args, "starsolo") else "None"
    return (
        script_header()
        + star_open_file_limit_block()
        + require_command_block(star_exe, "flock")
        + star_index_lock_block(star_index)
        + reset_output_dir_block(out_dir)
        + "# STARsolo SmartSeq mode maps a plate-based biological sample in one STAR run.\n"
        + "# Each manifest row contains: R1 FASTQ, R2 FASTQ (or -), and cell ID.\n"
        + (
            f"# For a cell sequenced in several runs, the FASTQ columns name *{LANE_LIST_SUFFIX} lists that\n"
            "# --readFilesCommand streams as one input.\n"
            if lane_lists
            else ""
        )
        + f"{shlex.quote(star_exe)} \\\n"
        + f"  --runThreadN {args.threads} \\\n"
        + f"  --genomeDir {shlex.quote(str(star_index))} \\\n"
        + f"  --readFilesManifest {shlex.quote(str(manifest))} \\\n"
        + f"  --readFilesCommand {read_files_command} \\\n"
        + "  --soloType SmartSeq \\\n"
        + "  --soloUMIdedup Exact NoDedup \\\n"
        + "  --soloStrand Unstranded \\\n"
        + "  --soloFeatures Gene GeneFull \\\n"
        + f"  --outSAMtype {sam_output} \\\n"
        + f"  --outFileNamePrefix {shlex.quote(str(out_dir) + '/')}\n"
    )


def write_smartseq_granularity_audit(out_root: Path, audit: dict) -> None:
    write_json(out_root / "smartseq_granularity_audit.json", audit)
    fieldnames = [
        "sample",
        "granularity",
        "routing_action",
        "run_count",
        "run_accessions",
        "single_cell_source",
        "plate_single_cell_evidence",
        "strict_sc_gex_evidence",
        "single_unit_capture_evidence",
        "developmental_library_unit_evidence",
        "upstream_multi_unit_evidence",
        "group_container_evidence",
        "per_cell_output_evidence",
        "complete_unique_run_aliases",
        "technical_run_evidence",
        "internal_indexed_cell_evidence",
        "modified_smartseq3_non_umi_evidence",
        "reason",
        "bulk_routing_basis",
        "bulk_evidence",
        "evidence",
    ]
    if audit.get("reviewed_cell_unit_source"):
        # the decision of the audit before the user review, and the review applied to each GSM
        fieldnames[3:3] = [
            "audit_granularity",
            "audit_routing_action",
            "reviewed_cell_unit",
            "reviewed_cell_unit_declared",
            "reviewed_cell_unit_blocker",
        ]
    with (out_root / "smartseq_granularity_audit.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for source in audit.get("assignments") or []:
            row = dict(source)
            row["run_accessions"] = ",".join(source.get("run_accessions") or [])
            bulk_rescue = source.get("bulk_rescue") or {}
            row["bulk_routing_basis"] = bulk_rescue.get("routing_basis") or ""
            row["bulk_evidence"] = " | ".join(
                str(value) for value in bulk_rescue.get("bulk_evidence") or []
            )
            row["evidence"] = " | ".join(source.get("evidence") or [])
            writer.writerow(row)


def active_smartseq_granularity_audit(
    args: argparse.Namespace,
    out_root: Path,
    sample_directories: list[Path],
    source_by_directory: dict[Path, str],
) -> dict:
    report = load_platform_inference_report(args.platform_inference_json)
    if not report or not platform_inference_report_matches_platform_scope(
        report,
        args,
        "smartseq2",
    ):
        return {}
    audit = smartseq_granularity.classify_project(
        report,
        args.filereport,
        sample_directories,
        {
            directory.name: source_by_directory.get(directory, directory.name)
            for directory in sample_directories
        },
    )
    audit["scope"] = report.get("scope")
    backend = (
        ((report.get("metadata") or {}).get("extra") or {}).get(
            "modified_smartseq3_non_umi_backend"
        )
        or {}
    )
    if backend.get("status") == "applied":
        audit["reported_protocol"] = backend.get("reported_protocol")
        audit["computational_backend"] = backend.get("computational_backend")
        audit["protocol_subtype"] = "modified_smartseq3_non_umi"
    write_smartseq_granularity_audit(out_root, audit)
    return audit


def smartseq_bulk_manifest_rows(
    args: argparse.Namespace,
    profile: dict,
    out_root: Path,
    sample_directories: list[Path],
    assignment_by_sample: dict[str, dict],
    source_by_directory: dict[Path, str],
) -> list[dict[str, str]]:
    rows = []
    resolved_target = (
        profile.get("default_target", "star_featurecounts")
        if args.target == "auto"
        else args.target
    )
    for sample_dir in sample_directories:
        source_alias = source_by_directory.get(sample_dir, sample_dir.name)
        assignment = assignment_by_sample.get(source_alias) or {}
        bulk_rescue = assignment.get("bulk_rescue") or {}
        evidence = [str(value) for value in bulk_rescue.get("bulk_evidence") or []]
        reason = (
            "evidence-backed Smart-seq library unit is non-target bulk RNA-seq"
            + (": " + "; ".join(evidence[:3]) if evidence else "")
        )
        for mapper_target in ("star_featurecounts", "starsolo"):
            remove_stale_mapper_command(
                out_root / sample_dir.name / "mapper_inputs" / mapper_target
            )
        rows.append(
            {
                "project_id": f"PRJNA{args.project_id}",
                "sample": sample_dir.name,
                "source_sample_alias": source_alias,
                "sample_id": source_alias,
                "cell_id": "",
                "gsm_accession": source_alias,
                "gsm_accessions": source_alias,
                "condition": "",
                "platform": profile["name"],
                "target": resolved_target,
                "requested_target": args.target,
                "fastq_dir": str(sample_dir),
                "mapper_input_dir": str(
                    out_root / sample_dir.name / "mapper_inputs" / resolved_target
                ),
                "mapper_output_dir": "",
                "sample_group_dir": "",
                "run_accessions": ",".join(assignment.get("run_accessions") or []),
                "excluded_run_accessions": "",
                "completion_receipt": "",
                "status": "non_target_bulk_rna",
                "reason": reason,
            }
        )
    return rows


SMARTSEQ_REVIEW_ALIASES = "smartseq_review_mappable_aliases.txt"


def smartseq_review_aliases(audit: dict, preserved_rows: list[dict[str, str]]) -> list[str]:
    """For --sample-alias once GSMs are held: the GSMs completed earlier and the selected GSMs a review can map
    (evidence-backed bulk GSMs only when every selected GSM is bulk). Empty when nothing is held or nothing else is
    left to map."""
    held = set(audit.get("reviewed_cell_unit_blocked") or smartseq_granularity.reviewed_cell_unit_preview(audit))
    if not held:
        return []
    all_bulk = audit.get("project_action") == "non_target_bulk_rna"
    others = [
        str(item.get("sample"))
        for item in audit.get("assignments") or []
        if str(item.get("sample")) not in held
        and (all_bulk or item.get("routing_action") != "exclude_non_target_bulk")
    ]
    if not others:
        return []
    completed = [
        value.strip()
        for row in preserved_rows
        for value in re.split(r"[,;]", row.get("gsm_accessions") or row.get("source_sample_alias") or "")
        if value.strip()
    ]
    return list(dict.fromkeys(completed + others))


def capped_gsm_steps(steps: list[str], limit: int = 20) -> list[str]:
    if len(steps) <= limit:
        return steps
    return steps[:limit] + [f"... and {len(steps) - limit} more GSMs; see smartseq_granularity_audit.tsv."]


def write_smartseq_review_aliases(out_root: Path, aliases: list[str]) -> None:
    path = out_root / SMARTSEQ_REVIEW_ALIASES
    if aliases:
        path.write_text(",".join(aliases) + "\n")
    else:
        path.unlink(missing_ok=True)


def smartseq_review_next_steps(audit: dict, aliases: list[str]) -> list[str]:
    """How the user maps a stopped Smart-seq2 project, or why the options already supplied could not."""
    leave_out = (
        f"leave the held GSMs out with --sample-alias set to the list in {SMARTSEQ_REVIEW_ALIASES} "
        "(next to smartseq_granularity_audit.tsv)"
    )
    blocked = audit.get("reviewed_cell_unit_blocked") or {}
    if blocked:
        option = smartseq_granularity.REVIEWED_CELL_UNIT_SOURCES.get(str(audit.get("reviewed_cell_unit_source")), "")
        steps = capped_gsm_steps(
            [f"{option} was supplied, but {sample} cannot be mapped: {reason}." for sample, reason in blocked.items()]
        )
        return steps + [
            "The review was not applied, so no GSM was mapped in this run."
            + (f" To map the other GSMs, {leave_out} and rerun with {option}." if aliases else "")
        ]
    preview = smartseq_granularity.reviewed_cell_unit_preview(audit)
    steps = capped_gsm_steps(
        [f"{sample} cannot be mapped with --force-platform smartseq2: {reason}." for sample, reason in preview.items()]
    )
    if preview:
        if aliases:
            steps.append(
                f"To map the other GSMs, {leave_out}; if each of them is one cell or well, also add "
                "--force-platform smartseq2 or --sample-map-tsv (both map one column per GSM with its runs combined)."
            )
        return steps
    subject = "selected GSM" if audit.get("project_action") == "non_target_bulk_rna" else "GSM held for review"
    step = (
        f"If each {subject} is one cell or well, rerun with --force-platform smartseq2 or with --sample-map-tsv; "
        "both map one column per GSM with its runs combined"
    )
    if audit.get("bulk_samples") and audit.get("project_action") != "non_target_bulk_rna":
        step += ", and evidence-backed bulk GSMs stay excluded"
    return [step + "."]


SMARTSEQ_BULK_FIRST_STEP = (
    "Process the project as bulk RNA-seq: the selected GSMs are cell populations, and UniScFlow does not map "
    "non-target bulk libraries."
)


def write_smartseq_bulk_halt_marker(
    path: Path,
    args: argparse.Namespace,
    audit: dict,
    aliases: list[str] | None = None,
) -> None:
    assignments = audit.get("assignments") or []
    evidence = list(
        dict.fromkeys(
            str(value)
            for assignment in assignments
            for value in (assignment.get("bulk_rescue") or {}).get("bulk_evidence") or []
            if str(value).strip()
        )
    )
    payload = {
        "project_id": f"PRJNA{args.project_id}",
        "selected_platform": "non_target_bulk_rna",
        "halt_type": "non_target_data",
        "reason": (
            "all selected Smart-seq GSMs are evidence-backed sample/library units "
            "rather than independent cells or wells"
        ),
        "action": "non-target bulk RNA-seq detected; automatic mapping halted without emitting a matrix",
        "technology_candidate": "smartseq2",
        "bulk_samples": list(audit.get("bulk_samples") or []),
        "bulk_evidence": evidence,
        "routing_basis": "post_inference_smartseq_granularity_bulk_rescue",
        "scope": audit.get("scope"),
        "halt_guidance": {
            "blocker": "every selected GSM was classified as a sample or library unit (cell population), not one cell or well",
            "next_steps": [SMARTSEQ_BULK_FIRST_STEP] + smartseq_review_next_steps(audit, aliases or []),
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    write_json(temporary, payload)
    temporary.replace(path)


def source_fastq_for_run(
    sample_dir: Path,
    run: str,
    source_role: str,
    *,
    allow_bare_single_end_alias: bool = False,
) -> Path:
    paths = [
        path
        for path in source_fastq_files(sample_dir, source_role)
        if raw_srr_stem(path) == run
    ]
    bare_paths: list[Path] = []
    if allow_bare_single_end_alias and source_role == "1":
        bare_paths = [
            path
            for path in raw_suffix_fastq_files(sample_dir, "SE")
            if raw_srr_stem(path) == run
        ]
        paths.extend(bare_paths)
    if len(paths) != 1:
        expected = f"source role {source_role}"
        if allow_bare_single_end_alias and source_role == "1":
            expected += " or suffixless single-end alias"
        raise RuntimeError(
            f"{sample_dir}: Smart-seq run {run} expected one {expected}, "
            f"found {len(paths)}"
        )
    if bare_paths:
        print(
            f"[uniscflow] Smart-seq run {run}: using suffixless "
            f"{paths[0].name} as single-end R1",
            file=sys.stderr,
        )
    return paths[0]


def smartseq_fastq_pair_for_run(
    sample_dir: Path,
    run: str,
) -> tuple[Path, Path | None]:
    assignment = load_sample_read_structure_assignment(sample_dir)
    if assignment:
        read1_role = raw_source_role(assignment.get("R1"))
        read2_role = raw_source_role(assignment.get("R2"))
        if read1_role.upper() == "NULL":
            raise RuntimeError(
                f"{sample_dir}: Smart-seq run-level manifest assignment has no biological R1"
            )
        read1 = source_fastq_for_run(
            sample_dir,
            run,
            read1_role,
            allow_bare_single_end_alias=(
                read1_role == "1" and read2_role.upper() == "NULL"
            ),
        )
        read2 = (
            None
            if read2_role.upper() == "NULL"
            else source_fastq_for_run(sample_dir, run, read2_role)
        )
    else:
        single = [
            path
            for path in raw_suffix_fastq_files(sample_dir, "SE")
            if raw_srr_stem(path) == run
        ]
        numeric = {
            role: [
                path
                for path in raw_suffix_fastq_files(sample_dir, role)
                if raw_srr_stem(path) == run
            ]
            for role in raw_numeric_source_roles(sample_dir)
        }
        numeric = {role: paths for role, paths in numeric.items() if paths}
        if len(single) == 1 and not numeric:
            read1, read2 = single[0], None
        elif not single and set(numeric) == {"1"} and len(numeric["1"]) == 1:
            read1, read2 = numeric["1"][0], None
        elif (
            not single
            and set(numeric) == {"1", "2"}
            and len(numeric["1"]) == len(numeric["2"]) == 1
        ):
            read1, read2 = numeric["1"][0], numeric["2"][0]
        else:
            raise RuntimeError(
                f"{sample_dir}: Smart-seq run {run} has unresolved biological FASTQ streams; "
                "a reviewed read_structure_assignment is required"
            )

    validate_fastq_record_shapes(
        [path for path in (read1, read2) if path is not None],
        f"{sample_dir}: Smart-seq run {run}",
    )
    if read2 is not None:
        validate_paired_fastq_streams(
            read1,
            read2,
            f"{sample_dir}: Smart-seq run {run}",
        )
    return read1, read2


def generate_run_as_cell_smartseq_inputs(
    args: argparse.Namespace,
    profile: dict,
    out_root: Path,
    sample_directories: list[Path],
    assignments: dict[str, dict],
    source_by_directory: dict[Path, str],
) -> tuple[list[dict[str, str]], list[Path]]:
    rows: list[dict[str, str]] = []
    remaining: list[Path] = []
    for sample_dir in sample_directories:
        source_alias = source_by_directory.get(sample_dir, sample_dir.name)
        assignment = assignments.get(source_alias) or {}
        if assignment.get("granularity") != "run_as_cell":
            remaining.append(sample_dir)
            continue

        mapper_dir = out_root / sample_dir.name / "mapper_inputs" / "starsolo"
        out_dir = mapper_dir / "starsolo_out"
        manifest = mapper_dir / "read_files_manifest.tsv"
        mapper_dir.mkdir(parents=True, exist_ok=True)
        remove_stale_mapper_command(mapper_dir)
        manifest_rows = []
        for run in assignment.get("run_accessions") or []:
            read1, read2 = smartseq_fastq_pair_for_run(sample_dir, run)
            manifest_rows.append(f"{read1}\t{read2 or '-'}\t{run}")
        if not manifest_rows:
            raise RuntimeError(
                f"{sample_dir}: run-as-cell classification produced an empty STARsolo manifest"
            )
        manifest.write_text("\n".join(manifest_rows) + "\n")

        sample_profile = copy.deepcopy(profile)
        sample_profile["smartseq_granularity"] = assignment
        granularity_audit = profile.get("smartseq_granularity_audit") or {}
        for key in (
            "reported_protocol",
            "computational_backend",
            "protocol_subtype",
        ):
            if granularity_audit.get(key):
                sample_profile[key] = granularity_audit[key]
        sample_profile["input_warnings"] = list(
            dict.fromkeys(
                [str(value) for value in sample_profile.get("input_warnings") or [] if str(value).strip()]
                + [
                    f"Smart-seq2 run-as-cell mapping: each SRR under {source_alias} is treated as one "
                    "cell/well. Matrix columns are SRR accessions; integrate them into biological sample "
                    "groups only with reviewed experiment metadata."
                ]
            )
        )
        write_json(mapper_dir / "platform_profile.json", sample_profile)
        script = mapper_dir / "command.sh"
        script.write_text(starsolo_smartseq_script(manifest, out_dir, args))
        executable(script)
        runs = list(assignment.get("run_accessions") or [])
        rows.append(
            {
                "project_id": f"PRJNA{args.project_id}",
                "sample": sample_dir.name,
                "source_sample_alias": source_alias,
                "sample_id": source_alias,
                "cell_id": "",
                "gsm_accession": source_alias,
                "gsm_accessions": source_alias,
                "condition": "",
                "platform": profile["name"],
                "reported_protocol": str(
                    sample_profile.get("reported_protocol") or ""
                ),
                "computational_backend": str(
                    sample_profile.get("computational_backend") or ""
                ),
                "protocol_subtype": str(
                    sample_profile.get("protocol_subtype") or ""
                ),
                "target": "starsolo",
                "requested_target": args.target,
                "fastq_dir": str(manifest),
                "mapper_input_dir": str(mapper_dir),
                "mapper_output_dir": str(out_dir),
                "sample_group_dir": "",
                "run_accessions": ",".join(runs),
                "excluded_run_accessions": "",
                "completion_receipt": str(mapper_dir / ".uniscflow_mapping_complete.json"),
                "status": "run_level_starsolo_smartseq_script_generated",
                "reason": f"preserved {len(runs)} SRRs as independent Smart-seq cell/well columns",
            }
        )
        print(
            f"{source_alias}: smartseq2 -> starsolo SmartSeq "
            f"(run_as_cell; cells={len(runs)})"
        )
    return rows, remaining


def generate_grouped_smartseq_inputs(
    args: argparse.Namespace,
    profile: dict,
    out_root: Path,
    sample_directories: list[Path],
    sample_map: dict[str, dict[str, str]],
    requested_target: str,
    preserved_rows: list[dict[str, str]] | None = None,
) -> int:
    grouped: dict[str, list[tuple[Path, dict[str, str]]]] = collections.defaultdict(list)
    for sample_dir in sample_directories:
        grouped[sample_map[sample_dir.name]["sample_id"]].append((sample_dir, sample_map[sample_dir.name]))

    reserved_mapper_dirs = {
        Path(str(row.get("mapper_input_dir"))).resolve(strict=False)
        for row in preserved_rows or []
        if str(row.get("mapper_input_dir") or "").strip()
    }
    mapper_rows: list[dict[str, str]] = []
    cell_rows: list[dict[str, str]] = []
    for sample_id, entries in sorted(grouped.items()):
        sample_group_dir = out_root / entries[0][1]["sample_dir_name"]
        mapper_dir = sample_group_dir / "mapper_inputs" / "starsolo"
        if mapper_dir.resolve(strict=False) in reserved_mapper_dirs:
            sample_group_dir = (
                out_root
                / f"sample_group__{entries[0][1]['sample_dir_name']}"
            )
            mapper_dir = sample_group_dir / "mapper_inputs" / "starsolo"
            if mapper_dir.resolve(strict=False) in reserved_mapper_dirs:
                raise SystemExit(
                    "--sample-map-tsv sample group output collides with a preserved "
                    f"mapper directory: {mapper_dir}"
                )
            print(
                "[uniscflow] WARNING: sample-map group name collided with an "
                "independent GSM mapper directory; using isolated group directory "
                f"{sample_group_dir.name}",
                file=sys.stderr,
            )
        out_dir = mapper_dir / "starsolo_out"
        manifest = mapper_dir / "read_files_manifest.tsv"
        mapper_dir.mkdir(parents=True, exist_ok=True)
        remove_stale_mapper_command(mapper_dir)
        if manifest.exists():
            manifest.unlink()
        write_json(mapper_dir / "platform_profile.json", profile)

        manifest_rows: list[str] = []
        seen_cell_ids: set[str] = set()
        group_runs: set[str] = set()
        group_gsms: set[str] = set()
        lane_lists = False
        for sample_dir, entry in sorted(entries, key=lambda item: item[0].name):
            cell_id = entry["cell_dir_name"]
            if cell_id in seen_cell_ids:
                raise SystemExit(f"--sample-map-tsv contains duplicate Smart-seq2 cell_id: {cell_id}")
            seen_cell_ids.add(cell_id)
            group_gsms.add(entry.get("gsm_accession") or sample_dir.name)
            selected_runs, excluded_runs = mapper_row_run_scope(
                sample_dir,
                args.filereport,
                {sample_dir.name, entry.get("gsm_accession") or ""},
            )
            if excluded_runs:
                raise RuntimeError(
                    f"{sample_dir}: grouped Smart-seq input cannot silently exclude run-level inputs"
                )
            group_runs.update(selected_runs)
            assignment = load_sample_read_structure_assignment(sample_dir)
            try:
                if assignment:
                    cell_fastq_dir, _ = create_assignment_canonical_fastqs(
                        cell_id,
                        sample_dir,
                        mapper_dir / "fastqs" / cell_id,
                        assignment,
                        reviewed_full_length=forced_smartseq2(profile, args),
                    )
                else:
                    cell_fastq_dir, _ = create_existing_role_canonical_fastqs(
                        cell_id,
                        sample_dir,
                        mapper_dir / "fastqs" / cell_id,
                    )
                pairs = smartseq_fastq_pairs(cell_fastq_dir)
            except RuntimeError as exc:
                raise SystemExit(
                    f"[uniscflow] ERROR: {sample_dir.name} (cell {cell_id} of sample {sample_id}) cannot be prepared "
                    f"for grouped Smart-seq2 mapping: {exc}"
                ) from exc
            if len(pairs) > 1:
                # one cell sequenced in several runs: one manifest row (one cell ID) whose files list the runs
                lane_lists = True
                pairs = [(
                    write_lane_list(cell_fastq_dir / f"{cell_id}_R1{LANE_LIST_SUFFIX}", [pair[0] for pair in pairs]),
                    write_lane_list(cell_fastq_dir / f"{cell_id}_R2{LANE_LIST_SUFFIX}", [pair[1] for pair in pairs])
                    if pairs[0][1] is not None
                    else None,
                )]
            for read1, read2 in pairs:
                manifest_rows.append(f"{read1}\t{read2 or '-'}\t{cell_id}")
            cell_rows.append(
                {
                    "project_id": f"PRJNA{args.project_id}",
                    "sample_id": sample_id,
                    "cell_id": entry["cell_id"],
                    "gsm_accession": sample_dir.name,
                    "condition": entry.get("condition", ""),
                    "platform": profile["name"],
                    "target": "starsolo",
                    "fastq_dir": str(sample_dir),
                    "mapper_input_dir": str(mapper_dir),
                    "mapper_output_dir": str(out_dir),
                    "sample_group_dir": str(sample_group_dir),
                    "status": "grouped_in_starsolo_smartseq_manifest",
                }
            )

        manifest.write_text("\n".join(manifest_rows) + "\n")
        script = mapper_dir / "command.sh"
        script.write_text(
            starsolo_smartseq_script(
                manifest,
                out_dir,
                args,
                lane_list_helper=write_lane_list_helper(mapper_dir, args) if lane_lists else None,
            )
        )
        executable(script)
        mapper_rows.append(
            {
                "project_id": f"PRJNA{args.project_id}",
                "sample": sample_id,
                "source_sample_alias": ",".join(sorted(group_gsms)),
                "sample_id": sample_id,
                "cell_id": "",
                "gsm_accession": "",
                "gsm_accessions": ",".join(sorted(group_gsms)),
                "condition": "",
                "platform": profile["name"],
                "reported_protocol": str(
                    profile.get("reported_protocol")
                    or dict(profile.get("smartseq_granularity_audit") or {}).get(
                        "reported_protocol"
                    )
                    or ""
                ),
                "computational_backend": str(
                    profile.get("computational_backend")
                    or dict(profile.get("smartseq_granularity_audit") or {}).get(
                        "computational_backend"
                    )
                    or ""
                ),
                "protocol_subtype": str(
                    profile.get("protocol_subtype")
                    or dict(profile.get("smartseq_granularity_audit") or {}).get(
                        "protocol_subtype"
                    )
                    or ""
                ),
                "target": "starsolo",
                "requested_target": requested_target,
                "fastq_dir": str(manifest),
                "mapper_input_dir": str(mapper_dir),
                "mapper_output_dir": str(out_dir),
                "sample_group_dir": str(sample_group_dir),
                "run_accessions": ",".join(sorted(group_runs)),
                "excluded_run_accessions": "",
                "completion_receipt": str(mapper_dir / ".uniscflow_mapping_complete.json"),
                "status": "sample_level_starsolo_smartseq_script_generated",
                "reason": f"grouped {len(entries)} well/cell directories into {len(manifest_rows)} manifest rows",
            }
        )
        print(
            f"{sample_id}: {profile['name']} -> starsolo SmartSeq "
            f"(sample_level_script_generated; cells={len(entries)} manifest_rows={len(manifest_rows)})"
        )

    annotate_cell_unit_review(mapper_rows, profile.get("smartseq_granularity_audit") or {})
    write_validation_manifest(out_root / "mapper_inputs_manifest.tsv", list(preserved_rows or []) + mapper_rows)
    write_sample_group_manifests(out_root, cell_rows)
    print(f"Wrote {out_root / 'mapper_inputs_manifest.tsv'}")
    print(f"Wrote {out_root / 'sample_groups.tsv'}")
    return 0


def salmon_manifest(sample: str, sample_dir: Path, out_dir: Path, args: argparse.Namespace) -> str:
    rows = ["sample\tread1\tread2"]
    r1_files = fastq_files(sample_dir, "R1")
    r2_files = fastq_files(sample_dir, "R2")
    if not r1_files:
        r1_files = sorted(sample_dir.glob("*.fastq.gz"))
    if r2_files and len(r1_files) != len(r2_files):
        raise RuntimeError(
            f"{sample_dir}: Salmon paired input has {len(r1_files)} R1 file(s) but {len(r2_files)} R2 file(s)"
        )
    paths = [*r1_files, *r2_files]
    if any("," in str(path) for path in paths):
        raise RuntimeError(f"{sample_dir}: Salmon input paths cannot contain commas")
    read1 = ",".join(str(path) for path in r1_files)
    read2 = ",".join(str(path) for path in r2_files)
    rows.append(f"{sample}\t{read1}\t{read2}")
    return "\n".join(rows) + "\n"


def salmon_script(sample: str, manifest_path: Path, out_dir: Path, args: argparse.Namespace) -> str:
    salmon_index = args.salmon_index or "/path/to/salmon_index"
    salmon_exe = env_executable("salmon")
    return (
        script_header()
        + require_command_block(salmon_exe)
        + f"# Review {manifest_path} before running. Smart-seq2 cell/sample identity often depends on GEO metadata.\n"
        + reset_output_dir_block(out_dir)
        + f"while IFS=$'\\t' read -r sample_id read1 read2; do\n"
        + "  [ \"$sample_id\" = sample ] && continue\n"
        + "  IFS=',' read -r -a read1_files <<< \"$read1\"\n"
        + "  if [ -n \"$read2\" ]; then\n"
        + "    IFS=',' read -r -a read2_files <<< \"$read2\"\n"
        + f"    {shlex.quote(salmon_exe)} quant -i {shlex.quote(str(salmon_index))} -l A -1 \"${{read1_files[@]}}\" -2 \"${{read2_files[@]}}\" -p {args.threads} -o {shlex.quote(str(out_dir))}/\"$sample_id\"\n"
        + "  else\n"
        + f"    {shlex.quote(salmon_exe)} quant -i {shlex.quote(str(salmon_index))} -l A -r \"${{read1_files[@]}}\" -p {args.threads} -o {shlex.quote(str(out_dir))}/\"$sample_id\"\n"
        + "  fi\n"
        + f"done < {shlex.quote(str(manifest_path))}\n"
    )


def star_featurecounts_script(sample: str, sample_dir: Path, out_dir: Path, args: argparse.Namespace) -> str:
    if not mapper_writes_bam(args, "star_featurecounts"):
        raise RuntimeError(
            f"{sample}: STAR + featureCounts requires an alignment file. "
            "Use --with-bam, or choose a STARsolo/SmartSeq target when available."
        )
    r1_files = [str(path) for path in fastq_files(sample_dir, "R1")]
    r2_files = [str(path) for path in fastq_files(sample_dir, "R2")]
    if not r1_files:
        r1_files = [str(path) for path in sorted(sample_dir.glob("*.fastq.gz"))]
    r1 = " ".join(shlex.quote(path) for path in r1_files) if r1_files else shell_glob(sample_dir, "*_R1_001.fastq.gz")
    r2 = " ".join(shlex.quote(path) for path in r2_files)
    star_index = args.star_index or "/path/to/star_index"
    genes_gtf = args.genes_gtf or "/path/to/genes.gtf"
    star_exe = env_executable("STAR")
    featurecounts_exe = env_executable("featureCounts")
    read_files_command = args.read_files_command or f"{env_executable('gzip')} -cd"
    bam = out_dir / "Aligned.sortedByCoord.out.bam"
    counts_dir = out_dir / "featurecounts"
    counts = counts_dir / "counts.txt"
    standard_matrix_dir = out_dir / "uniscflow_matrix"
    standardizer = Path(__file__).resolve().parent / "standardize_featurecounts_output.py"
    alignment_check = Path(__file__).resolve().parent / "check_star_featurecounts_input.py"
    cleanup_bam = "" if mapper_keeps_bam(args) else f"\nrm -f {shlex.quote(str(bam))}\n"
    paired = bool(r2_files)
    read_files_in = f"<({read_files_command} {r1})"
    if paired:
        read_files_in += f" <({read_files_command} {r2})"
    paired_args = " -p --countReadPairs -B -C" if paired else ""
    return (
        script_header()
        + star_open_file_limit_block()
        + require_command_block(star_exe, featurecounts_exe, "flock")
        + star_index_lock_block(star_index)
        + reset_output_dir_block(out_dir)
        + f"mkdir -p {shlex.quote(str(counts_dir))}\n\n"
        + f"{shlex.quote(star_exe)} \\\n"
        + f"  --runThreadN {args.threads} \\\n"
        + f"  --genomeDir {shlex.quote(str(star_index))} \\\n"
        + f"  --readFilesIn {read_files_in} \\\n"
        + "  --outSAMtype BAM SortedByCoordinate \\\n"
        + f"  --outFileNamePrefix {shlex.quote(str(out_dir) + '/')}\n\n"
        + f"{shlex.quote(sys.executable)} {shlex.quote(str(alignment_check))} \\\n"
        + f"  --output-dir {shlex.quote(str(out_dir))} \\\n"
        + f"  --samtools {shlex.quote(env_executable('samtools'))}\n\n"
        + f"{shlex.quote(featurecounts_exe)} \\\n"
        + f"  -T {args.threads} \\\n"
        + f"  -a {shlex.quote(str(genes_gtf))} \\\n"
        + "  -t exon \\\n"
        + "  -g gene_id \\\n"
        + f"  -o {shlex.quote(str(counts))}{paired_args} \\\n"
        + f"  {shlex.quote(str(bam))}\n\n"
        + f"{shlex.quote(sys.executable)} {shlex.quote(str(standardizer))} \\\n"
        + f"  --counts {shlex.quote(str(counts))} \\\n"
        + f"  --genes-gtf {shlex.quote(str(genes_gtf))} \\\n"
        + f"  --sample {shlex.quote(sample)} \\\n"
        + f"  --output-dir {shlex.quote(str(standard_matrix_dir))}\n"
        + cleanup_bam
    )


def manual_review_text(profile: dict, sample_dir: Path, prepared_inputs_note: str = "") -> str:
    prepared = f"\nPrepared inputs:\n{prepared_inputs_note}\n" if prepared_inputs_note else ""
    return (
        f"Platform profile: {profile['name']}\n"
        f"Family: {profile.get('family', 'unknown')}\n\n"
        "This platform requires dataset-specific barcode geometry, vendor files, or a cell/sample manifest.\n"
        "UniScFlow generated this directory so the dataset can be tracked, but mapping commands should be reviewed manually.\n\n"
        f"{prepared}"
        f"FASTQ directory: {sample_dir}\n"
    )


def skipped_bam_rescue_text(sample_dir: Path, reason: str) -> str:
    return (
        "UniScFlow skipped automatic BAM-rescue mapping for this sample.\n\n"
        "Reason:\n"
        f"{reason}\n\n"
        "The project can still proceed for other samples with usable raw CR/UR sequences and validated quality tags.\n"
        "This sample should be reviewed manually, redownloaded from an alternate source, or processed with a custom path.\n\n"
        f"BAM directory: {sample_dir}\n"
    )


def skipped_mapper_input_text(sample_dir: Path, reason: str) -> str:
    return (
        "UniScFlow skipped automatic mapper script generation for this sample.\n\n"
        "Reason:\n"
        f"{reason}\n\n"
        "The project can still proceed for other samples with complete mapper-ready inputs.\n"
        "This sample should be reviewed manually, redownloaded, or processed with a custom path.\n\n"
        f"Input directory: {sample_dir}\n"
    )


NON_GEX_LIBRARY_LABELS = {"vdj": "a V(D)J (T/B-cell receptor) library", "feature_barcode": "a feature-barcode library"}
# library types of the platform report's modality audit (sample_modality.py), as the halt guidance names them
RECORDED_NON_GEX_MODALITY_NAMES = {
    "vdj": "V(D)J",
    "adt": "ADT",
    "hto": "HTO",
    "cmo": "CMO",
    "crispr": "CRISPR guide",
    "feature_barcode_companion": "a feature-barcode companion library",
    "atac": "ATAC",
    "spatial": "spatial",
    "bulk_rna": "bulk RNA",
    "genomic_non_gex": "a genomic library",
}


def recorded_non_gex_modality(args: argparse.Namespace, sample: str) -> str:
    """The non-GEX library type the platform report's modality audit recorded for a sample ('' when none).

    Only a forced run maps such a sample: an automatic run leaves explicitly non-GEX samples out.
    """
    report = load_platform_inference_report(getattr(args, "platform_inference_json", None))
    audit = report.get("sample_modality_filter")
    for row in (audit.get("assignments") or []) if isinstance(audit, dict) else []:
        if (
            isinstance(row, dict)
            and str(row.get("sample") or "").upper() == str(sample).upper()
            and row.get("action") == "exclude_non_gex"
        ):
            return str(row.get("modality") or "")
    return ""


def non_gex_library_text(sample_dir: Path, exc: NonGexLibraryDetected, recorded_modality: str = "") -> str:
    if recorded_modality:
        provenance = (
            "The GEO/ENA records already identify this library as "
            f"{RECORDED_NON_GEX_MODALITY_NAMES.get(recorded_modality, recorded_modality)}; --force-platform mapped "
            "the selection as gene expression, and the read-content screen stopped this sample."
        )
    else:
        provenance = "The GEO/ENA metadata did not identify the library type, so it was measured from the reads."
    return (
        f"UniScFlow did not map this sample: its reads are {NON_GEX_LIBRARY_LABELS.get(exc.modality, exc.modality)}, "
        "not gene expression.\n\n"
        "Reason:\n"
        f"{exc}\n\n"
        f"{provenance} The sample "
        "shares the cell barcodes of its gene-expression library and needs an assay-specific tool "
        "(for example Cell Ranger vdj or a feature-barcode counter), which UniScFlow does not run.\n\n"
        f"Input directory: {sample_dir}\n"
    )


def write_non_gex_library_endpoint(out_root: Path, sample: str, exc: NonGexLibraryDetected) -> None:
    endpoint_dir = out_root / "sample_route_endpoints"
    endpoint_dir.mkdir(parents=True, exist_ok=True)
    write_json(
        endpoint_dir / f"{safe_path_part(sample)}.json",
        {
            "sample": sample,
            "endpoint": "unsupported_stop",
            "halt_type": "non_target_data",
            "selected_platform": f"non-GEX:{exc.modality}",
            "reason": str(exc),
            "evidence": exc.evidence,
            "action": "No mapper command was generated for this sample; the other samples were prepared as usual.",
        },
    )


def sample_dirs(fastq_root: Path, project_id: str) -> list[Path]:
    project_dir = fastq_root / f"prjna{project_id}"
    if not project_dir.exists():
        raise SystemExit(f"FASTQ project directory does not exist: {project_dir}")
    scope_manifest = project_dir / "sample_alias_directory_map.tsv"
    if scope_manifest.exists():
        scoped_names = sorted(set(sample_alias_directory_map(project_dir).values()))
        try:
            scoped_paths = [safe_child(project_dir, name) for name in scoped_names]
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        missing = [path.name for path in scoped_paths if not path.is_dir()]
        if missing:
            raise SystemExit(
                "Current sample scope refers to missing input directories: " + ", ".join(missing[:10])
            )
        linked = [path.name for path in scoped_paths if path.is_symlink()]
        if linked:
            raise SystemExit("Current sample scope contains symlinked directories: " + ", ".join(linked[:10]))
        return scoped_paths
    return sorted(
        path
        for path in project_dir.iterdir()
        if path.is_dir() and not path.is_symlink() and not path.name.endswith("_output")
    )


def sample_alias_directory_map(project_dir: Path) -> dict[str, str]:
    manifest = project_dir / "sample_alias_directory_map.tsv"
    if not manifest.exists():
        return {}
    with manifest.open(newline="") as handle:
        return {
            (row.get("source_sample_alias") or "").strip(): (row.get("sample_directory") or "").strip()
            for row in csv.DictReader(handle, delimiter="\t")
            if (row.get("source_sample_alias") or "").strip() and (row.get("sample_directory") or "").strip()
        }


def selected_sample_dirs(
    sample_directories: list[Path], sample_alias: str | None, filereport: Path | None = None,
) -> list[Path]:
    if not sample_alias:
        return sample_directories
    selected = {value.strip() for value in sample_alias.split(",") if value.strip()}
    by_name = {path.name: path for path in sample_directories}
    aliases = sample_alias_directory_map(sample_directories[0].parent) if sample_directories else {}
    # Acquisition may resolve a BioSample/SRA sample accession to a GSM directory.
    # Resolve only missing accessions with one current alias and exactly matching runs.
    unresolved = {
        name for name in selected
        if aliases.get(name, name) not in by_name
        and re.fullmatch(r"(?:SAM[NED]|[SED]RS)\d+", name)
    }
    if unresolved and filereport is not None and filereport.is_file():
        candidates: dict[str, dict[str, set[str]]] = {}
        invalid: set[str] = set()
        owners: dict[str, set[str]] = {}
        with filereport.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                run = (row.get("run_accession") or "").strip().upper()
                source = (row.get(".uniscflow_resolved_sample_alias") or "").strip()
                matched = unresolved.intersection(
                    (row.get(key) or "").strip()
                    for key in ("sample_accession", "secondary_sample_accession")
                )
                if source.upper() in {"NA", "NAN", "NONE"}:
                    source = ""
                if not re.fullmatch(r"SRR\d+", run) or not source:
                    invalid.update(matched)
                    if re.fullmatch(r"SRR\d+", run):
                        owners.setdefault(run, set()).add("")
                    continue
                owners.setdefault(run, set()).add(source)
                if ACTIVE_RUN_ACCESSIONS and run not in ACTIVE_RUN_ACCESSIONS:
                    continue
                directory = aliases.get(source, source)
                for accession in matched:
                    candidates.setdefault(accession, {}).setdefault(directory, set()).add(run)
        for accession, destinations in candidates.items():
            if accession in invalid or len(destinations) != 1:
                continue
            directory, runs = next(iter(destinations.items()))
            if any(len(owners[run]) != 1 or "" in owners[run] for run in runs):
                continue
            if directory in by_name and set(sample_raw_run_accessions(by_name[directory])) == runs:
                aliases[accession] = directory
    resolved = {aliases.get(name, name) for name in selected}
    missing = sorted(resolved - set(by_name))
    if missing:
        preview = ", ".join(missing[:10])
        suffix = "..." if len(missing) > 10 else ""
        raise SystemExit(f"--sample-alias FASTQ directories were not found: {preview}{suffix}")
    return sorted(by_name[name] for name in resolved)


def active_sample_modality_filter(args: argparse.Namespace, platform: str) -> dict:
    report = load_platform_inference_report(args.platform_inference_json)
    if not report:
        return {}
    if not platform_inference_report_matches_platform_scope(report, args, platform):
        return {}
    audit = report.get("sample_modality_filter")
    if not isinstance(audit, dict) or not audit.get("filter_applied"):
        return {}
    mapping_samples = {
        str(value).strip()
        for value in audit.get("mapping_samples") or []
        if str(value).strip()
    }
    if not mapping_samples:
        raise SystemExit(
            "Scope-matched platform report enabled sample-modality filtering but listed zero GEX samples"
        )
    return audit


def active_sample_platform_routing(args: argparse.Namespace, platform: str) -> dict:
    report = load_platform_inference_report(args.platform_inference_json)
    if not report:
        return {}
    audit = report.get("sample_platform_routing")
    has_active_routing = isinstance(audit, dict) and bool(audit.get("routing_applied"))
    if not platform_inference_report_matches_platform_scope(report, args, platform):
        if has_active_routing:
            raise SystemExit(
                "sample-platform routing report no longer matches the current input scope"
            )
        return {}
    if not has_active_routing:
        return {}
    if normalize_platform(str(audit.get("mapping_platform") or "")) != normalize_platform(platform):
        raise SystemExit(
            "Scope-matched sample-platform routing report does not match the requested mapper platform"
        )
    if audit.get("strict_project_success") is not True or audit.get("exact_sample_scope") is not True:
        raise SystemExit(
            "sample-platform routing report is not a strict exact-scope project decision"
        )
    routes = audit.get("routes") or []
    if not isinstance(routes, list) or not routes:
        raise SystemExit("sample-platform routing report contains no sample routes")
    route_by_sample: dict[str, dict] = {}
    for route in routes:
        if not isinstance(route, dict):
            raise SystemExit("sample-platform routing report contains a non-object route")
        sample = str(route.get("sample") or "").strip()
        if not sample or sample in route_by_sample:
            raise SystemExit(
                "sample-platform routing report contains an empty or duplicate sample route"
            )
        route_by_sample[sample] = route
    route_samples = set(route_by_sample)
    declared_route_scope = {
        str(value).strip()
        for value in audit.get("route_selected_samples") or []
        if str(value).strip()
    }
    if declared_route_scope and declared_route_scope != route_samples:
        raise SystemExit(
            "sample-platform routing route_selected_samples do not match route rows"
        )
    parent_samples = {
        str(value).strip()
        for value in audit.get("parent_selected_samples") or []
        if str(value).strip()
    } or route_samples
    current_scope = current_mapper_sample_scope(args)
    if {value.upper() for value in current_scope} != {
        value.upper() for value in parent_samples
    }:
        raise SystemExit(
            "sample-platform routing parent scope does not match the current filereport GSM scope"
        )
    modality = report.get("sample_modality_filter") or {}
    excluded = set(modality.get("excluded_samples") or [])
    explicit_excluded = {row.get("sample") for row in modality.get("assignments") or []
                         if row.get("action") == "exclude_non_gex"}
    validated_modality_partition = bool(
        modality.get("filter_applied") and not modality.get("ambiguous_samples")
        and declared_route_scope == route_samples
        and set(modality.get("mapping_samples") or []) == route_samples
        and excluded == explicit_excluded and not (route_samples & excluded)
        and route_samples | excluded == parent_samples
    )
    for source, selected in report_selected_sample_scopes(report):
        if (validated_modality_partition
                and source in {"sample-scope arbitration", "GEO sample audit"}
                and selected == route_samples):
            continue
        if {value.upper() for value in selected} != {value.upper() for value in parent_samples}:
            raise SystemExit(f"sample-platform routes do not exactly cover {source}")

    raw_mapping_samples = [
        str(value).strip()
        for value in audit.get("mapping_samples") or []
        if str(value).strip()
    ]
    if len(raw_mapping_samples) != len(set(raw_mapping_samples)):
        raise SystemExit("sample-platform routing report contains duplicate mapping samples")
    mapping_samples = set(raw_mapping_samples)
    if not mapping_samples:
        raise SystemExit(
            "Scope-matched sample-platform routing report enabled routing but listed zero mapping samples"
        )
    expected_mapping = {
        sample
        for sample, route in route_by_sample.items()
        if route.get("endpoint") == "automatic_mapping"
        and normalize_platform(str(route.get("selected_platform") or ""))
        == normalize_platform(platform)
    }
    if mapping_samples != expected_mapping:
        raise SystemExit(
            "sample-platform routing mapping_samples do not match automatic route rows"
        )
    expected_terminal = {
        sample for sample, route in route_by_sample.items()
        if route.get("endpoint") in {"documented_halt", "non_target_stop", "unsupported_stop"}
    }
    expected_review = {
        sample for sample, route in route_by_sample.items()
        if route.get("endpoint") == "needs_review"
    }
    terminal_samples = {
        str(value).strip()
        for value in audit.get("terminal_samples") or []
        if str(value).strip()
    }
    review_samples = {
        str(value).strip()
        for value in audit.get("needs_review_samples") or []
        if str(value).strip()
    }
    if terminal_samples != expected_terminal or review_samples != expected_review:
        raise SystemExit(
            "sample-platform routing terminal/review summaries do not match route rows"
        )
    return audit


def filter_sample_dirs_by_modality(
    sample_directories: list[Path],
    audit: dict,
) -> list[Path]:
    if not audit:
        return sample_directories
    by_name = {path.name: path for path in sample_directories}
    aliases = sample_alias_directory_map(sample_directories[0].parent) if sample_directories else {}
    requested = {
        str(value).strip()
        for value in audit.get("mapping_samples") or []
        if str(value).strip()
    }
    resolved = {aliases.get(name, name) for name in requested}
    missing = sorted(resolved - set(by_name))
    if missing:
        raise SystemExit(
            "GEX samples from the scope-matched modality report were not found in the selected FASTQ "
            "directories: " + ", ".join(missing[:10])
        )
    return sorted(by_name[name] for name in resolved)


def filter_sample_dirs_by_platform_routing(
    sample_directories: list[Path],
    audit: dict,
) -> list[Path]:
    if not audit:
        return sample_directories
    by_name = {path.name: path for path in sample_directories}
    aliases = sample_alias_directory_map(sample_directories[0].parent) if sample_directories else {}
    requested = {
        str(value).strip()
        for value in audit.get("mapping_samples") or []
        if str(value).strip()
    }
    resolved = {aliases.get(name, name) for name in requested}
    missing = sorted(resolved - set(by_name))
    if missing:
        raise SystemExit(
            "Mapping samples from the scope-matched sample-platform routing report were not found "
            "in the selected FASTQ directories: " + ", ".join(missing[:10])
        )
    return sorted(by_name[name] for name in resolved)


def write_sample_modality_manifest(path: Path, audit: dict) -> None:
    fieldnames = ["sample", "modality", "action", "evidence"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for source in audit.get("assignments") or []:
            row = dict(source)
            evidence = row.get("evidence") or []
            if isinstance(evidence, str):
                evidence = [evidence]
            row["evidence"] = " | ".join(str(value) for value in evidence if str(value).strip())
            writer.writerow(row)


def write_sample_platform_routing_artifacts(
    out_root: Path,
    audit: dict,
    profiles_dir: Path,
) -> None:
    fieldnames = [
        "sample",
        "selected_platform",
        "endpoint",
        "return_code",
        "run_level_fallback_used",
        "reason",
    ]
    manifest = out_root / "sample_platform_routing.tsv"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for route in audit.get("routes") or []:
            writer.writerow(route)

    endpoint_dir = out_root / "sample_route_endpoints"
    if endpoint_dir.exists():
        shutil.rmtree(endpoint_dir)
    endpoint_dir.mkdir(parents=True, exist_ok=True)
    for route in audit.get("routes") or []:
        if route.get("endpoint") == "automatic_mapping":
            continue
        payload = dict(route)
        platform = normalize_platform(str(route.get("selected_platform") or ""))
        profile_path = profiles_dir / f"{platform}.json"
        if profile_path.is_file():
            try:
                profile = json.loads(profile_path.read_text())
            except (OSError, json.JSONDecodeError):
                profile = {}
            if profile.get("halt_guidance"):
                payload["halt_guidance"] = profile["halt_guidance"]
        payload["action"] = sample_route_endpoint_action(route, bool(payload.get("halt_guidance")))
        write_json(
            endpoint_dir / f"{safe_path_part(str(route.get('sample') or 'unassigned'))}.json",
            payload,
        )


# documented-halt endpoints without a platform profile (and so without halt_guidance)
DOCUMENTED_HALT_ENDPOINT_STEPS = {
    "10x_flex": "run Cell Ranger multi with the matching probe set and sample/probe-barcode configuration",
    "10x_missing_transcript_read": "obtain a complete FASTQ/BAM source containing the transcript read",
    "custom_plate_umi_manual_preprocessing": (
        "recover the experiment-specific barcode/plate-ID map and demultiplex with the study's own pipeline"
    ),
}


def sample_route_endpoint_action(route: dict, has_guidance: bool = True) -> str:
    """What to do with a GSM that sample-level routing did not map, by its endpoint."""
    endpoint = str(route.get("endpoint") or "")
    platform = str(route.get("selected_platform") or "")
    sample = str(route.get("sample") or "")
    if endpoint == "non_target_stop":
        return (
            f"No mapper command was generated for this sample: {platform} is outside UniScFlow's single-cell "
            "whole-transcriptome scope. Leave it out of --sample-alias; rerunning it does not produce a matrix."
        )
    if endpoint == "unsupported_stop":
        return (
            f"No mapper command was generated for this sample: UniScFlow has no validated route for {platform}. "
            "Leave it out of --sample-alias and process it with an assay-specific workflow."
        )
    if endpoint == "documented_halt":
        step = (
            "follow halt_guidance" if has_guidance
            else DOCUMENTED_HALT_ENDPOINT_STEPS.get(platform.lower(), "process it with the platform's own workflow")
        )
        return (
            f"No mapper command was generated for this sample: {platform} needs platform-specific preprocessing; "
            f"{step}. The other GSMs were prepared as usual."
        )
    return (
        "No mapper command was generated for this sample: its platform evidence is unresolved (see "
        "sample_platform_routing.tsv). Rerun it on its own with "
        + (f"--sample-alias {sample}" if sample else "--sample-alias naming it")
        + " and follow the next step that run names."
    )


def apply_sample_modality_profile(profile: dict, audit: dict) -> dict:
    if not audit:
        return profile
    adjusted = dict(profile)
    adjusted["sample_modality_filter"] = audit
    if audit.get("filter_applied"):
        excluded_modalities = []
        ambiguous_samples = []
        for row in audit.get("assignments") or []:
            if row.get("action") == "exclude_non_gex":
                excluded_modalities.append(f"{row.get('sample')} ({row.get('modality')})")
            elif row.get("action") == "manual_review":
                ambiguous_samples.append(str(row.get("sample") or "").strip())
        modality_warnings = []
        if excluded_modalities:
            modality_warnings.append(
                "Explicit non-GEX companion libraries were excluded from GEX mapping: "
                + ", ".join(excluded_modalities)
                + ". Review sample_modality_assignment.tsv before downstream analysis."
            )
        if ambiguous_samples:
            modality_warnings.append(
                "Ambiguous companion libraries were not mapped and require manual review: "
                + ", ".join(value for value in ambiguous_samples if value)
                + ". Explicitly identified GEX samples were mapped independently; review "
                "sample_modality_assignment.tsv before downstream analysis."
            )
        adjusted["input_warnings"] = list(
            dict.fromkeys(
                [str(value) for value in adjusted.get("input_warnings") or [] if str(value).strip()]
                + modality_warnings
            )
        )
    return adjusted


def apply_sample_platform_routing_profile(profile: dict, audit: dict) -> dict:
    if not audit:
        return profile
    adjusted = dict(profile)
    adjusted["sample_platform_routing"] = audit
    terminal = [str(value) for value in audit.get("terminal_samples") or [] if str(value)]
    review = [str(value) for value in audit.get("needs_review_samples") or [] if str(value)]
    warnings = []
    if terminal:
        warnings.append(
            "Cross-GSM platform reconciliation assigned explicit non-mapping endpoints to: "
            + ", ".join(terminal)
            + ". Review sample_platform_routing.tsv and sample_route_endpoints before downstream analysis."
        )
    if review:
        warnings.append(
            "Cross-GSM platform reconciliation left these samples for manual review and generated no "
            "mapper commands for them: " + ", ".join(review) + "."
        )
    adjusted["input_warnings"] = list(
        dict.fromkeys(
            [str(value) for value in adjusted.get("input_warnings") or [] if str(value).strip()]
            + warnings
        )
    )
    return adjusted


def rekey_sample_map_for_safe_directories(
    sample_map: dict[str, dict[str, str]],
    project_dir: Path,
) -> dict[str, dict[str, str]]:
    aliases = sample_alias_directory_map(project_dir)
    rekeyed: dict[str, dict[str, str]] = {}
    for source_alias, entry in sample_map.items():
        directory_name = aliases.get(source_alias, source_alias)
        if directory_name in rekeyed:
            raise SystemExit(f"Multiple --sample-map-tsv aliases resolve to FASTQ directory {directory_name}")
        rekeyed[directory_name] = entry
    return rekeyed


def write_validation_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "project_id",
        "sample",
        "source_sample_alias",
        "sample_id",
        "cell_id",
        "gsm_accession",
        "gsm_accessions",
        "condition",
        "platform",
        "reported_protocol",
        "computational_backend",
        "protocol_subtype",
        "target",
        "requested_target",
        "fastq_dir",
        "mapper_input_dir",
        "mapper_output_dir",
        "sample_group_dir",
        "run_accessions",
        "excluded_run_accessions",
        "completion_receipt",
        "status",
        "reason",
    ]
    if any(row.get("cell_unit_review") for row in rows):
        fieldnames.append("cell_unit_review")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def annotate_cell_unit_review(rows: list[dict[str, str]], audit: dict) -> None:
    """Record on new Smart-seq2 rows whether a user review mapped their GSMs (cell_unit_review); rows carried over
    from an earlier run keep their value."""
    by_sample = {str(item.get("sample")): item for item in audit.get("assignments") or []}
    if not any(item.get("reviewed_cell_unit") for item in by_sample.values()):
        return
    for row in rows:
        if "cell_unit_review" in row or (row.get("platform") or "") != "smartseq2":
            continue
        samples = [value.strip() for value in re.split(r"[,;]", row.get("gsm_accessions") or "") if value.strip()]
        found = [by_sample.get(sample) for sample in samples] or [
            by_sample.get(row.get("gsm_accession") or "") or by_sample.get(row.get("sample") or "")
        ]
        row["cell_unit_review"] = smartseq_granularity.cell_unit_review_of(
            [item for item in found if item] if all(found) else []
        )


def read_validation_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def merge_route_metadata(routes: list[dict]) -> dict:
    """Merge sample-scoped metadata without promoting shared text to GSM evidence."""
    metadata_rows = [route.get("metadata") or {} for route in routes]
    merged = copy.deepcopy(metadata_rows[0]) if metadata_rows else {}
    merged_extra = merged.setdefault("extra", {})
    merged_plate = merged_extra.setdefault("plate_context", {})
    for metadata in metadata_rows[1:]:
        extra = metadata.get("extra") or {}
        plate = extra.get("plate_context") or {}
        for key, value in plate.items():
            if isinstance(value, dict):
                target = merged_plate.setdefault(key, {})
                if isinstance(target, dict):
                    target.update(copy.deepcopy(value))
            elif isinstance(value, list):
                target = merged_plate.setdefault(key, [])
                if isinstance(target, list):
                    for item in value:
                        if item not in target:
                            target.append(copy.deepcopy(item))
    merged_extra["smartseq_context"] = merged_plate
    return merged


def route_specific_platform_report(
    report: dict,
    routing: dict,
    platform: str,
    samples: list[str],
) -> dict:
    selected = set(samples)
    routes = [
        copy.deepcopy(route)
        for route in routing.get("routes") or []
        if str(route.get("sample") or "") in selected
    ]
    if len(routes) != len(selected):
        found = {str(route.get("sample") or "") for route in routes}
        raise RuntimeError(
            f"mixed route {platform} is missing sample records: "
            + ", ".join(sorted(selected - found))
        )
    child = copy.deepcopy(report)
    child["selected_platform"] = platform
    child["status"] = "ok"
    child["reason"] = (
        f"sample-scoped mixed-project route for {platform}: "
        + ", ".join(sorted(selected))
    )
    child["metadata"] = merge_route_metadata(routes)
    # Child reports retain the parent fingerprint and its validated GEO scope.
    parent_geo_scope = ((report.get("metadata") or {}).get("extra") or {}).get(
        "geo_sample_audit_scope"
    )
    if parent_geo_scope:
        child["metadata"].setdefault("extra", {})["geo_sample_audit_scope"] = (
            copy.deepcopy(parent_geo_scope)
        )
    if len(routes) == 1:
        child["fastq"] = copy.deepcopy(routes[0].get("fastq") or {})
    else:
        child["fastq"] = {
            "source": "mixed_route",
            "platform": None,
            "label": "sample-scoped FASTQ decisions retained in route records",
            "confidence": 0.0,
            "family": None,
            "evidence": [],
            "actionable": False,
            "subtype": None,
            "extra": {},
        }
    child["sample_platform_routing"] = {
        "schema_version": int(routing.get("schema_version") or 1),
        "status": "routed_single_automatic_platform",
        "routing_applied": True,
        "strict_project_success": True,
        "exact_sample_scope": True,
        "mapping_platform": platform,
        "mapping_samples": sorted(selected),
        "mapping_groups": {platform: sorted(selected)},
        "terminal_samples": [],
        "needs_review_samples": [],
        "automatic_platforms": [platform],
        "routes": routes,
        "parent_selected_samples": sorted({
            str(route.get("sample") or "").strip()
            for route in routing.get("routes") or []
            if str(route.get("sample") or "").strip()
        }),
        "route_selected_samples": sorted(selected),
        "parent_mixed_routing_status": routing.get("status"),
    }
    child["parent_sample_platform_routing"] = copy.deepcopy(routing)
    return child


def cli_with_replaced_option(argv: list[str], flag: str, value: str | None) -> list[str]:
    result: list[str] = []
    index = 0
    while index < len(argv):
        if argv[index] == flag:
            index += 2
            continue
        result.append(argv[index])
        index += 1
    if value is not None:
        result.extend([flag, value])
    return result


def mixed_route_resume_state(
    state: dict,
    project_id: str,
    platform: str,
    samples: list[str],
) -> dict:
    child = copy.deepcopy(state)
    child["project_id"] = f"PRJNA{project_id}"
    selected = set(samples)
    child["completed_entries"] = [
        copy.deepcopy(entry)
        for entry in state.get("completed_entries") or []
        if normalize_platform(str(entry.get("platform") or "")) == platform
        and not entry.get("terminal_endpoint")
        and selected.intersection(entry.get("sample_aliases") or [])
    ]
    child["completed_runs"] = sorted({
        run
        for entry in child["completed_entries"]
        for run in entry.get("run_accessions") or []
    })
    child["all_selected_runs_complete"] = False
    return child


def resumed_manifest_row(entry: dict) -> dict[str, str] | None:
    row = copy.deepcopy(entry.get("manifest_row") or {})
    if not row:
        return None
    if entry.get("terminal_endpoint"):
        row["status"] = row.get("status") or "manual_review_required"
        row["completion_receipt"] = ""
    else:
        row["status"] = "validated_existing_output"
        row["completion_receipt"] = entry.get("receipt") or row.get("completion_receipt") or ""
    row["reason"] = entry.get("validation_reason") or row.get("reason") or "validated existing endpoint"
    row["run_accessions"] = ",".join(entry.get("run_accessions") or [])
    return row


def route_terminal_manifest_row(
    args: argparse.Namespace,
    route: dict,
    out_root: Path,
) -> dict[str, str]:
    sample = str(route.get("sample") or "").strip()
    platform = normalize_platform(str(route.get("selected_platform") or ""))
    endpoint = str(route.get("endpoint") or "needs_review")
    project_dir = Path(args.fastq_root) / f"prjna{args.project_id}"
    directory_name = sample_alias_directory_map(project_dir).get(sample, sample)
    sample_dir = project_dir / directory_name
    runs = filereport_run_accessions_for_aliases(args.filereport, {sample})
    if not runs:
        raise RuntimeError(f"terminal sample route {sample} has no selected SRR scope")
    status = (
        "non_target_bulk_rna"
        if platform == "non_target_bulk_rna"
        else "manual_review_required"
    )
    mapper_dir = out_root / "sample_route_endpoints" / safe_path_part(sample)
    return {
        "project_id": f"PRJNA{args.project_id}",
        "sample": directory_name,
        "source_sample_alias": sample,
        "sample_id": sample,
        "cell_id": "",
        "gsm_accession": sample,
        "gsm_accessions": sample,
        "condition": "",
        "platform": platform,
        "target": "manual_review",
        "requested_target": args.target,
        "fastq_dir": str(sample_dir),
        "mapper_input_dir": str(mapper_dir),
        "mapper_output_dir": "",
        "sample_group_dir": "",
        "run_accessions": ",".join(runs),
        "excluded_run_accessions": "",
        "completion_receipt": "",
        "status": status,
        "reason": f"{endpoint}: {route.get('reason') or 'sample-specific terminal endpoint'}",
    }


def report_selected_sample_scopes(report: dict) -> list[tuple[str, set[str]]]:
    """Return independently recorded selected-GSM scopes when present."""
    scopes: list[tuple[str, set[str]]] = []
    scope = report.get("scope") or {}
    if isinstance(scope, dict) and scope.get("sample_aliases"):
        scopes.append((
            "scope fingerprint",
            {str(value).strip() for value in scope["sample_aliases"] if str(value).strip()},
        ))
    arbitration = report.get("sample_scope_arbitration") or {}
    if isinstance(arbitration, dict) and arbitration.get("selected_samples"):
        scopes.append((
            "sample-scope arbitration",
            {
                str(value).strip()
                for value in arbitration["selected_samples"]
                if str(value).strip()
            },
        ))
    metadata = report.get("metadata") or {}
    extra = metadata.get("extra") if isinstance(metadata, dict) else {}
    geo_scope = extra.get("geo_sample_audit_scope") if isinstance(extra, dict) else {}
    if isinstance(geo_scope, dict) and geo_scope.get("selected_samples"):
        scopes.append((
            "GEO sample audit",
            {
                str(value).strip()
                for value in geo_scope["selected_samples"]
                if str(value).strip()
            },
        ))
    return scopes


def validated_mixed_route_groups(report: dict, routing: dict) -> dict[str, list[str]]:
    """Validate a strict mixed route plan before creating any mapper artifacts."""
    if routing.get("strict_project_success") is not True:
        raise SystemExit("mixed-platform route is not marked strict_project_success=true")

    routes = routing.get("routes") or []
    if not isinstance(routes, list) or not routes:
        raise SystemExit("mixed-platform route plan has no sample routes")
    route_by_sample: dict[str, dict] = {}
    for route in routes:
        if not isinstance(route, dict):
            raise SystemExit("mixed-platform route plan contains a non-object route")
        sample = str(route.get("sample") or "").strip()
        if not sample:
            raise SystemExit("mixed-platform route plan contains an empty sample")
        if sample in route_by_sample:
            raise SystemExit(f"mixed-platform route plan contains duplicate sample: {sample}")
        route_by_sample[sample] = route
    route_samples = set(route_by_sample)
    for source, selected in report_selected_sample_scopes(report):
        if selected != route_samples:
            missing = ",".join(sorted(selected - route_samples)) or "none"
            extra = ",".join(sorted(route_samples - selected)) or "none"
            raise SystemExit(
                f"mixed-platform routes do not exactly cover {source}: "
                f"missing={missing};extra={extra}"
            )

    groups = {
        normalize_platform(str(platform)): sorted({
            str(sample).strip() for sample in samples if str(sample).strip()
        })
        for platform, samples in (routing.get("mapping_groups") or {}).items()
        if normalize_platform(str(platform)) and samples
    }
    if len(groups) < 2:
        raise SystemExit("mixed-platform route plan must contain at least two automatic platforms")
    seen: set[str] = set()
    for platform, samples in sorted(groups.items()):
        overlap = seen & set(samples)
        if overlap:
            raise SystemExit(
                f"mixed-platform route plan assigns GSMs to multiple platforms: {','.join(sorted(overlap))}"
            )
        seen.update(samples)
        for sample in samples:
            route = route_by_sample.get(sample) or {}
            if route.get("endpoint") != "automatic_mapping":
                raise SystemExit(
                    f"mixed-platform mapping group contains non-automatic sample: {sample}"
                )
            if normalize_platform(str(route.get("selected_platform") or "")) != platform:
                raise SystemExit(
                    f"mixed-platform mapping group disagrees with sample route: {sample}"
                )

    expected_mapping = {
        sample
        for sample, route in route_by_sample.items()
        if route.get("endpoint") == "automatic_mapping"
    }
    if seen != expected_mapping:
        raise SystemExit("mixed-platform mapping groups do not exactly cover automatic sample routes")
    declared_mapping = {
        str(sample).strip()
        for sample in routing.get("mapping_samples") or []
        if str(sample).strip()
    }
    if declared_mapping != expected_mapping:
        raise SystemExit("mixed-platform mapping_samples do not exactly cover automatic sample routes")

    expected_terminal = {
        sample
        for sample, route in route_by_sample.items()
        if route.get("endpoint") in {"documented_halt", "non_target_stop", "unsupported_stop"}
    }
    declared_terminal = {
        str(sample).strip()
        for sample in routing.get("terminal_samples") or []
        if str(sample).strip()
    }
    if declared_terminal != expected_terminal:
        raise SystemExit("mixed-platform terminal_samples do not exactly cover terminal sample routes")
    unresolved = {
        sample
        for sample, route in route_by_sample.items()
        if route.get("endpoint") not in {
            "automatic_mapping", "documented_halt", "non_target_stop", "unsupported_stop"
        }
    }
    declared_review = {
        str(sample).strip()
        for sample in routing.get("needs_review_samples") or []
        if str(sample).strip()
    }
    if unresolved or declared_review:
        raise SystemExit(
            "mixed-platform route contains unresolved GSMs; refusing strict project success: "
            + ", ".join(sorted(unresolved | declared_review))
        )
    return groups


def generate_mixed_platform_inputs(args: argparse.Namespace) -> int:
    if args.target != "auto":
        raise SystemExit(
            "mixed_automatic requires --target auto so each sample route can use its own "
            "validated platform default"
        )
    report = load_platform_inference_report(args.platform_inference_json)
    if not report or not platform_inference_report_matches_platform_scope(
        report, args, MIXED_AUTOMATIC_PLATFORM
    ):
        raise SystemExit(
            "mixed_automatic requires a current scope-matched platform inference report"
        )
    routing = report.get("sample_platform_routing") or {}
    if (
        routing.get("status") != "routed_multiple_automatic_platforms"
        or not routing.get("routing_applied")
        or normalize_platform(str(routing.get("mapping_platform") or ""))
        != MIXED_AUTOMATIC_PLATFORM
    ):
        raise SystemExit("platform report does not contain an executable mixed-platform route plan")
    groups = validated_mixed_route_groups(report, routing)
    current_scope = current_mapper_sample_scope(args)
    route_scope = {
        str(route.get("sample") or "").strip().upper()
        for route in routing.get("routes") or []
        if str(route.get("sample") or "").strip()
    }
    if current_scope != route_scope:
        raise SystemExit(
            "mixed-platform routes do not exactly cover the current filereport GSM scope"
        )
    for platform, samples in sorted(groups.items()):
        if not (Path(args.profiles_dir) / f"{platform}.json").is_file():
            raise SystemExit(f"mixed-platform route has no validated profile: {platform}")

    out_root = Path(args.output_dir) / f"prjna{args.project_id}"
    out_root.mkdir(parents=True, exist_ok=True)
    routes_root = out_root / "platform_routes"
    if routes_root.exists() and args.resume_state is None:
        shutil.rmtree(routes_root)
    routes_root.mkdir(parents=True, exist_ok=True)
    routing_manifest = out_root / "sample_platform_routing.tsv"
    if not (args.resume_state is not None and routing_manifest.is_file()):
        write_sample_platform_routing_artifacts(out_root, routing, Path(args.profiles_dir))

    resume_state = {}
    if args.resume_state is not None and args.resume_state.is_file():
        resume_state = json.loads(args.resume_state.read_text())
    current_route_samples = {
        sample for samples in groups.values() for sample in samples
    }
    parent_rows: list[dict[str, str]] = []
    for entry in resume_state.get("completed_entries") or []:
        aliases = set(entry.get("sample_aliases") or [])
        if aliases & current_route_samples:
            continue
        row = resumed_manifest_row(entry)
        if row is not None:
            parent_rows.append(row)
    route_records = []
    base_argv = list(sys.argv[1:])
    for platform, samples in sorted(groups.items()):
        route_dir = routes_root / safe_path_part(platform)
        route_dir.mkdir(parents=True, exist_ok=True)
        child_report_path = route_dir / "platform_inference.json"
        write_json(
            child_report_path,
            route_specific_platform_report(report, routing, platform, samples),
        )
        child_output = route_dir / "mapper_output"
        child_argv = cli_with_replaced_option(base_argv, "--platform", platform)
        child_argv = cli_with_replaced_option(child_argv, "--output-dir", str(child_output))
        child_argv = cli_with_replaced_option(
            child_argv, "--platform-inference-json", str(child_report_path)
        )
        child_argv = cli_with_replaced_option(child_argv, "--halt-marker", None)
        child_argv = cli_with_replaced_option(child_argv, "--resume-state", None)
        child_resume_path = None
        if resume_state:
            child_resume_path = route_dir / "resume_state.json"
            write_json(
                child_resume_path,
                mixed_route_resume_state(
                    resume_state, args.project_id, platform, samples
                ),
            )
            child_argv.extend(["--resume-state", str(child_resume_path)])
        completed = subprocess.run([sys.executable, str(Path(__file__).resolve()), *child_argv])
        if completed.returncode != 0:
            raise SystemExit(
                f"mixed-platform mapper preparation failed for route {platform} "
                f"(exit {completed.returncode})"
            )
        child_root = child_output / f"prjna{args.project_id}"
        child_manifest = child_root / "mapper_inputs_manifest.tsv"
        child_rows = read_validation_manifest(child_manifest)
        if not child_rows:
            raise SystemExit(f"mixed-platform child route {platform} emitted an empty manifest")
        blocking = [
            row
            for row in child_rows
            if not (row.get("status") or "").endswith("script_generated")
            and (row.get("status") or "")
            not in {"validated_existing_output", "non_target_bulk_rna"} | NON_GEX_LIBRARY_STATUSES
        ]
        if blocking:
            raise SystemExit(
                f"mixed-platform child route {platform} has non-executable unresolved rows: "
                + ", ".join(
                    f"{row.get('source_sample_alias') or row.get('sample')}={row.get('status')}"
                    for row in blocking[:10]
                )
            )
        missing_scripts = [
            row.get("mapper_input_dir") or ""
            for row in child_rows
            if (row.get("status") or "").endswith("script_generated")
            and not (Path(row.get("mapper_input_dir") or "") / "command.sh").is_file()
        ]
        if missing_scripts:
            raise SystemExit(
                f"mixed-platform child route {platform} listed missing mapper scripts: "
                + ", ".join(missing_scripts[:10])
            )
        represented = {
            alias.strip()
            for row in child_rows
            for alias in (row.get("gsm_accessions") or row.get("source_sample_alias") or "").split(",")
            if alias.strip()
        }
        missing = set(samples) - represented
        if missing:
            raise SystemExit(
                f"mixed-platform child route {platform} omitted selected GSMs: "
                + ", ".join(sorted(missing))
            )
        if any(normalize_platform(row.get("platform") or "") != platform for row in child_rows):
            raise SystemExit(f"mixed-platform child route {platform} emitted a foreign platform row")
        parent_rows.extend(child_rows)
        route_records.append({
            "platform": platform,
            "samples": samples,
            "mapper_project_root": str(child_root),
            "mapper_manifest": str(child_manifest),
            "mapper_row_count": len(child_rows),
            "resume_state": str(child_resume_path) if child_resume_path else "",
        })

    terminal_rows = [
        route_terminal_manifest_row(args, route, out_root)
        for route in routing.get("routes") or []
        if route.get("endpoint") in {"documented_halt", "non_target_stop", "unsupported_stop"}
    ]
    parent_rows.extend(terminal_rows)
    write_validation_manifest(out_root / "mapper_inputs_manifest.tsv", parent_rows)
    write_json(
        out_root / "mixed_platform_routes.json",
        {
            "schema_version": 1,
            "project_id": f"PRJNA{args.project_id}",
            "selected_platform": MIXED_AUTOMATIC_PLATFORM,
            "strict_project_success": True,
            "mapping_groups": groups,
            "terminal_samples": routing.get("terminal_samples") or [],
            "needs_review_samples": [],
            "routes": route_records,
            "parent_mapper_manifest": str(out_root / "mapper_inputs_manifest.tsv"),
        },
    )
    print(
        "[uniscflow] mixed-platform mapper preparation: "
        + "; ".join(f"{platform}={len(samples)} GSM(s)" for platform, samples in sorted(groups.items()))
    )
    print(f"Wrote {out_root / 'mapper_inputs_manifest.tsv'}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate platform-aware mapper-ready scripts and manifests.")
    parser.add_argument("--project-id", required=True)
    parser.add_argument("--platform", required=True)
    parser.add_argument("--target", default="auto")
    parser.add_argument("--fastq-root", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--profiles-dir", required=True)
    parser.add_argument("--transcriptome")
    parser.add_argument("--cellranger-transcriptome")
    parser.add_argument("--star-index")
    parser.add_argument("--genes-gtf")
    parser.add_argument("--salmon-index")
    parser.add_argument("--barcode-whitelist")
    parser.add_argument("--starsolo-whitelist")
    parser.add_argument("--cellranger-chemistry-defs", help="Cell Ranger chemistry_defs.json used for sample-level 10x chemistry/read-role inference.")
    parser.add_argument("--cellranger-barcodes-dir", help="Cell Ranger barcodes directory used for sample-level 10x chemistry/read-role inference.")
    parser.add_argument("--cellranger-chemistry", action="append", help="Restrict sample-level 10x inference to one Cell Ranger chemistry name. Can be repeated.")
    parser.add_argument("--solo-strand", choices=["Forward", "Reverse"], help="10x cDNA read orientation for STARsolo (Forward: 3' kits, Reverse: 5' kits), used as given: the strand probe and trial are skipped, and a 3' v2 / 5' R2 selection follows it.")
    parser.add_argument("--min-barcode-match-rate", type=float, default=0.5, help="Minimum primary barcode whitelist match rate for sample-level 10x inference.")
    parser.add_argument("--infer-max-files", type=int, default=3, help="Legacy detailed-sampling hint. Every FASTQ stream is safety-sampled for sample-level 10x inference.")
    parser.add_argument("--infer-max-records", type=int, default=1000, help="Initial reads sampled per FASTQ role for sample-level 10x inference; low scores are retried up to 50000.")
    parser.add_argument("--read-files-command", help="Command used to stream compressed FASTQs into STAR. Default: '<gzip path> -cd'.")
    parser.add_argument("--sample-alias", help="Optional comma-separated FASTQ directory filter. Mapper scripts are generated only for these selected aliases.")
    parser.add_argument("--filereport", type=Path, help="Filtered ENA run filereport used to restrict mapper inputs to the currently selected SRR runs.")
    parser.add_argument("--sample-map-tsv", type=Path, help="Optional TSV mapping GSM/sample_alias directories to biological sample groups. Smart-seq2 plate projects generate one STARsolo SmartSeq manifest and command per sample_id. Required columns: gsm_accession/gsm/sample_alias and sample_id; optional: cell_id/well_id, condition, cell_unit (gsm or run, for GSMs whose cell unit the granularity audit could not establish).")
    parser.add_argument("--platform-inference-json", type=Path, help="Optional UniScFlow platform inference report used to tune chemistry-specific mapper parameters.")
    parser.add_argument("--force-platform", help="Platform forced by the user (uniscflow --force-platform). For smartseq2, the GSMs of a project that the granularity audit stopped are mapped one column per GSM with their runs combined unless a GSM cannot be collapsed safely, and trimmed cDNA streams keep their roles; the audit records each override.")
    parser.add_argument("--halt-marker", type=Path, help="Optional scope-matched project halt marker written when post-inference Smart-seq granularity proves every selected GSM is non-target bulk RNA-seq.")
    parser.add_argument("--resume-state", type=Path, help="Validated per-sample resume state; completed mapper rows are preserved and not regenerated.")
    parser.add_argument("--input-warning", action="append", default=[], help="Auditable workflow warning copied into every generated mapper profile and web summary. Can be repeated.")
    parser.add_argument("--generic-cell-barcode-read", choices=["R1", "R2"])
    parser.add_argument("--generic-cell-barcode-start", type=int)
    parser.add_argument("--generic-cell-barcode-length", type=int)
    parser.add_argument("--generic-umi-read", choices=["R1", "R2"])
    parser.add_argument("--generic-umi-start", type=int)
    parser.add_argument("--generic-umi-length", type=int)
    parser.add_argument("--generic-cdna-read", choices=["R1", "R2"])
    parser.add_argument("--resolve-bam", action="store_true", help="Generate STARsolo-from-BAM rescue scripts for submitted BAMs with complete raw CR/UR and validated CY/UY or provenance-qualified legacy CQ/UQ qualities.")
    bam_policy = parser.add_mutually_exclusive_group()
    bam_policy.add_argument("--no-bam", dest="bam_policy", action="store_const", const="no_bam", default="auto", help="Do not emit STAR mapper BAM output. STAR + featureCounts cannot run with this option because featureCounts needs an alignment file.")
    bam_policy.add_argument("--with-bam", dest="bam_policy", action="store_const", const="with_bam", help="Emit STAR mapper BAM output when supported. STAR + featureCounts does this automatically in auto mode.")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--localcores", type=int)
    parser.add_argument("--localmem", type=int)
    parser.add_argument("--fastq-prevalidated", action="store_true", help="Trust the download step's full reads: an R1/R2 pair whose files match their integrity-cache rows (size and times) with equal record counts is checked on its leading read IDs only. Other pairs are still read to the end.")
    args = parser.parse_args()
    global FASTQ_PREVALIDATED
    FASTQ_PREVALIDATED = args.fastq_prevalidated
    if not 0 <= args.min_barcode_match_rate <= 1:
        parser.error("--min-barcode-match-rate must be between 0 and 1")
    for name in ("infer_max_files", "infer_max_records", "threads"):
        if getattr(args, name) <= 0:
            parser.error(f"--{name.replace('_', '-')} must be > 0")
    for name in ("localcores", "localmem"):
        value = getattr(args, name)
        if value is not None and value <= 0:
            parser.error(f"--{name} must be > 0")
    project_id = str(args.project_id)
    if project_id.lower().startswith("prjna"):
        project_id = project_id[5:]
    if re.fullmatch(r"\d+", project_id) is None:
        parser.error("--project-id must be a numeric PRJNA identifier")
    args.project_id = project_id
    global ACTIVE_RUN_ACCESSIONS
    ACTIVE_RUN_ACCESSIONS = load_active_run_accessions(args.filereport)
    if args.filereport and not ACTIVE_RUN_ACCESSIONS:
        raise SystemExit(f"Selected filereport contains zero run accessions: {args.filereport}")

    if args.platform == "auto":
        raise SystemExit("prepare requires an explicit platform, for example --platform 10x or --platform dropseq")

    normalized_platform = normalize_platform(args.platform)
    if normalized_platform in {"generic_droplet_umi_12x8", "generic_droplet_umi_20x10"}:
        parser.error(
            "fixed generic droplet-UMI profiles are not available; use --platform generic_droplet_umi "
            "with a complete explicit geometry"
        )
    generic_values = [
        args.generic_cell_barcode_read,
        args.generic_cell_barcode_start,
        args.generic_cell_barcode_length,
        args.generic_umi_read,
        args.generic_umi_start,
        args.generic_umi_length,
        args.generic_cdna_read,
    ]
    if normalized_platform == MIXED_AUTOMATIC_PLATFORM:
        if any(value is not None for value in generic_values):
            parser.error("generic barcode/UMI geometry cannot be applied project-wide to mixed routes")
        return generate_mixed_platform_inputs(args)
    if normalized_platform == "generic_droplet_umi":
        profile = explicit_generic_droplet_profile(args)
    else:
        if any(value is not None for value in generic_values):
            parser.error("generic barcode/UMI geometry options require --platform generic_droplet_umi")
        profile = load_profile(Path(args.profiles_dir), args.platform)
    target = profile.get("default_target", "manual_review") if args.target == "auto" else args.target
    if target not in profile.get("supported_targets", []) and target != "manual_review":
        raise SystemExit(f"Target {target} is not supported by platform {profile['name']}")
    if target not in IMPLEMENTED_TARGETS:
        raise SystemExit(
            f"Target {target} is an external/manual ecosystem target and has no executable UniScFlow generator"
        )
    if target == "starsolo" and any(profile.get(key) is None for key in ("cell_barcode_length", "umi_length")):
        # starsolo_script would otherwise fall back to a 12-nt barcode and an 8-nt UMI at the start of R1.
        raise SystemExit(
            f"Target starsolo needs the {profile['name']} cell-barcode/UMI geometry, which the platform profile does "
            "not define; process this platform with the external workflow named in its halt guidance"
        )

    out_root = Path(args.output_dir) / f"prjna{args.project_id}"
    out_root.mkdir(parents=True, exist_ok=True)
    resume_state = {}
    if args.resume_state is not None and args.resume_state.is_file():
        try:
            resume_state = json.loads(args.resume_state.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            raise SystemExit(f"Could not read --resume-state {args.resume_state}: {exc}") from exc
        if resume_state.get("project_id") != f"PRJNA{args.project_id}":
            raise SystemExit(f"Resume state project does not match PRJNA{args.project_id}: {args.resume_state}")
    preserved_rows = []
    completed_aliases = set()
    for entry in resume_state.get("completed_entries") or []:
        row = dict(entry.get("manifest_row") or {})
        if not row:
            continue
        if entry.get("terminal_endpoint"):
            row["status"] = row.get("status") or "manual_review_required"
            row["reason"] = entry.get("validation_reason") or row.get("reason") or "validated terminal endpoint"
        else:
            row["status"] = "validated_existing_output"
            row["reason"] = entry.get("validation_reason") or "validated existing mapper output"
        row["run_accessions"] = ",".join(entry.get("run_accessions") or [])
        row["completion_receipt"] = (
            ""
            if entry.get("terminal_endpoint")
            else entry.get("receipt") or row.get("completion_receipt") or ""
        )
        preserved_rows.append(row)
        completed_aliases.update(entry.get("sample_aliases") or [])
    if not resume_state:
        write_validation_manifest(out_root / "mapper_inputs_manifest.tsv", [])
    sample_groups_manifest = out_root / "sample_groups.tsv"
    if sample_groups_manifest.exists() and not resume_state:
        sample_groups_manifest.unlink()
    sample_platform_manifest = out_root / "sample_platform_routing.tsv"
    if sample_platform_manifest.exists() and not resume_state:
        sample_platform_manifest.unlink()
    sample_route_endpoints = out_root / "sample_route_endpoints"
    if sample_route_endpoints.exists() and not resume_state:
        shutil.rmtree(sample_route_endpoints)
    sample_map = load_sample_map(args.sample_map_tsv)
    args.resolved_starsolo_whitelist = prepare_starsolo_whitelist(
        args.starsolo_whitelist or args.barcode_whitelist,
        out_root,
    )
    profile = apply_inference_profile_overrides(profile, args)
    modality_filter = active_sample_modality_filter(args, normalized_platform)
    if modality_filter:
        write_sample_modality_manifest(out_root / "sample_modality_assignment.tsv", modality_filter)
        profile = apply_sample_modality_profile(profile, modality_filter)
        mapped = ", ".join(modality_filter.get("mapping_samples") or [])
        excluded = ", ".join(modality_filter.get("excluded_samples") or [])
        ambiguous = ", ".join(modality_filter.get("ambiguous_samples") or [])
        print(
            f"[uniscflow] WARNING: GEX mapper inputs are restricted to explicitly identified "
            f"GEX samples: {mapped}",
            file=sys.stderr,
        )
        if excluded:
            print(
                f"[uniscflow] WARNING: explicit non-GEX samples excluded: {excluded}",
                file=sys.stderr,
            )
        if ambiguous:
            print(
                f"[uniscflow] WARNING: ambiguous samples not mapped; manual review required: {ambiguous}",
                file=sys.stderr,
            )
    platform_routing = active_sample_platform_routing(args, normalized_platform)
    if platform_routing:
        if not (resume_state and (out_root / "sample_platform_routing.tsv").is_file()):
            write_sample_platform_routing_artifacts(
                out_root,
                platform_routing,
                Path(args.profiles_dir),
            )
        profile = apply_sample_platform_routing_profile(profile, platform_routing)
        mapped = ", ".join(platform_routing.get("mapping_samples") or [])
        terminal = ", ".join(platform_routing.get("terminal_samples") or [])
        review = ", ".join(platform_routing.get("needs_review_samples") or [])
        print(
            f"[uniscflow] WARNING: sample-level platform routing restricts {profile['name']} "
            f"mapper inputs to: {mapped}",
            file=sys.stderr,
        )
        if terminal:
            print(
                f"[uniscflow] WARNING: samples with explicit non-mapping endpoints: {terminal}",
                file=sys.stderr,
            )
        if review:
            print(
                f"[uniscflow] WARNING: samples retained for manual review without mapper commands: {review}",
                file=sys.stderr,
            )
    if args.input_warning:
        profile["input_warnings"] = list(
            dict.fromkeys(
                [str(value) for value in profile.get("input_warnings") or [] if str(value).strip()]
                + [str(value) for value in args.input_warning if str(value).strip()]
            )
        )
    rows = list(preserved_rows)
    selected_alias = args.sample_alias
    if modality_filter:
        selected_alias = ",".join(modality_filter.get("mapping_samples") or [])
    sample_directories = selected_sample_dirs(
        sample_dirs(Path(args.fastq_root), args.project_id),
        selected_alias,
        args.filereport,
    )
    sample_directories = filter_sample_dirs_by_modality(sample_directories, modality_filter)
    sample_directories = filter_sample_dirs_by_platform_routing(sample_directories, platform_routing)
    sample_directories = [path for path in sample_directories if path.name not in completed_aliases]
    if getattr(args, "solo_strand", None) and len(sample_directories) > 1:
        print(
            f"[WARNING] --solo-strand {args.solo_strand} applies to all {len(sample_directories)} selected samples; "
            "name the GSMs it is meant for with --sample-alias",
            file=sys.stderr,
        )
    source_by_directory = {
        directory: source
        for source, directory in sample_alias_directory_map(
            Path(args.fastq_root) / f"prjna{args.project_id}"
        ).items()
    }
    if not sample_directories and not preserved_rows:
        raise SystemExit(
            f"No sample FASTQ/BAM directories were found for PRJNA{args.project_id} under {Path(args.fastq_root) / f'prjna{args.project_id}'}"
        )
    if sample_map:
        sample_map = rekey_sample_map_for_safe_directories(
            sample_map,
            Path(args.fastq_root) / f"prjna{args.project_id}",
        )
    if sample_map:
        missing = [path.name for path in sample_directories if path.name not in sample_map]
        if missing:
            preview = ", ".join(missing[:10])
            suffix = "..." if len(missing) > 10 else ""
            raise SystemExit(
                f"--sample-map-tsv does not contain entries for {len(missing)} selected FASTQ directories: {preview}{suffix}"
            )
    if profile["name"] == "smartseq2" and target == "star_featurecounts":
        granularity_audit = active_smartseq_granularity_audit(
            args,
            out_root,
            sample_directories,
            source_by_directory,
        )
        (out_root / SMARTSEQ_REVIEW_ALIASES).unlink(missing_ok=True)
        if (
            not granularity_audit
            and sample_map
            and any(
                len(sample_raw_run_accessions(sample_dir)) > 1
                for sample_dir in sample_directories
            )
        ):
            raise SystemExit(
                "multi-run Smart-seq --sample-map-tsv input requires a current, "
                "scope-matched --platform-inference-json so GSM-as-cell and "
                "run-as-cell granularity cannot be collapsed"
            )
        review_source = (
            "sample_map" if sample_map
            else "force_platform" if normalize_platform(str(args.force_platform or "")) == "smartseq2"
            else ""
        )
        review_warning = ""
        if granularity_audit and review_source:
            directory_by_source = {
                source_by_directory.get(sample_dir, sample_dir.name): sample_dir for sample_dir in sample_directories
            }
            declared_units = {
                source: str((sample_map.get(sample_dir.name) or {}).get("cell_unit") or "")
                for source, sample_dir in directory_by_source.items()
                if (sample_map.get(sample_dir.name) or {}).get("cell_unit")
            }
            # GSMs mapped earlier other than through a review of an all-bulk project: the project maps on its own,
            # so evidence-backed bulk GSMs stay excluded
            bulk_allowed = not any(
                row.get("status") == "validated_existing_output"
                and (row.get("platform") or "") == "smartseq2"
                and row.get("cell_unit_review") != "exclude_non_target_bulk"
                for row in preserved_rows
            )
            if not bulk_allowed and granularity_audit.get("project_action") == "non_target_bulk_rna":
                print(
                    "[uniscflow] WARNING: other GSMs of this project were mapped earlier without a review of its bulk "
                    "GSMs, so the evidence-backed bulk GSMs selected now stay excluded.",
                    file=sys.stderr,
                )
            candidates = {
                str(item.get("sample"))
                for item in smartseq_granularity.reviewed_cell_unit_candidates(
                    granularity_audit, bulk_allowed=bulk_allowed
                )
            }
            overridden = smartseq_granularity.apply_reviewed_cell_unit(
                granularity_audit,
                review_source,
                declared_units=declared_units,
                read_problem=lambda sample: (
                    reviewed_read_problem(directory_by_source[sample])
                    if sample in directory_by_source
                    else "no FASTQ directory was found"
                ),
                bulk_allowed=bulk_allowed,
            )
            option = smartseq_granularity.REVIEWED_CELL_UNIT_SOURCES[review_source]
            if granularity_audit.get("reviewed_cell_unit_source"):
                write_smartseq_granularity_audit(out_root, granularity_audit)
            if overridden:
                run_cells = [sample for sample in overridden if declared_units.get(sample) == "run"]
                review_warning = (
                    f"{len(overridden)} Smart-seq2 GSM(s) whose cell unit the granularity audit did not establish "
                    f"are mapped after a user review ({option}): "
                    + ", ".join(overridden[:10])
                    + ("..." if len(overridden) > 10 else "")
                    + "; each is one column with its runs combined"
                    + (f", except {len(run_cells)} declared cell_unit=run (one cell per run)" if run_cells else "")
                    + "; see smartseq_granularity_audit.tsv."
                )
                print(f"[uniscflow] WARNING: {review_warning}", file=sys.stderr)
            routing = {str(item.get("sample")): item.get("routing_action") for item in granularity_audit.get("assignments") or []}
            ignored = sorted(set(declared_units) - candidates)
            for reason, samples in (
                ("evidence-backed bulk GSMs stay excluded in a project that maps",
                 [sample for sample in ignored if routing.get(sample) == "exclude_non_target_bulk"]),
                ("the granularity audit established their cell unit",
                 [sample for sample in ignored if routing.get(sample) != "exclude_non_target_bulk"]),
            ):
                if samples:
                    print(
                        "[uniscflow] WARNING: cell_unit in --sample-map-tsv was not applied to "
                        + ", ".join(samples[:10])
                        + ("..." if len(samples) > 10 else "")
                        + f": {reason}.",
                        file=sys.stderr,
                    )
        if granularity_audit:
            profile = copy.deepcopy(profile)
            profile["smartseq_granularity_audit"] = granularity_audit
            if review_warning:
                profile["input_warnings"] = list(
                    dict.fromkeys(
                        [str(value) for value in profile.get("input_warnings") or [] if str(value).strip()]
                        + [review_warning]
                    )
                )
            counts = ", ".join(
                f"{key}={value}"
                for key, value in sorted((granularity_audit.get("counts") or {}).items())
            )
            print(
                f"[uniscflow] Smart-seq2 post-inference granularity audit: {counts}",
                file=sys.stderr,
            )
            assignment_by_sample = {
                str(value.get("sample")): value
                for value in granularity_audit.get("assignments") or []
            }
            bulk_samples = set(granularity_audit.get("bulk_samples") or [])
            bulk_directories = [
                sample_dir
                for sample_dir in sample_directories
                if source_by_directory.get(sample_dir, sample_dir.name) in bulk_samples
            ]
            bulk_rows = smartseq_bulk_manifest_rows(
                args,
                profile,
                out_root,
                bulk_directories,
                assignment_by_sample,
                source_by_directory,
            )
            if granularity_audit.get("project_action") == "non_target_bulk_rna":
                rows.extend(bulk_rows)
                write_validation_manifest(
                    out_root / "mapper_inputs_manifest.tsv",
                    rows,
                )
                review_aliases = smartseq_review_aliases(granularity_audit, preserved_rows)
                write_smartseq_review_aliases(out_root, review_aliases)
                if args.halt_marker is not None and not preserved_rows:
                    write_smartseq_bulk_halt_marker(
                        args.halt_marker,
                        args,
                        granularity_audit,
                        review_aliases,
                    )
                print(
                    "[uniscflow] WARNING: every selected Smart-seq GSM is an evidence-backed "
                    "sample/library unit rather than an independent cell or well.",
                    file=sys.stderr,
                )
                if preserved_rows:
                    print(
                        "[uniscflow] WARNING: validated existing mapper outputs were preserved; "
                        "only the remaining evidence-backed bulk GSMs were excluded, and no "
                        "project-level halt marker was written.",
                        file=sys.stderr,
                    )
                else:
                    print(
                        "[uniscflow] ACTION: routing the project to non_target_bulk_rna; no mapper "
                        "command was generated.",
                        file=sys.stderr,
                    )
                if not preserved_rows or granularity_audit.get("reviewed_cell_unit_blocked"):
                    if not preserved_rows:
                        print(f"[uniscflow] ACTION: {SMARTSEQ_BULK_FIRST_STEP}", file=sys.stderr)
                    for step in smartseq_review_next_steps(granularity_audit, review_aliases):
                        print(f"[uniscflow] ACTION: {step}", file=sys.stderr)
                return 0
            if not granularity_audit.get("mapping_allowed"):
                blocked_rows = list(preserved_rows)
                for sample_dir in sample_directories:
                    source_alias = source_by_directory.get(sample_dir, sample_dir.name)
                    assignment = assignment_by_sample.get(source_alias) or {}
                    for mapper_target in ("star_featurecounts", "starsolo"):
                        remove_stale_mapper_command(
                            out_root / sample_dir.name / "mapper_inputs" / mapper_target
                        )
                    blocked_rows.append(
                        {
                            "project_id": f"PRJNA{args.project_id}",
                            "sample": sample_dir.name,
                            "source_sample_alias": source_alias,
                            "sample_id": source_alias,
                            "cell_id": "",
                            "gsm_accession": source_alias,
                            "gsm_accessions": source_alias,
                            "condition": "",
                            "platform": profile["name"],
                            "target": target,
                            "requested_target": args.target,
                            "fastq_dir": str(sample_dir),
                            "mapper_input_dir": str(
                                out_root / sample_dir.name / "mapper_inputs" / target
                            ),
                            "mapper_output_dir": str(
                                out_root
                                / sample_dir.name
                                / "mapper_inputs"
                                / target
                                / f"{target}_out"
                            ),
                            "sample_group_dir": "",
                            "run_accessions": ",".join(
                                assignment.get("run_accessions") or []
                            ),
                            "excluded_run_accessions": "",
                            "completion_receipt": "",
                            "status": (
                                "skipped_smartseq_granularity_ambiguous"
                                if assignment.get("granularity") == "ambiguous"
                                else "skipped_project_due_to_smartseq_granularity"
                            ),
                            "reason": str(
                                assignment.get("reason")
                                or "another selected GSM has ambiguous Smart-seq2 granularity"
                            ),
                        }
                    )
                write_validation_manifest(
                    out_root / "mapper_inputs_manifest.tsv",
                    blocked_rows,
                )
                print(
                    "[uniscflow] WARNING: Smart-seq2 cell/well granularity is ambiguous; "
                    "no mapper command was generated. Review smartseq_granularity_audit.tsv.",
                    file=sys.stderr,
                )
                review_aliases = smartseq_review_aliases(granularity_audit, preserved_rows)
                write_smartseq_review_aliases(out_root, review_aliases)
                for step in smartseq_review_next_steps(granularity_audit, review_aliases):
                    print(f"[uniscflow] ACTION: {step}", file=sys.stderr)
                # The refusal is designed: end with the halt line UniScFlow reads (exit status unchanged).
                print(
                    "[ACTION] Halting automatic mapping: Smart-seq2 cell/well granularity is ambiguous; "
                    "follow the ACTION lines above (smartseq_granularity_audit.tsv).",
                    file=sys.stderr,
                )
                return 1

            rows.extend(bulk_rows)
            if bulk_directories:
                excluded = sorted(
                    source_by_directory.get(path, path.name) for path in bulk_directories
                )
                profile["input_warnings"] = list(
                    dict.fromkeys(
                        [
                            str(value)
                            for value in profile.get("input_warnings") or []
                            if str(value).strip()
                        ]
                        + [
                            "Mixed-granularity Smart-seq project: evidence-backed bulk "
                            "library-unit GSMs were excluded from the mapper scope: "
                            + ", ".join(excluded)
                            + ". Only GSM-as-cell or run-as-cell inputs are mapped."
                        ]
                    )
                )
                mapping_samples = set(granularity_audit.get("mapping_samples") or [])
                sample_directories = [
                    sample_dir
                    for sample_dir in sample_directories
                    if source_by_directory.get(sample_dir, sample_dir.name)
                    in mapping_samples
                ]
            gsm_as_cell = sorted(
                sample
                for sample, assignment in assignment_by_sample.items()
                if assignment.get("granularity") == "gsm_as_cell"
            )
            if gsm_as_cell:
                profile["input_warnings"] = list(
                    dict.fromkeys(
                        [
                            str(value)
                            for value in profile.get("input_warnings") or []
                            if str(value).strip()
                        ]
                        + [
                            "Smart-seq2 GSM-as-cell mapping: each mapped GSM represents one "
                            "cell/well for "
                            + ", ".join(gsm_as_cell)
                            + ". Outputs are per-unit columns; integrate them into biological "
                            "samples only with reviewed sample metadata. UniScFlow did not infer "
                            "biological replicate groups."
                        ]
                    )
                )
            run_rows, sample_directories = generate_run_as_cell_smartseq_inputs(
                args,
                profile,
                out_root,
                sample_directories,
                assignment_by_sample,
                source_by_directory,
            )
            annotate_cell_unit_review(run_rows, granularity_audit)
            rows.extend(run_rows)
    if sample_map and profile["name"] == "smartseq2" and target == "star_featurecounts":
        if not sample_directories:
            write_validation_manifest(
                out_root / "mapper_inputs_manifest.tsv",
                rows,
            )
            print(f"Wrote {out_root / 'mapper_inputs_manifest.tsv'}")
            return 0
        return generate_grouped_smartseq_inputs(
            args,
            profile,
            out_root,
            sample_directories,
            sample_map,
            requested_target=args.target,
            preserved_rows=rows,
        )

    for sample_dir in sample_directories:
        sample = sample_dir.name
        source_sample_alias = source_by_directory.get(sample, sample)
        script_sample, mapper_dir, group_metadata = sample_layout(out_root, sample, sample_map, target)
        mapper_dir.mkdir(parents=True, exist_ok=True)
        remove_stale_mapper_command(mapper_dir)
        write_json(mapper_dir / "platform_profile.json", profile)

        try:
            script = None
            has_fastq = bool(any_fastq_files(sample_dir))
            has_bam = bool(bam_files(sample_dir))
            has_raw_tag_bam = bool(raw_tag_bam_files(sample_dir.parent, sample)) if has_bam else False
            if target != "manual_review" and not has_fastq and not has_bam:
                raise RuntimeError(f"{sample_dir}: no FASTQ or BAM files were found")

            if target == "cellranger":
                if not has_fastq:
                    raise RuntimeError(f"{sample_dir}: Cell Ranger script generation requires FASTQ files")
                script_fastq_dir, script_profile, reason = prepare_canonical_mapper_fastqs(
                    script_sample,
                    sample_dir,
                    mapper_dir,
                    profile,
                    args,
                    out_root,
                )
                write_json(mapper_dir / "platform_profile.json", script_profile)
                script = mapper_dir / "command.sh"
                script.write_text(cellranger_script(script_sample, script_fastq_dir, mapper_dir / "cellranger_out", args))
                executable(script)
                status = "script_generated"
            elif target == "starsolo":
                script = mapper_dir / "command.sh"
                if args.resolve_bam and has_raw_tag_bam and has_fastq:
                    # One GSM deposited partly as raw FASTQ runs and partly as a tagged BAM:
                    # both classes go through a single STARsolo run (see starsolo_mixed_input_script).
                    refuse_flex_bams(script_sample, sample_dir, mapper_dir, raw_tag_bam_files(sample_dir.parent, sample))
                    script_fastq_dir, script_profile, reason = prepare_canonical_mapper_fastqs(
                        script_sample,
                        sample_dir,
                        mapper_dir,
                        profile,
                        args,
                        out_root,
                    )
                    script_text, mixed_provenance = starsolo_mixed_input_script(
                        script_sample,
                        script_fastq_dir,
                        mapper_dir / "starsolo_out",
                        sample_dir.parent,
                        script_profile,
                        args,
                        out_root=out_root,
                    )
                    script_profile["mixed_raw_inputs"] = mixed_provenance
                    script_profile["input_warnings"] = list(
                        dict.fromkeys(
                            [str(value) for value in script_profile.get("input_warnings") or []]
                            + ["mixed_fastq_bam_single_stream: " + mixed_provenance["reason"]]
                            + [str(value) for value in mixed_provenance.get("warnings") or []]
                        )
                    )
                    write_json(mapper_dir / "platform_profile.json", script_profile)
                    script.write_text(script_text)
                    executable(script)
                    status = "script_generated"
                elif args.resolve_bam and has_raw_tag_bam:
                    try:
                        bam_warnings: list[str] = []
                        script.write_text(starsolo_bam_script(
                            script_sample, sample_dir, mapper_dir / "starsolo_out", sample_dir.parent, args,
                            out_root=out_root, input_warnings=bam_warnings,
                        ))
                        if bam_warnings:
                            # as the FASTQ and mixed routes: the sample's warnings go to its profile
                            bam_profile = dict(profile)
                            bam_profile["input_warnings"] = list(dict.fromkeys(
                                [str(value) for value in profile.get("input_warnings") or []] + bam_warnings
                            ))
                            write_json(mapper_dir / "platform_profile.json", bam_profile)
                        executable(script)
                        status = "script_generated"
                        reason = ""
                    except SystemExit as exc:
                        reason = str(exc)
                        (mapper_dir / "README.txt").write_text(skipped_bam_rescue_text(sample_dir, reason))
                        status = "skipped_bam_rescue_unavailable"
                        script = None
                else:
                    if not has_fastq:
                        raise RuntimeError(f"{sample_dir}: STARsolo script generation requires FASTQ files or BAM-rescue input")
                    script_fastq_dir, script_profile, reason = prepare_canonical_mapper_fastqs(
                        script_sample,
                        sample_dir,
                        mapper_dir,
                        profile,
                        args,
                        out_root,
                    )
                    script_text = starsolo_script(
                        script_sample,
                        script_fastq_dir,
                        mapper_dir / "starsolo_out",
                        script_profile,
                        args,
                    )
                    write_json(mapper_dir / "platform_profile.json", script_profile)
                    script.write_text(script_text)
                    executable(script)
                    status = "script_generated"
            elif target == "salmon":
                if not has_fastq:
                    raise RuntimeError(f"{sample_dir}: Salmon script generation requires FASTQ files")
                script_fastq_dir, script_profile, reason = prepare_canonical_mapper_fastqs(
                    script_sample,
                    sample_dir,
                    mapper_dir,
                    profile,
                    args,
                    out_root,
                )
                write_json(mapper_dir / "platform_profile.json", script_profile)
                manifest = mapper_dir / "manifest.tsv"
                manifest.write_text(salmon_manifest(script_sample, script_fastq_dir, mapper_dir, args))
                script = mapper_dir / "command.sh"
                script.write_text(salmon_script(script_sample, manifest, mapper_dir / "salmon_out", args))
                executable(script)
                status = "manifest_and_script_generated"
            elif target == "star_featurecounts":
                if not has_fastq:
                    raise RuntimeError(f"{sample_dir}: STAR + featureCounts script generation requires FASTQ files")
                script_fastq_dir, script_profile, reason = prepare_canonical_mapper_fastqs(
                    script_sample,
                    sample_dir,
                    mapper_dir,
                    profile,
                    args,
                    out_root,
                )
                write_json(mapper_dir / "platform_profile.json", script_profile)
                script = mapper_dir / "command.sh"
                script.write_text(star_featurecounts_script(script_sample, script_fastq_dir, mapper_dir / "star_featurecounts_out", args))
                executable(script)
                status = "script_generated"
            else:
                review_profile, reason = prepare_manual_review_inputs(
                    script_sample,
                    sample_dir,
                    mapper_dir,
                    profile,
                    args,
                    out_root,
                    has_fastq,
                    has_bam,
                )
                write_json(mapper_dir / "platform_profile.json", review_profile)
                (mapper_dir / "README.txt").write_text(manual_review_text(review_profile, sample_dir, reason))
                status = "manual_review_required"
        except NonGexLibraryDetected as exc:
            reason = str(exc)
            if script is not None and script.exists():
                script.unlink()
            (mapper_dir / "README.txt").write_text(
                non_gex_library_text(sample_dir, exc, recorded_non_gex_modality(args, source_sample_alias))
            )
            write_non_gex_library_endpoint(out_root, source_sample_alias, exc)
            status = f"non_target_{exc.modality}"
            print(f"[uniscflow] WARNING: {reason}; no mapper command was generated", file=sys.stderr)
        except (RuntimeError, SystemExit) as exc:
            reason = str(exc)
            if script is not None and script.exists():
                script.unlink()
            (mapper_dir / "README.txt").write_text(skipped_mapper_input_text(sample_dir, reason))
            status = "skipped_mapper_input_unavailable"

        run_accessions, excluded_run_accessions = mapper_row_run_scope(
            sample_dir,
            args.filereport,
            {sample, source_sample_alias, group_metadata.get("gsm_accession", "")},
        )
        rows.append(
            {
                "project_id": f"PRJNA{args.project_id}",
                "sample": sample,
                "source_sample_alias": source_sample_alias,
                "sample_id": group_metadata.get("sample_id", sample),
                "cell_id": group_metadata.get("cell_id", script_sample),
                "gsm_accession": source_sample_alias,
                "gsm_accessions": source_sample_alias,
                "condition": group_metadata.get("condition", ""),
                "platform": profile["name"],
                "target": target,
                "requested_target": args.target,
                "fastq_dir": str(sample_dir),
                "mapper_input_dir": str(mapper_dir),
                "mapper_output_dir": str(mapper_dir / f"{target}_out"),
                "sample_group_dir": group_metadata.get("sample_group_dir", ""),
                "run_accessions": ",".join(run_accessions),
                "excluded_run_accessions": ",".join(excluded_run_accessions),
                "completion_receipt": str(mapper_dir / ".uniscflow_mapping_complete.json"),
                "status": status,
                "reason": reason,
            }
        )
        if group_metadata.get("sample_group_dir"):
            print(
                f"{sample}: {profile['name']} -> {target} ({status}); "
                f"sample_id={group_metadata.get('sample_id')} cell_id={group_metadata.get('cell_id')}"
            )
        else:
            print(f"{sample}: {profile['name']} -> {target} ({status})")

    annotate_cell_unit_review(rows, profile.get("smartseq_granularity_audit") or {})
    write_validation_manifest(out_root / "mapper_inputs_manifest.tsv", rows)
    write_sample_group_manifests(out_root, rows)
    print(f"Wrote {out_root / 'mapper_inputs_manifest.tsv'}")
    if sample_map:
        print(f"Wrote {out_root / 'sample_groups.tsv'}")
    blocking_rows = [row for row in rows if (row.get("status") or "").startswith("skipped_")]
    if blocking_rows:
        print(
            f"Mapper input preparation failed for {len(blocking_rows)} selected sample(s); "
            f"see {out_root / 'mapper_inputs_manifest.tsv'}",
            file=sys.stderr,
        )
        for line in (forced_10x_refusal_lines(rows, blocking_rows, args) or designed_10x_refusal_lines(rows, blocking_rows, args)
                     or strand_rerun_action_lines(blocking_rows, args)):
            print(line, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
