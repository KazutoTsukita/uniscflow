#!/usr/bin/env python3
"""Stop on an ENA read_run list that lacks runs SRA lists for a selected experiment (temporary; exit 75).

ENA can list a newly public project before it holds all of its runs: a list can hold one
of the eight runs of a GSM's single SRX, and mapping it would count 12% of the reads as complete.
For every SRA experiment (SRX) among the selected rows, the runs SRA lists for it (NCBI E-utilities through the
bounded, cached geo_accession_links client) are compared with the runs of the whole raw ENA list. SRA runs absent
from ENA mean the ENA list is still incomplete: exit 75, as for other temporary ENA failures. Only experiments ENA
already lists are compared, never runs or experiments ENA lists and SRA does not. A failed or over-budget lookup,
or a selection without SRX accessions, is not checked (exit 0) and leaves the workflow as before.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from pathlib import Path

import geo_accession_links as links

TEMPORARY = 75
SKIP_ENV = "UNISCFLOW_SKIP_ENA_RUN_COMPLETENESS"


def _runs_and_experiments(path: Path) -> tuple[set[str], set[str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    runs = {(row.get("run_accession") or "").strip().upper() for row in rows}
    experiments = {(row.get("experiment_accession") or "").strip().upper() for row in rows}
    return runs - {""}, experiments - {""}


def missing_sra_runs(raw_runs: set[str], experiments: set[str], records: dict) -> dict[str, list[str]]:
    """SRA runs of each selected SRX that the raw ENA list does not hold."""
    missing = {}
    for srx in sorted(experiments):
        absent = sorted(set(records[srx]["run_accessions"]) - raw_runs)
        if absent:
            missing[srx] = absent
    return missing


def check(raw_tsv: Path, selected_tsv: Path, cache_dir: Path, *, client=None) -> tuple[int, list[str]]:
    raw_runs, _ = _runs_and_experiments(raw_tsv)
    _, selected = _runs_and_experiments(selected_tsv)
    experiments = {acc for acc in selected if re.fullmatch(r"SRX\d+", acc)}
    if not experiments or len(experiments) != len(selected):
        return 0, ["[INFO] ENA run completeness not checked: the selected rows are not all SRA experiments."]
    if len(experiments) > links.MAX_RECORDS:
        return 0, [f"[INFO] ENA run completeness not checked: {len(experiments)} selected experiments exceed the lookup limit."]
    try:
        records = links._with_cache_refresh(
            cache_dir, client, lambda link_client: links._sra_records(link_client, sorted(experiments), "SRX"),
        )
    except (links.LinkResolutionError, OSError, ValueError) as exc:
        return 0, [f"[WARNING] ENA run completeness could not be checked against SRA ({exc}); continuing as before."]
    missing = missing_sra_runs(raw_runs, experiments, records)
    if not missing:
        total = sum(len(records[srx]["run_accessions"]) for srx in experiments)
        return 0, [f"[INFO] ENA run list holds all {total} SRA run(s) of the {len(experiments)} selected experiment(s)."]
    count = sum(len(runs) for runs in missing.values())
    lines = [f"[WARNING] The ENA run list lacks {count} run(s) that SRA lists for {len(missing)} selected experiment(s):"]
    for srx, runs in missing.items():
        shown = ",".join(runs[:10]) + (f",... ({len(runs)} runs)" if len(runs) > 10 else "")
        lines.append(f"[WARNING]   {srx}: {shown}")
    lines += [
        "[WARNING] ENA has not yet indexed every run of this project; mapping now would count only part of the reads.",
        "[WARNING] This is a temporary ENA state, not a project-level data failure or recognized stop; retry the same command later.",
        f"[WARNING] If these runs are known never to reach ENA (e.g. suppressed in SRA), rerun with {SKIP_ENV}=1 to skip this comparison.",
    ]
    return TEMPORARY, lines


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Compare the selected experiments of an ENA read_run list with SRA.")
    parser.add_argument("--raw-tsv", required=True, type=Path, help="The whole ENA read_run filereport of the project.")
    parser.add_argument("--selected-tsv", required=True, type=Path, help="The filtered (selected) rows of that filereport.")
    parser.add_argument("--cache-dir", required=True, type=Path, help="Cache of the bounded NCBI client (geo_soft dir).")
    args = parser.parse_args(argv)
    if os.environ.get(SKIP_ENV) == "1":
        print(f"[INFO] ENA run completeness not checked: {SKIP_ENV}=1.", file=sys.stderr)
        return 0
    try:
        status, lines = check(args.raw_tsv, args.selected_tsv, args.cache_dir)
    except (OSError, UnicodeError, csv.Error) as exc:
        status, lines = 0, [f"[WARNING] ENA run completeness could not be checked ({exc}); continuing as before."]
    for line in lines:
        print(line, file=sys.stderr)
    return status


if __name__ == "__main__":
    raise SystemExit(main())
