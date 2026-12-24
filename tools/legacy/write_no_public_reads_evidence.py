#!/usr/bin/env python3
"""Evidence for the no_public_raw_reads stop (filereport.read.run.sh exit 77).

Called after ENA answered 3 fresh requests with a header and no run rows, GEO resolved no terminal endpoint and the
controlled-access detector reported not_confirmed with no public NCBI SRA record. The NCBI BioProject summary decides the
reason: an umbrella project (a GEO SuperSeries) files its reads under its child projects. Exit 0 writes the evidence JSON;
any failure to read the summary exits non-zero, and the caller then records no endpoint (exit 75).
usage: write_no_public_reads_evidence.py <controlled_access_report.json> <evidence.json> <PRJNA...>
"""
from __future__ import annotations

import datetime
import json
import os
import sys
import urllib.parse
import urllib.request

EUTILS_BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def bioproject_type(project: str, timeout: int = 60) -> str:
    url = f"{EUTILS_BASE_URL}/esummary.fcgi?" + urllib.parse.urlencode(
        {"db": "bioproject", "id": project.upper().replace("PRJNA", ""), "retmode": "json"})
    request = urllib.request.Request(url, headers={"User-Agent": "uniscflow-no-public-reads/0.1"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        summary = json.loads(response.read().decode())["result"]
    record = summary[summary["uids"][0]]
    if str(record.get("project_acc") or "").upper() != project.upper():
        raise ValueError(f"BioProject summary does not name {project}")
    return str(record.get("project_type") or "")


def main(argv: list[str]) -> int:
    source, target, project = argv[1:4]
    report = json.load(open(source))
    if report.get("status") != "not_confirmed" or report.get("ena_run_count") != 0 or report.get("ncbi_sra_record_count") != 0:
        raise SystemExit("the controlled-access report does not show zero public ENA runs and SRA records")
    project_type = bioproject_type(project)
    evidence = {
        "project_id": project.upper(),
        "status": "confirmed_no_public_raw_reads",
        "ena_run_count": 0,
        "ena_fresh_requests": 3,
        "ncbi_sra_record_count": 0,
        "bioproject_type": project_type,
        "umbrella": project_type == "Umbrella project",
        "controlled_access_status": report.get("status"),
        "checked_at": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    }
    tmp = f"{target}.tmp.{os.getpid()}"
    with open(tmp, "w") as handle:
        json.dump(evidence, handle, indent=1)
        handle.write("\n")
    os.replace(tmp, target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
