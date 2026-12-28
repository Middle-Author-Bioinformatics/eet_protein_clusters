#!/usr/bin/env python3
"""Diagnose and retry failed lookups in an existing NR-to-structures run.

Reuses the saved NR hits and original thresholds, preserves accepted coordinate
files, refreshes cached missing mappings, and snapshots the previous tables.
No NR search or folding is performed. Run with -i protein_structures.
"""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import shutil
import sys

import nr_to_structures as retrieval


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def describe(rows):
    diagnostics = retrieval.lookup_diagnostics(rows)
    counts = Counter(code for row in diagnostics for code in row["reason_codes"].split(";"))
    return {"proteins": len(rows), "matched": sum(row["status"].startswith("matched_") for row in rows),
            "status_counts": dict(Counter(row["status"] for row in rows)),
            "unresolved_reason_counts": dict(counts)}


def restore_queries(root, rows, config, destination):
    """Reconstruct all original IDs, including duplicate-sequence queries."""
    queries, _ = retrieval.read_queries(root / "queries.unique.faa")
    sequences = {q.id: q.sequence for q in queries}
    audit = {r["query_id"]: r for r in read_rows(root / "input_audit.tsv")}
    restored = []
    for number, row in enumerate(rows, 1):
        pid = row["query_id"]
        if pid not in audit:
            raise ValueError("Query missing from input_audit.tsv: " + pid)
        sequence = sequences.get(pid) or sequences.get(row.get("representative_query", ""))
        if not sequence:
            raise ValueError("Original query sequence is unavailable: " + pid)
        description = audit[pid].get("description") or pid
        if description.split()[0] != pid:
            raise ValueError("Saved query header disagrees with results.tsv: " + pid)
        restored.append(retrieval.Query(pid, sequence, description, number))
    identity = retrieval.digest(json.dumps([(q.id, q.sequence) for q in restored]).encode())
    if identity != config.get("input_sha256"):
        raise ValueError("Saved query sequences/order differ from the original run; refusing to mix inputs")
    retrieval.fasta_write(destination, restored)
    return restored


def retry(root, workers=2, api_rate=2, max_uniprot=None, max_structures=None, diagnose_only=False):
    root = Path(root).expanduser().resolve()
    for name in ("results.tsv", "run_config.json"):
        if not (root / name).is_file():
            raise ValueError("Missing existing retrieval file: " + str(root / name))
    with (root / ".pipeline.lock").open("a") as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Another process is using this output folder") from exc
        rows = read_rows(root / "results.tsv")
        config = json.loads((root / "run_config.json").read_text())
        before = describe(rows)
        print("Saved structure retrieval:", json.dumps(before, indent=2), flush=True)
        retrieval.write_table(root / "lookup_diagnostics.tsv", retrieval.lookup_diagnostics(rows),
                              ["query_id", "status", "reason_codes", "notes"])
        targets = [r for r in rows if r["status"] in retrieval.RETRY_STATUSES]
        if diagnose_only:
            print("Per-protein reasons:", root / "lookup_diagnostics.tsv")
            return 0
        if not targets:
            print("No lookup failures or limits remain. Other unmatched proteins were not retried.")
            return 0
        hits = Path(config["hits"]) if config.get("hits") else root / "diamond_hits.tsv"
        if not hits.is_file():
            raise ValueError("Saved NR hits are unavailable; no new search was started: " + str(hits))
        for name in ("queries.unique.faa", "input_audit.tsv"):
            if not (root / name).is_file():
                raise ValueError("Required original query information is unavailable: " + name)
        uniprot_limit = max_uniprot if max_uniprot is not None else max(500, config["max_uniprot_per_hit"])
        structure_limit = max_structures if max_structures is not None else max(200, config["max_structures_per_hit"])
        if not 1 <= workers <= 8 or not 0 < api_rate < float("inf"):
            raise ValueError("Workers must be 1-8 and API rate must be positive and finite")
        if uniprot_limit < config["max_uniprot_per_hit"] or structure_limit < config["max_structures_per_hit"]:
            raise ValueError("Candidate limits may only be increased for a retry")
        archive = root / "retry_history" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
        archive.mkdir(parents=True)
        for name in ("results.tsv", "summary.json", "run_config.json", "unresolved.faa", "nonexact_queries.faa", "lookup_diagnostics.tsv", "input_audit.tsv"):
            if (root / name).is_file():
                shutil.copy2(root / name, archive / name)
        restored = restore_queries(root, rows, config, archive / "queries.faa")
        target_ids = {row["query_id"] for row in targets}
        retrieval.fasta_write(archive / "retry_targets.faa", [q for q in restored if q.id in target_ids])
        command = ["-i", str(archive / "queries.faa"), "-o", str(root),
                   "--retry-failed", "--workers", str(workers), "--api-rate", str(api_rate)]
        # Reproduce stored selection/search settings; only candidate lookup
        # depth is widened. Changing max-hits requires a new NR search.
        for key in ("min_identity", "min_query_cover", "min_target_cover", "evalue", "max_hits",
                    "prefer", "format", "min_plddt", "max_download_mb", "db", "hits"):
            if config.get(key) is not None:
                command += ["--" + key.replace("_", "-"), str(config[key])]
        command += ["--max-uniprot-per-hit", str(uniprot_limit),
                    "--max-structures-per-hit", str(structure_limit)]
        attempt = {"before": before, "retry_proteins": len(targets),
                   "arguments": command, "snapshot_directory": str(archive)}
        retrieval.atomic_json(archive / "retry.json", attempt)
        print("Retrying %d proteins using saved NR hits. Previous tables: %s" % (len(targets), archive), flush=True)
        result = retrieval.main(command, _lock=lock)
        after_rows = read_rows(root / "results.tsv")
        attempt["after"] = describe(after_rows)
        attempt["newly_recovered"] = [r["query_id"] for r in after_rows
                                       if r["query_id"] in target_ids and r["status"].startswith("matched_")]
        retrieval.atomic_json(archive / "retry.json", attempt)
        retrieval.atomic_json(root / "retry_summary.json", attempt)
        print("Newly recovered: %d; proteins still without coordinates: %d" %
              (len(attempt["newly_recovered"]), len(after_rows) - attempt["after"]["matched"]), flush=True)
        print("Remaining reasons:", json.dumps(attempt["after"]["unresolved_reason_counts"], sort_keys=True))
        print("Refresh structure_followup.py prepare before starting predictions; its old queue has not been changed.")
        return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True, type=Path, help="Existing NR-to-structures directory")
    parser.add_argument("--diagnose-only", action="store_true", help="Summarize saved reasons without network lookups")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--api-rate", type=float, default=2, help="Requests/second per host")
    parser.add_argument("--max-uniprot-per-hit", type=int, help="Default: at least 500, without lowering a previous limit")
    parser.add_argument("--max-structures-per-hit", type=int, help="Default: at least 200 per source, without lowering a previous limit")
    args = parser.parse_args(argv)
    try:
        return retry(args.input, args.workers, args.api_rate, args.max_uniprot_per_hit,
                     args.max_structures_per_hit, args.diagnose_only)
    except (ValueError, KeyError, OSError, retrieval.RemoteError) as exc:
        print("ERROR:", exc, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
