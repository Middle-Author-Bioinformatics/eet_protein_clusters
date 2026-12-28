#!/usr/bin/env python3
"""Find downloadable PDB/AlphaFold homolog structures through a local NR search.

Python >=3.9; dependencies: requests, biopython>=1.81; external tool: DIAMOND.
Example: python nr_to_structures.py -i proteins.faa --db nr.dmnd -o structures_out -t 40

NR hits are ranked by bit score. Each downloaded chain is aligned directly to
the ORIGINAL query before selection. A homolog's structure is not a prediction
of a different query sequence. Full PDB entries, including other chains and
ligands, are retained; the selected chain is identified in results.tsv.
"""

import argparse
import concurrent.futures
import csv
from collections import Counter
import fcntl
import functools
import hashlib
import io
import json
import logging
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import parse_qsl, urlencode, urlparse

try:
    import requests
    from Bio import Align, SeqIO
    from Bio.Align import substitution_matrices
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.PDB.Polypeptide import is_aa
    from Bio.SeqUtils import seq1
except ImportError as exc:
    sys.exit("Missing dependency: %s. Install requests and biopython>=1.81." % exc)

VERSION = "1.1.0"
UNIPROT = "https://rest.uniprot.org"
AFDB = "https://alphafold.ebi.ac.uk"
FIELDS = ["qseqid", "sseqid", "sallseqid", "pident", "length", "qlen", "slen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
RESULT_FIELDS = ["query_id", "status", "query_length", "representative_query", "hit_rank",
                 "nr_subject", "nr_identity", "nr_query_coverage", "nr_subject_coverage",
                 "nr_evalue", "nr_bitscore", "source", "structure_id", "uniprot_id", "chain",
                 "structure_identity", "structure_query_coverage", "structure_chain_coverage",
                 "exact_sequence_match", "mean_plddt", "resolution", "method", "file",
                 "download_url", "file_sha256", "notes", "lookup_reason_codes"]
CHECK_FIELDS = ["query_id", "hit_rank", "nr_subject", "source", "structure_id", "uniprot_id",
                "chain", "status", "identity", "query_coverage", "chain_coverage", "detail"]
STANDARD = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED = STANDARD | frozenset("BXZJUO")
RETRY_STATUSES = frozenset(("lookup_error_or_limit", "lookup_error", "candidate_limit",
                            "no_usable_mapping", "pending"))
UNIPROT_RE = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")
NCBI_RE = re.compile(r"(?:[A-Z]{2}_\d{6,12}|[A-Z]{3}\d{5,9})(?:\.\d+)?$")
PDB_RE = re.compile(r"(?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8})$", re.I)


def digest(value):
    return hashlib.sha256(value).hexdigest()


@functools.lru_cache(maxsize=40000)
def _file_digest_cached(path, mtime_ns, size):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def file_digest(path):
    path = Path(path).resolve()
    stat = path.stat()
    return _file_digest_cached(str(path), stat.st_mtime_ns, stat.st_size)


def atomic_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True), encoding="utf-8")
    tmp.replace(path)


def write_table(path, rows, fields):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


@dataclass
class Query:
    id: str
    sequence: str
    description: str
    number: int
    note: str = ""


@dataclass
class Hit:
    query: str
    subject: str
    aliases: str
    identity: float
    query_length: int
    subject_length: int
    query_coverage: float
    subject_coverage: float
    evalue: float
    bitscore: float
    rank: int = 0


def read_queries(path):
    queries, seen = [], set()
    for number, record in enumerate(SeqIO.parse(str(path), "fasta"), 1):
        if record.id in seen:
            raise ValueError("Duplicate FASTA identifier: " + record.id)
        seen.add(record.id)
        sequence = str(record.seq).upper()
        note = ""
        if sequence.endswith("*"):
            sequence = sequence[:-1]
            note = "Removed terminal translation stop (*)"
        if not sequence or set(sequence) - ALLOWED:
            raise ValueError("Invalid protein sequence for %s (allowed: standard amino acids and BXZJUO; no internal stops)" % record.id)
        if set(sequence) - STANDARD:
            note += ("; " if note else "") + "Contains ambiguous/nonstandard amino acids; cannot establish an exact standard-residue match"
        queries.append(Query(record.id, sequence, record.description, number, note))
    if not queries:
        raise ValueError("No sequences in FASTA")
    representative, by_sequence = {}, {}
    for query in queries:
        representative[query.id] = by_sequence.setdefault(query.sequence, query.id)
    return queries, representative


def fasta_write(path, queries):
    tmp = Path(str(path) + ".tmp")
    with tmp.open("w", encoding="utf-8") as handle:
        for query in queries:
            handle.write(">%s\n%s\n" % (query.description, query.sequence))
    tmp.replace(path)


def identifiers(text):
    """Return (source database, identifier) pairs, preserving NR alias order."""
    found, gis = [], []
    for token in re.split(r"[;\s\x01]+", text):
        bare_pdb = re.fullmatch(r"((?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8}))[_:]([A-Za-z0-9]+)", token, re.I)
        if bare_pdb:
            found.append(("PDB", bare_pdb.group(1).upper() + ":" + bare_pdb.group(2)))
        parts = token.split("|")
        for index, part in enumerate(parts):
            if part.lower() == "pdb" and index + 1 < len(parts) and PDB_RE.fullmatch(parts[index + 1]):
                chain = parts[index + 2] if index + 2 < len(parts) else ""
                found.append(("PDB", parts[index + 1].upper() + (":" + chain if chain else "")))
            elif part in ("sp", "tr") and index + 1 < len(parts) and UNIPROT_RE.fullmatch(parts[index + 1]):
                found.append(("UniProtKB", parts[index + 1]))
            elif NCBI_RE.fullmatch(part):
                found.append(("RefSeq_Protein" if "_" in part else "EMBL-GenBank-DDBJ_CDS", part))
            elif len(parts) == 1 and UNIPROT_RE.fullmatch(part):
                found.append(("UniProtKB", part))
            elif part == "gi" and index + 1 < len(parts) and parts[index + 1].isdigit():
                gis.append(("GI_number", parts[index + 1]))
    if not found:
        found = gis
    return list(dict.fromkeys(found))


def parse_hits(path, queries, representatives, args):
    lengths = {q.id: len(q.sequence) for q in queries}
    hits = defaultdict(dict)
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or (line.startswith("#") and line.split("\t", 1)[0] not in lengths):
                continue
            row = line.rstrip("\r\n").split("\t")
            if row == FIELDS:
                continue
            if len(row) != len(FIELDS):
                raise ValueError("DIAMOND line %s needs these 13 columns: %s" % (line_number, ",".join(FIELDS)))
            qid, sid, aliases, pid, _, qlen, slen, qs, qe, ss, se, evalue, bits = row
            if qid not in lengths:
                raise ValueError("DIAMOND query not in input FASTA: " + qid)
            if int(qlen) != lengths[qid]:
                raise ValueError("DIAMOND query length differs from FASTA for " + qid)
            qcov = 100.0 * (abs(int(qe) - int(qs)) + 1) / int(qlen)
            tcov = 100.0 * (abs(int(se) - int(ss)) + 1) / int(slen)
            pid, evalue, bits = float(pid), float(evalue), float(bits)
            if not all(math.isfinite(x) for x in (pid, qcov, tcov, evalue, bits)):
                raise ValueError("Non-finite DIAMOND value on line %s" % line_number)
            if pid < args.min_identity or qcov < args.min_query_cover or tcov < args.min_target_cover or evalue > args.evalue:
                continue
            rep = representatives[qid]
            hit = Hit(rep, sid, aliases, pid, int(qlen), int(slen), qcov, tcov, evalue, bits)
            old = hits[rep].get(sid)
            if old is None or (-bits, evalue, -pid) < (-old.bitscore, old.evalue, -old.identity):
                hits[rep][sid] = hit
    output = {}
    for qid, values in hits.items():
        ranked = sorted(values.values(), key=lambda h: (-h.bitscore, h.evalue, -h.identity, h.subject))[:args.max_hits]
        for rank, hit in enumerate(ranked, 1):
            hit.rank = rank
        output[qid] = ranked
    return output


class Cache:
    def __init__(self, path):
        self.lock = threading.RLock()
        self.db = sqlite3.connect(str(path), check_same_thread=False)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("CREATE TABLE IF NOT EXISTS cache (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        self.db.commit()

    def get(self, key):
        with self.lock:
            row = self.db.execute("SELECT value FROM cache WHERE key=?", (key,)).fetchone()
            return json.loads(row[0]) if row else None

    def set(self, key, value):
        with self.lock:
            self.db.execute("INSERT OR REPLACE INTO cache VALUES (?,?)", (key, json.dumps(value)))
            self.db.commit()

    def delete(self, key):
        with self.lock:
            self.db.execute("DELETE FROM cache WHERE key=?", (key,))
            self.db.commit()

    def refresh_missing(self):
        """Refresh negative lookups/jobs, retaining successful metadata and coordinates."""
        with self.lock:
            removed = []
            for key, raw in self.db.execute("SELECT key,value FROM cache"):
                value = json.loads(raw)
                if (key.startswith("job:") or
                    (key.startswith("map:") and not value.get("ids")) or
                    (key.startswith("json:") and value.get("data") in (None, [], {}))):
                    removed.append((key,))
            self.db.executemany("DELETE FROM cache WHERE key=?", removed)
            self.db.commit()
            return len(removed)


class RemoteError(Exception):
    pass


class API:
    def __init__(self, cache, rate=3.0, retries=5):
        self.cache, self.rate, self.retries = cache, rate, retries
        self.local = threading.local()
        self.lock = threading.Lock()
        self.host_next, self.key_locks = {}, {}
        self.mapping_errors = {}
        self.mapping_fallback_sources = set()

    def key_lock(self, key):
        with self.lock:
            return self.key_locks.setdefault(key, threading.RLock())

    def session(self):
        if not hasattr(self.local, "session"):
            self.local.session = requests.Session()
            self.local.session.headers["User-Agent"] = "NR-to-structures/" + VERSION
        return self.local.session

    def request(self, method, url, missing_ok=False, stream=False, **kwargs):
        # POST is used only to submit a read-only UniProt mapping calculation.
        for attempt in range(self.retries):
            host = urlparse(url).netloc
            with self.lock:
                now = time.monotonic()
                scheduled = max(now, self.host_next.get(host, now))
                self.host_next[host] = scheduled + 1.0 / self.rate
            time.sleep(max(0, scheduled - time.monotonic()))
            try:
                response = self.session().request(method, url, timeout=(20, 90), stream=stream, **kwargs)
                if response.status_code == 404 and missing_ok:
                    response.close()
                    return None
                if response.status_code in (429, 500, 502, 503, 504) and attempt + 1 < self.retries:
                    delay = response.headers.get("Retry-After", "")
                    response.close()
                    time.sleep(min(float(delay), 60) if delay.replace(".", "", 1).isdigit() else 2 ** (attempt + 1))
                    continue
                try:
                    response.raise_for_status()
                except requests.HTTPError as exc:
                    detail = response.text[:600].replace("\n", " ")
                    response.close()
                    raise RemoteError("%s %s: %s; %s" % (method, url, exc, detail)) from exc
                return response
            except requests.RequestException as exc:
                if attempt + 1 < self.retries and not isinstance(exc, requests.HTTPError):
                    time.sleep(2 ** (attempt + 1))
                    continue
                raise RemoteError("%s %s: %s" % (method, url, exc)) from exc

    def json(self, url, missing_ok=False, cache=True):
        key = "json:" + url
        with self.key_lock(key):
            saved = self.cache.get(key) if cache else None
            if saved is not None:
                return saved["data"]
            response = self.request("GET", url, missing_ok=missing_ok)
            try:
                value = response.json() if response is not None else None
            except ValueError as exc:
                raise RemoteError("Invalid JSON from " + url) from exc
            finally:
                if response is not None:
                    response.close()
            if cache:
                self.cache.set(key, {"data": value})
            return value

    def ensure_mappings(self, pairs):
        groups = defaultdict(list)
        for source, accession in dict.fromkeys(pairs):
            if source not in ("PDB", "UniProtKB") and self.cache.get("map:" + source + ":" + accession) is None:
                groups[source].append(accession)
        errors = {}
        for source, accessions in groups.items():
            for start in range(0, len(accessions), 1000):
                batch = sorted(accessions[start:start + 1000])
                try:
                    if source in self.mapping_fallback_sources:
                        self._map_xrefs(source, batch)
                    else:
                        try:
                            self._map_batch(source, batch)
                        except (RemoteError, ValueError, KeyError) as exc:
                            if source not in ("RefSeq_Protein", "EMBL-GenBank-DDBJ_CDS"):
                                raise
                            logging.warning("UniProt mapping service failed for %s; trying direct cross-reference search: %s", source, exc)
                            self.mapping_fallback_sources.add(source)
                            try:
                                self._map_xrefs(source, batch)
                            except (RemoteError, ValueError, KeyError) as fallback_error:
                                raise RemoteError("ID mapping: %s; cross-reference fallback: %s" % (exc, fallback_error)) from fallback_error
                    for accession in batch:
                        self.mapping_errors.pop((source, accession), None)
                except (RemoteError, ValueError, KeyError) as exc:
                    logging.warning("Mapping batch failed (%s, %d IDs): %s", source, len(batch), exc)
                    for accession in batch:
                        errors[(source, accession)] = str(exc)
                        self.mapping_errors[(source, accession)] = str(exc)
        return errors

    def _map_xrefs(self, source, ids):
        """Resolve exact external cross-references without async ID-mapping jobs."""
        database = {"RefSeq_Protein": "RefSeq", "EMBL-GenBank-DDBJ_CDS": "EMBL"}[source]
        for start in range(0, len(ids), 50):
            batch = ids[start:start + 50]
            mapped = {accession: [] for accession in batch}
            by_base = defaultdict(list)
            for accession in batch:
                by_base[accession.split(".")[0]].append(accession)
            query = " OR ".join("xref:%s-%s" % (database.lower(), accession) for accession in batch)
            url = UNIPROT + "/uniprotkb/search?" + urlencode({"query": "(" + query + ")",
                    "format": "json", "size": 500, "fields": "accession,xref_embl,xref_refseq"})
            visited, returned, expected_total = set(), 0, None
            while url:
                if url in visited:
                    raise RemoteError("UniProt cross-reference search repeated a page")
                visited.add(url)
                response = self.request("GET", url)
                try:
                    page = response.json()
                    next_url = response.links.get("next", {}).get("url")
                    total = getattr(response, "headers", {}).get("x-total-results")
                    if total is not None:
                        if expected_total is None:
                            expected_total = int(total)
                        elif expected_total != int(total):
                            raise RemoteError("UniProt cross-reference result count changed between pages")
                finally:
                    response.close()
                if not isinstance(page, dict) or not isinstance(page.get("results"), list):
                    raise RemoteError("Unexpected UniProt cross-reference search response")
                for entry in page["results"]:
                    accession = entry["primaryAccession"]
                    if not UNIPROT_RE.fullmatch(accession):
                        raise RemoteError("Invalid accession in UniProt cross-reference search")
                    for ref in entry.get("uniProtKBCrossReferences", []):
                        if ref.get("database") != database:
                            continue
                        references = ([ref.get("id", "")] if database == "RefSeq" else
                                      [p.get("value", "") for p in ref.get("properties", []) if p.get("key") == "ProteinId"])
                        for value in references:
                            for original in by_base.get(value.split(".")[0], []):
                                if original == value or "." not in original:
                                    mapped[original].append(accession)
                    returned += 1
                url = next_url
            if expected_total is not None and returned != expected_total:
                raise RemoteError("Incomplete UniProt cross-reference search results")
            # Commit only complete pages. An HTTP/schema/pagination failure is
            # never converted into a successful empty mapping.
            for accession, values in mapped.items():
                self.cache.set("map:" + source + ":" + accession,
                               {"ids": sorted(set(values)), "method": "uniprotkb_cross_reference_search"})

    def _map_batch(self, source, ids):
        key = "job:" + source + ":" + digest("\n".join(ids).encode())
        job = self.cache.get(key)
        resumed_job = job is not None
        if job is None:
            response = self.request("POST", UNIPROT + "/idmapping/run", data={
                "from": source, "to": "UniProtKB", "ids": ",".join(ids)})
            try:
                job = response.json()
            finally:
                response.close()
            if "jobId" not in job:
                raise RemoteError("UniProt did not return a job ID: " + str(job))
            self.cache.set(key, job)
        job_id = job["jobId"]
        logging.info("UniProt mapping: %s, %d identifiers, job %s", source, len(ids), job_id)
        deadline = time.monotonic() + 1800
        polls = 0
        while True:
            try:
                status = self.json(UNIPROT + "/idmapping/status/" + job_id, cache=False)
            except RemoteError as exc:
                response = getattr(exc.__cause__, "response", None)
                if resumed_job and response is not None and response.status_code in (404, 410):
                    self.cache.delete(key)
                    return self._map_batch(source, ids)
                if response is not None and response.status_code == 400:
                    # Backend mapping jobs can fail with HTTP 400/jobStatus ERROR
                    # (including server-side SSL/503 failures); do not retain
                    # this failed job as a resumable calculation.
                    self.cache.delete(key)
                raise
            if not isinstance(status, dict):
                raise RemoteError("Unexpected UniProt job-status response")
            state = status.get("jobStatus")
            if state not in ("RUNNING", "NEW"):
                if state not in (None, "FINISHED"):
                    self.cache.delete(key)
                    raise RemoteError("UniProt mapping failed: " + str(status))
                if state is None and not any(k in status for k in ("results", "failedIds")):
                    raise RemoteError("UniProt job status has neither jobStatus nor results/failedIds")
                break
            if time.monotonic() > deadline:
                raise RemoteError("Mapping job still running; rerun to resume: " + job_id)
            if polls and polls % 10 == 0:
                logging.info("UniProt mapping job %s is still running", job_id)
            polls += 1
            time.sleep(3)
        # UniProt can choose a different results route; follow the service's
        # advertised URL instead of constructing a database-specific endpoint.
        details = self.json(UNIPROT + "/idmapping/details/" + job_id, cache=False)
        if not isinstance(details, dict) or not details.get("redirectURL"):
            raise RemoteError("UniProt mapping details contain no redirectURL")
        parsed = urlparse(details["redirectURL"])
        if parsed.scheme != "https" or parsed.netloc != urlparse(UNIPROT).netloc:
            raise RemoteError("Unexpected UniProt mapping-results URL")
        params = dict(parse_qsl(parsed.query))
        params.update(format="json", size=500, fields="accession,length")
        url = parsed._replace(query=urlencode(params)).geturl()
        mapped = {accession: [] for accession in ids}
        visited, returned, expected_total = set(), 0, None
        while url:
            if url in visited:
                raise RemoteError("UniProt mapping pagination repeated a page")
            visited.add(url)
            response = self.request("GET", url)
            try:
                page = response.json()
                link = response.links.get("next", {}).get("url")
                total = getattr(response, "headers", {}).get("x-total-results")
                if total is not None:
                    if expected_total is None:
                        expected_total = int(total)
                    elif expected_total != int(total):
                        raise RemoteError("UniProt mapping result count changed between pages")
            finally:
                response.close()
            if (not isinstance(page, dict) or
                not any(k in page for k in ("results", "failedIds")) or
                not isinstance(page.get("results", []), list)):
                raise RemoteError("Unexpected UniProt mapping-results response")
            for item in page.get("results", []):
                target = item["to"]
                accession = target["primaryAccession"] if isinstance(target, dict) else target
                if item["from"] not in mapped or not isinstance(accession, str) or not UNIPROT_RE.fullmatch(accession):
                    raise RemoteError("Unexpected identifier in UniProt mapping results")
                mapped[item["from"]].append(accession)
                returned += 1
            url = link
        if expected_total is not None and returned != expected_total:
            raise RemoteError("Incomplete UniProt mapping results: expected %d, received %d" % (expected_total, returned))
        for accession, values in mapped.items():
            self.cache.set("map:" + source + ":" + accession, {"ids": sorted(set(values))})


def mapping_pairs(hit):
    pairs = identifiers(hit.subject + ";" + hit.aliases)
    expanded = []
    for source, accession in pairs:
        expanded.append((source, accession))
        if source in ("RefSeq_Protein", "EMBL-GenBank-DDBJ_CDS") and "." in accession:
            expanded.append((source, accession.split(".")[0]))
    return list(dict.fromkeys(expanded))


def lookup_reasons(notes):
    """Stable, nonexclusive reason codes; also interpret legacy notes."""
    text = notes.lower() if isinstance(notes, str) else "; ".join(notes).lower()
    reasons = []
    for code, fragments in (
        ("mapping_error", ("mapping lookup failed", "mapping batch failed", "[mapping_error]")),
        ("no_usable_mapping", ("no usable uniprot/pdb mapping",)),
        ("unrecognized_accession", ("[unrecognized_accession]",)),
        ("candidate_limit", ("reached --", "exceeds --max-download-mb")),
        ("remote_error", ("[remote_error]", "http", "timed out", "connectionerror")),
        ("coordinate_validation_error", ("[coordinate_validation_error]",)),
    ):
        if any(fragment in text for fragment in fragments):
            reasons.append(code)
    return reasons


def unresolved_status(has_hits, notes):
    reasons = set(lookup_reasons(notes))
    if reasons - {"no_usable_mapping"}:
        return "lookup_error_or_limit"
    if "no_usable_mapping" in reasons:
        return "no_usable_mapping"
    return "no_acceptable_structure" if has_hits else "no_nr_hit_passed_filters"


def lookup_diagnostics(rows):
    """One diagnostic record per unresolved protein, never an absence claim."""
    output = []
    for row in rows:
        if row["status"].startswith("matched_"):
            continue
        codes = row.get("lookup_reason_codes", "").split(";") if row.get("lookup_reason_codes") else lookup_reasons(row.get("notes", ""))
        if not codes:
            codes = ["unclassified_lookup_failure" if row["status"] in RETRY_STATUSES else row["status"]]
        output.append({"query_id": row["query_id"], "status": row["status"],
                       "reason_codes": ";".join(codes), "notes": row.get("notes", "")})
    return output


def alignment_metrics(query, target):
    if not target:
        return None
    if query == target and not (set(query) - STANDARD):
        return dict(identity=100.0, query_coverage=100.0, chain_coverage=100.0,
                    exact_sequence_match=True)
    # Nonstandard residues are replaced for scoring only, not for identity counting.
    allowed_score = frozenset("ACDEFGHIKLMNPQRSTVWYBZX")
    q_score = "".join(c if c in allowed_score else "X" for c in query)
    t_score = "".join(c if c in allowed_score else "X" for c in target)
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignments = aligner.align(q_score, t_score)
    try:
        alignment = alignments[0]
    except IndexError:
        return None
    coordinates = alignment.coordinates
    identical = paired = columns = 0
    for index in range(coordinates.shape[1] - 1):
        qs, qe = map(int, coordinates[0, index:index + 2])
        ts, te = map(int, coordinates[1, index:index + 2])
        dq, dt = qe - qs, te - ts
        columns += max(dq, dt)
        if dq and dt:
            paired += dq
            identical += sum(a == b and a in STANDARD for a, b in zip(query[qs:qe], target[ts:te]))
    if not columns:
        return None
    return dict(identity=100.0 * identical / columns,
                query_coverage=100.0 * paired / len(query),
                chain_coverage=100.0 * paired / len(target), exact_sequence_match=False)


def read_chains(path, fmt):
    parser = MMCIFParser(QUIET=True) if fmt == "cif" else PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("model", str(path))
    except Exception as exc:
        raise ValueError("Cannot parse coordinate file: " + str(exc)) from exc
    try:
        first = next(structure.get_models())
    except StopIteration as exc:
        raise ValueError("No model in coordinate file") from exc
    chains = {}
    for chain in first:
        residues = [r for r in chain if is_aa(r, standard=False) and "CA" in r]
        sequence = "".join(seq1(r.resname, custom_map={"MSE": "M", "SEC": "U", "PYL": "O"}, undef_code="X")
                           for r in residues)
        if sequence:
            chains[chain.id] = sequence
    if not chains:
        raise ValueError("No amino-acid chains with C-alpha coordinates")
    return chains


class Resolver:
    def __init__(self, args, api, output):
        self.args, self.api, self.output = args, api, output
        self.chain_cache = {}
        self.chain_lock = threading.Lock()
        self.audit_lock = threading.Lock()
        self.audit_path = output / "candidate_checks.tsv"
        if not self.audit_path.exists():
            write_table(self.audit_path, [], CHECK_FIELDS)

    def audit(self, **row):
        with self.audit_lock, self.audit_path.open("a", encoding="utf-8", newline="") as handle:
            csv.DictWriter(handle, fieldnames=CHECK_FIELDS, delimiter="\t", extrasaction="ignore").writerow(row)

    def mappings(self, hit):
        pdbs, uniprots, errors = [], [], []
        for source, accession in mapping_pairs(hit):
            if source == "PDB":
                pdbs.append(accession)
            elif source == "UniProtKB":
                uniprots.append(accession)
            else:
                saved = self.api.cache.get("map:" + source + ":" + accession)
                if saved is None:
                    detail = self.api.mapping_errors.get((source, accession), "No completed mapping response")
                    errors.append("[mapping_error] Mapping lookup failed: " + source + ":" + accession + ": " + detail)
                else:
                    uniprots.extend(saved["ids"])
        return list(dict.fromkeys(pdbs)), list(dict.fromkeys(uniprots)), errors

    def candidates(self, uniprot, source):
        if source == "alphafold":
            models = self.api.json(AFDB + "/api/prediction/" + uniprot, missing_ok=True) or []
            if not isinstance(models, list):
                raise RemoteError("Unexpected AlphaFold response for " + uniprot)
            models = sorted(models, key=lambda x: (-float(x.get("globalMetricValue") or 0),
                                                   str(x.get("modelEntityId", x.get("entryId", "")))))
            for model in models:
                confidence = float(model.get("globalMetricValue") or 0)
                if confidence < self.args.min_plddt:
                    continue
                url = model.get("cifUrl" if self.args.format == "cif" else "pdbUrl")
                if url:
                    yield dict(source="AlphaFold", structure_id=model.get("modelEntityId") or model.get("entryId", ""),
                               uniprot_id=uniprot, chain=model.get("chainId", ""),
                               mean_plddt=model.get("globalMetricValue", ""), url=url, method="predicted",
                               resolution="", model_uniprot=model.get("uniprotAccession", ""))
        else:
            data = self.api.json("https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/" + uniprot,
                                 missing_ok=True) or {}
            if not isinstance(data, dict):
                raise RemoteError("Unexpected PDBe response for " + uniprot)
            entries = data.get(uniprot, data.get(uniprot.upper(), []))
            seen = set()
            for entry in entries:
                key = (entry["pdb_id"], entry.get("chain_id", ""))
                if key in seen:
                    continue
                seen.add(key)
                yield self.pdb_candidate(key[0], key[1], uniprot, entry)

    def pdb_candidate(self, pdb, chain="", uniprot="", info=None):
        info = info or {}
        return dict(source="PDB", structure_id=pdb.upper(), chain=chain, uniprot_id=uniprot,
                    mean_plddt="", resolution=info.get("resolution", ""),
                    method=info.get("experimental_method", "PDB entry"),
                    url="https://files.rcsb.org/download/" + pdb.upper() + "." + self.args.format)

    def fetch(self, candidate):
        key = candidate["source"] + ":" + candidate["structure_id"] + ":" + self.args.format + ":" + candidate["url"]
        with self.api.key_lock("file:" + key):
            filename = digest(key.encode()) + "." + self.args.format
            path = self.output / "cache" / "structures" / filename
            if not path.exists():
                response = self.api.request("GET", candidate["url"], stream=True)
                tmp = path.with_suffix(path.suffix + ".part")
                try:
                    size = 0
                    with tmp.open("wb") as handle:
                        for block in response.iter_content(chunk_size=1024 * 1024):
                            size += len(block)
                            if size > self.args.max_download_mb * 1024 * 1024:
                                raise RemoteError("Structure exceeds --max-download-mb")
                            handle.write(block)
                    # Parse before accepting the downloaded file into the cache.
                    chains = read_chains(tmp, self.args.format)
                    tmp.replace(path)
                finally:
                    response.close()
                    if tmp.exists():
                        tmp.unlink()
                with self.chain_lock:
                    self.chain_cache[key] = chains
            with self.chain_lock:
                chains = self.chain_cache.get(key)
            if chains is None:
                chains = read_chains(path, self.args.format)
                with self.chain_lock:
                    self.chain_cache[key] = chains
            return path, chains

    def examine(self, query, hit, candidate):
        audit = dict(query_id=query.id, hit_rank=hit.rank, nr_subject=hit.subject,
                     source=candidate["source"], structure_id=candidate["structure_id"],
                     uniprot_id=candidate["uniprot_id"], chain=candidate["chain"])
        path, chains = self.fetch(candidate)
        if candidate["chain"]:
            chains = {candidate["chain"]: chains[candidate["chain"]]} if candidate["chain"] in chains else {}
        best = None
        for chain, sequence in chains.items():
            stats = alignment_metrics(query.sequence, sequence)
            if stats is None:
                continue
            qualifies = (stats["identity"] + 1e-8 >= self.args.min_identity and
                         stats["query_coverage"] + 1e-8 >= self.args.min_query_cover and
                         stats["chain_coverage"] + 1e-8 >= self.args.min_target_cover)
            if not qualifies:
                self.audit(**dict(audit, chain=chain, status="chain_below_threshold", **{
                    key: round(stats[key], 4) for key in ("identity", "query_coverage", "chain_coverage")}))
                continue
            if best is None or (stats["identity"], stats["query_coverage"]) > (best[1]["identity"], best[1]["query_coverage"]):
                best = (chain, stats)
        if best is None:
            if not chains:
                self.audit(**dict(audit, status="chain_not_found", detail="Mapped author chain absent from coordinate file"))
            return None
        chain, stats = best
        self.audit(**dict(audit, chain=chain, status="selected", **{
            key: round(stats[key], 4) for key in ("identity", "query_coverage", "chain_coverage")}))
        return dict(status="matched_exact" if stats["exact_sequence_match"] else "matched_homolog",
                    query_id=query.id, query_length=len(query.sequence), hit_rank=hit.rank,
                    nr_subject=hit.subject, nr_identity=hit.identity, nr_query_coverage=round(hit.query_coverage, 4),
                    nr_subject_coverage=round(hit.subject_coverage, 4), nr_evalue=hit.evalue, nr_bitscore=hit.bitscore,
                    source=candidate["source"], structure_id=candidate["structure_id"],
                    uniprot_id=candidate["uniprot_id"], chain=chain,
                    structure_identity=round(stats["identity"], 4),
                    structure_query_coverage=round(stats["query_coverage"], 4),
                    structure_chain_coverage=round(stats["chain_coverage"], 4),
                    exact_sequence_match=stats["exact_sequence_match"], mean_plddt=candidate["mean_plddt"],
                    resolution=candidate["resolution"], method=candidate["method"],
                    download_url=candidate["url"], cache_path=str(path),
                    notes="Template coordinate sequence differs from or does not fully cover the query" if not stats["exact_sequence_match"] else "")

    def resolve(self, query, hit, seen):
        pdbs, uniprots, errors = self.mappings(hit)
        if not pdbs and not uniprots:
            errors.append("No usable UniProt/PDB mapping for NR hit " + hit.subject)
        if not mapping_pairs(hit):
            errors.append("[unrecognized_accession] No supported accession in NR hit " + hit.subject)
            self.audit(query_id=query.id, hit_rank=hit.rank, nr_subject=hit.subject,
                       status="unrecognized_accession", detail=hit.aliases)
        for detail in errors:
            self.audit(query_id=query.id, hit_rank=hit.rank, nr_subject=hit.subject,
                       status="mapping_error" if "[mapping_error]" in detail else "mapping_unavailable", detail=detail)
        if len(uniprots) > self.args.max_uniprot_per_hit:
            errors.append("Reached --max-uniprot-per-hit limit")
            uniprots = uniprots[:self.args.max_uniprot_per_hit]
        order = ("pdb", "alphafold") if self.args.prefer == "pdb" else ("alphafold", "pdb")
        def all_candidates():
            for source in order:
                if source == "pdb":
                    for pdb in pdbs:
                        pdb_id, _, chain = pdb.partition(":")
                        yield self.pdb_candidate(pdb_id, chain)
                for uniprot in uniprots:
                    try:
                        yield from self.candidates(uniprot, source)
                    except (RemoteError, ValueError, KeyError) as exc:
                        errors.append("[remote_error] " + str(exc))
                        self.audit(query_id=query.id, hit_rank=hit.rank, nr_subject=hit.subject,
                                   source=source, uniprot_id=uniprot, status="lookup_error", detail=str(exc))
        checked = defaultdict(int)
        limited_sources = set()
        for candidate in all_candidates():
            key = (candidate["source"], candidate["structure_id"], candidate["chain"])
            if key in seen:
                continue
            source = candidate["source"]
            if checked[source] >= self.args.max_structures_per_hit:
                if source not in limited_sources:
                    errors.append("Reached --max-structures-per-hit limit for " + source)
                    limited_sources.add(source)
                continue
            checked[source] += 1
            seen.add(key)
            try:
                result = self.examine(query, hit, candidate)
                if result:
                    return result, errors
            except (RemoteError, ValueError, KeyError, OSError, IndexError, RuntimeError, MemoryError) as exc:
                errors.append(("[remote_error] " if isinstance(exc, RemoteError) else "[coordinate_validation_error] ") + str(exc))
                self.audit(query_id=query.id, hit_rank=hit.rank, nr_subject=hit.subject,
                           source=candidate["source"], structure_id=candidate["structure_id"],
                           uniprot_id=candidate["uniprot_id"], status="download_or_validation_error", detail=str(exc))
                # Retry transient failures if the same candidate occurs at a later NR rank.
                seen.discard(key)
        return None, errors


def run_diamond(args, output, unique):
    # Follow-up preparation also needs the sequences when --hits skips searching.
    query_file = output / "queries.unique.faa"
    fasta_write(query_file, unique)
    if args.hits:
        return args.hits.resolve()
    hits = output / "diamond_hits.tsv"
    if hits.exists():
        return hits
    if not args.db:
        raise ValueError("Provide --db for an NR search, or --hits for an existing 13-column result")
    if shutil.which(args.diamond) is None:
        raise ValueError("DIAMOND executable not found: " + args.diamond)
    tmp = hits.with_suffix(".tsv.part")
    command = [args.diamond, "blastp", "--query", str(query_file), "--db", str(args.db),
               "--out", str(tmp), "--threads", str(args.threads), "--sensitive",
               "--id", str(args.min_identity), "--query-cover", str(args.min_query_cover),
               "--subject-cover", str(args.min_target_cover), "--evalue", str(args.evalue),
               "--max-target-seqs", str(args.max_hits), "--outfmt", "6"] + FIELDS
    logging.info("Running DIAMOND against %s", args.db)
    atomic_json(output / "diamond_command.json", {"argv": command})
    with (output / "diamond.log").open("a") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    tmp.replace(hits)
    return hits


def query_filename(query, fmt):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", query.id)[:120].strip(".") or "query"
    return "%06d_%s.%s" % (query.number, safe, fmt)


def main(argv=None, _lock=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", type=Path, required=True, help="Protein FASTA")
    parser.add_argument("--db", type=Path, help="Existing local NR DIAMOND database (.dmnd or prefix)")
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("-t", "--threads", type=int, default=16, help="DIAMOND CPU threads")
    parser.add_argument("--min-identity", type=float, default=95, help="Minimum percent identity (NR AND downloaded chain)")
    parser.add_argument("--min-query-cover", type=float, default=95, help="Minimum percent query coverage (NR AND downloaded chain)")
    parser.add_argument("--min-target-cover", type=float, default=95, help="Minimum percent target/chain coverage")
    parser.add_argument("--evalue", type=float, default=1e-5)
    parser.add_argument("--max-hits", type=int, default=100, help="Maximum ranked NR subjects checked per query")
    parser.add_argument("--prefer", choices=["pdb", "alphafold"], default="pdb", help="Source preference within each NR hit")
    parser.add_argument("--format", choices=["cif", "pdb"], default="cif")
    parser.add_argument("--min-plddt", type=float, default=0, help="Optional minimum mean AlphaFold pLDDT")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent structure lookups (1-8)")
    parser.add_argument("--api-rate", type=float, default=3, help="Maximum requests/second per host")
    parser.add_argument("--max-uniprot-per-hit", type=int, default=100)
    parser.add_argument("--max-structures-per-hit", type=int, default=50, help="Candidate download limit per source per NR hit")
    parser.add_argument("--max-download-mb", type=float, default=250)
    parser.add_argument("--diamond", default="diamond", help="DIAMOND executable")
    parser.add_argument("--hits", type=Path, help="Reuse an existing TSV with the 13 columns listed in the README")
    parser.add_argument("--retry-failed", action="store_true", help="Retry only saved lookup/mapping failures and limits; refresh negative lookups and preserve other results")
    args = parser.parse_args(argv)
    if any(not 0 < value <= 100 for value in (args.min_identity, args.min_query_cover, args.min_target_cover)):
        parser.error("Identity and coverage values must be in (0,100]")
    if not 0 <= args.min_plddt <= 100 or not 1 <= args.workers <= 8:
        parser.error("pLDDT must be 0-100 and workers 1-8")
    if min(args.max_hits, args.max_uniprot_per_hit, args.max_structures_per_hit, args.threads) < 1:
        parser.error("Thread and candidate limits must be positive")
    if not all(math.isfinite(v) for v in (args.api_rate, args.max_download_mb, args.evalue, args.min_plddt)) or args.api_rate <= 0 or args.max_download_mb <= 0 or args.evalue <= 0:
        parser.error("Rate, download limit and E-value must be positive")
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    output = args.output
    process_lock = _lock or (output / ".pipeline.lock").open("a")
    if _lock is None:
        try:
            fcntl.flock(process_lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Another process is using this output folder") from exc
    config_file = output / "run_config.json"
    previous_config = json.loads(config_file.read_text()) if config_file.exists() else None
    result_path = output / "results.tsv"
    previous_rows = {}
    if result_path.exists():
        with result_path.open() as handle:
            previous_rows = {row["query_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if args.retry_failed and (not previous_config or not previous_rows):
        raise ValueError("--retry-failed requires an existing run_config.json and results.tsv")
    queries, representatives = read_queries(args.input)
    if args.retry_failed and set(previous_rows) != {q.id for q in queries}:
        raise ValueError("Saved results and input FASTA contain different query IDs")
    by_id = {q.id: q for q in queries}
    unique = [q for q in queries if representatives[q.id] == q.id]
    config = {k: v for k, v in vars(args).items() if k not in ("input", "output", "threads", "workers", "api_rate", "diamond", "retry_failed")}
    config = {k: str(v.resolve()) if isinstance(v, Path) else v for k, v in config.items()}
    config.update(version=VERSION, input_sha256=digest(json.dumps([(q.id, q.sequence) for q in queries]).encode()))
    if args.hits:
        config["hits_sha256"] = file_digest(args.hits)
    if args.db:
        db_file = args.db if args.db.exists() else Path(str(args.db) + ".dmnd")
        if not db_file.exists() and not args.hits and not (output / "diamond_hits.tsv").is_file():
            raise ValueError("NR DIAMOND database does not exist: " + str(args.db))
        if db_file.exists():
            config["db_size"] = db_file.stat().st_size
            config["db_mtime_ns"] = db_file.stat().st_mtime_ns
        elif previous_config:
            for key in ("db_size", "db_mtime_ns"):
                if key in previous_config:
                    config[key] = previous_config[key]
    if previous_config:
        old, new = dict(previous_config), dict(config)
        # Software fixes and more extensive candidate lookup can reuse the same
        # search. Thresholds, input and the actual NR-search depth stay fixed.
        old.pop("version", None)
        new.pop("version", None)
        if args.retry_failed:
            for key in ("max_uniprot_per_hit", "max_structures_per_hit", "max_download_mb"):
                if new.get(key, 0) < old.get(key, 0):
                    raise ValueError("Retry limits may only be increased: " + key)
                old.pop(key, None)
                new.pop(key, None)
        if old != new:
            raise ValueError("Output folder belongs to a different FASTA/database/settings. Use a new output folder.")
    # Keep the original run settings so an enclosing eet_pipeline resume can
    # still invoke its original command. Expanded lookup limits belong to this
    # retry attempt (recorded in summary/history), not to the saved NR search.
    atomic_json(config_file, previous_config if args.retry_failed else config)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(output / "run.log"), logging.StreamHandler()])
    logging.info("%d input proteins; %d unique sequences", len(queries), len(unique))
    if not args.retry_failed or not (output / "input_audit.tsv").exists():
        write_table(output / "input_audit.tsv", [dict(query_id=q.id, description=q.description,
                    representative_query=representatives[q.id], length=len(q.sequence), note=q.note) for q in queries],
                    ["query_id", "description", "representative_query", "length", "note"])
    for directory in (output / "structures", output / "cache", output / "cache" / "structures"):
        directory.mkdir(exist_ok=True)
    hits_file = run_diamond(args, output, unique)
    hits = parse_hits(hits_file, queries, representatives, args)
    api = API(Cache(output / "cache" / "lookups.sqlite3"), args.api_rate)
    if args.retry_failed:
        logging.info("Refreshed %d cached negative lookups/old mapping jobs", api.cache.refresh_missing())
    resolver = Resolver(args, api, output)
    selected, errors = {}, defaultdict(list)
    if result_path.exists():
        with result_path.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["query_id"] != row.get("representative_query") or not row["status"].startswith("matched_"):
                    continue
                file = output / row["file"]
                if file.exists():
                    if file_digest(file) != row["file_sha256"]:
                        raise ValueError("Previously selected file has changed; refusing to overwrite: " + str(file))
                    row["cache_path"] = str(file)
                    selected[row["query_id"]] = row
                elif args.retry_failed:
                    raise ValueError("Previously selected structure is missing: " + str(file))
    retry_targets = ({representatives[pid] for pid, row in previous_rows.items()
                      if row["status"] in RETRY_STATUSES} if args.retry_failed else None)
    if retry_targets is not None:
        logging.info("Retrying %d unique lookup failures; preserving all other results", len(retry_targets))
    seen = defaultdict(set)
    def save_results(final=False):
        rows = []
        for query in queries:
            rep = representatives[query.id]
            if rep in selected:
                row = dict(selected[rep])
                filename = "structures/" + query_filename(query, args.format)
                destination = output / filename
                if not destination.exists():
                    temporary = destination.with_suffix(destination.suffix + ".part")
                    shutil.copy2(row["cache_path"], temporary)
                    temporary.replace(destination)
                elif file_digest(destination) != file_digest(row["cache_path"]):
                    raise ValueError("Existing output differs from selected structure: " + str(destination))
                row.update(query_id=query.id, query_length=len(query.sequence), representative_query=rep,
                           file=filename, file_sha256=file_digest(destination))
                rows.append(row)
            else:
                if retry_targets is not None and rep not in retry_targets:
                    rows.append(dict(previous_rows[query.id]))
                    continue
                status = "pending"
                if final:
                    status = unresolved_status(bool(hits.get(rep)), errors[rep])
                rows.append(dict(query_id=query.id, query_length=len(query.sequence), representative_query=rep,
                                 status=status, notes="; ".join(dict.fromkeys(errors[rep]))[:3000],
                                 lookup_reason_codes=";".join(lookup_reasons(errors[rep]))))
        write_table(result_path, rows, RESULT_FIELDS)
        return rows
    save_results()
    max_rank = max((len(h) for h in hits.values()), default=0)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for index in range(max_rank):
            active = [(query, hits[query.id][index]) for query in unique
                      if query.id not in selected and (retry_targets is None or query.id in retry_targets)
                      and index < len(hits.get(query.id, []))]
            if not active:
                continue
            logging.info("NR rank %d: checking %d unresolved queries", index + 1, len(active))
            all_pairs = [pair for _, hit in active for pair in mapping_pairs(hit)]
            api.ensure_mappings(all_pairs)
            futures = {pool.submit(resolver.resolve, query, hit, seen[query.id]): query.id for query, hit in active}
            for number, future in enumerate(concurrent.futures.as_completed(futures), 1):
                qid = futures[future]
                result, failures = future.result()
                errors[qid].extend(failures)
                if result:
                    selected[qid] = result
                if number % 25 == 0:
                    save_results()
                    logging.info("Rank %d: %d/%d checked; %d unique queries have structures", index + 1, number, len(active), len(selected))
            save_results()
            logging.info("Rank %d complete: %d/%d unique queries matched", index + 1, len(selected), len(unique))
    for query in unique:
        if (query.id not in selected and (retry_targets is None or query.id in retry_targets)
                and len(hits.get(query.id, [])) >= args.max_hits):
            errors[query.id].append("Reached --max-hits limit; additional NR hits were not assessed")
    rows = save_results(final=True)
    diagnostics = lookup_diagnostics(rows)
    write_table(output / "lookup_diagnostics.tsv", diagnostics, ["query_id", "status", "reason_codes", "notes"])
    reason_counts = Counter(code for row in diagnostics for code in row["reason_codes"].split(";"))
    unresolved = [q for q in queries if representatives[q.id] not in selected]
    nonexact = [q for q in queries if representatives[q.id] not in selected or selected[representatives[q.id]]["status"] != "matched_exact"]
    fasta_write(output / "unresolved.faa", unresolved)
    fasta_write(output / "nonexact_queries.faa", nonexact)
    summary = dict(version=VERSION, input_proteins=len(queries), unique_sequences=len(unique),
                   matched_proteins=sum(r["status"].startswith("matched_") for r in rows),
                   exact_matches=sum(r["status"] == "matched_exact" for r in rows),
                   homolog_matches=sum(r["status"] == "matched_homolog" for r in rows),
                   unresolved_proteins=len(unresolved), unresolved_unique_sequences=len(unique) - len(selected),
                   queries_with_lookup_errors_or_limits=sum(r["status"] == "lookup_error_or_limit" for r in rows),
                   retrieval_status=dict(Counter(r["status"] for r in rows)),
                   unresolved_reason_counts=dict(reason_counts),
                   lookup_limits=dict(max_hits=args.max_hits, max_uniprot_per_hit=args.max_uniprot_per_hit,
                                      max_structures_per_hit=args.max_structures_per_hit),
                   note="Downloaded homolog structures are not predictions of differing query sequences. Unresolved status is bounded by the NR hit, mapping and candidate limits; it does not prove that no structure exists.")
    atomic_json(output / "summary.json", summary)
    logging.info("Finished: %s", json.dumps(summary))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.CalledProcessError, RemoteError) as exc:
        logging.error("%s", exc)
        sys.exit(1)
