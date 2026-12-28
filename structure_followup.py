#!/usr/bin/env python3
"""Keep annotations, predict missing proteins with ESMFold, and cluster structures.

Run --help or see README.md. Python >=3.9. Only prepare needs Biopython;
predict uses the existing ESMFold environment; cluster needs Foldseek on PATH.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
import gzip
import hashlib
from html.parser import HTMLParser
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

VERSION = "1.0.0"
MATCHED = {"matched_exact", "matched_homolog"}
STANDARD_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
AA3 = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV"))
AA3.update({"UNK": "X", "MSE": "M", "SEC": "U", "PYL": "O"})
ANNOTATION_COLUMNS = [
    "protein_id", "sequence_cluster", "top_nr_product", "top_nr_taxon", "domains",
    "surface_domain", "heme_motif_count", "g5_context", "sortase_machinery",
    "family_predicted_gene", "family_predicted_product", "family_annotation_group",
    "family_candidate_status", "family_screening_decision", "family_decision_reason",
    "family_notes",
]


def sha256(value):
    return hashlib.sha256(value).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def write_json(path, value):
    atomic_text(path, json.dumps(value, ensure_ascii=False, indent=2) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def scalar(value):
    if value is None:
        return ""
    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False)
    return value


def write_tsv(path, rows, columns=None):
    import io
    columns = columns or list(dict.fromkeys(k for row in rows for k in row))
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=columns, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    writer.writerows({k: scalar(v) for k, v in row.items()} for row in rows)
    atomic_text(path, buffer.getvalue())


def read_fasta(path):
    records, identifier, parts = {}, None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    _add_fasta(records, identifier, parts)
                if not line[1:].split():
                    raise ValueError(f"Empty FASTA identifier in {path}")
                identifier = line[1:].split()[0]
                parts = []
            elif identifier is None:
                raise ValueError(f"Sequence before first FASTA header in {path}")
            else:
                parts.append(re.sub(r"\s+", "", line).upper())
    if identifier is not None:
        _add_fasta(records, identifier, parts)
    return records


def _add_fasta(records, identifier, parts):
    sequence = "".join(parts)
    if not sequence:
        raise ValueError(f"Empty FASTA sequence: {identifier}")
    if identifier in records:
        raise ValueError(f"Duplicate FASTA identifier: {identifier}")
    records[identifier] = sequence


class AnnotationParser(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.active = False
        self.parts = []

    def handle_starttag(self, tag, attrs):
        if tag == "script" and dict(attrs).get("id") == "report-data":
            self.active = True

    def handle_data(self, data):
        if self.active:
            self.parts.append(data)

    def handle_endtag(self, tag):
        if tag == "script":
            self.active = False


def read_annotations(path):
    text = Path(path).read_text(encoding="utf-8")
    if str(path).lower().endswith(".json"):
        data = json.loads(text)
    else:
        parser = AnnotationParser()
        parser.feed(text)
        if not parser.parts:
            raise ValueError("No <script id='report-data'> annotation data in the HTML")
        data = json.loads("".join(parser.parts))
    if not isinstance(data.get("nodes"), list) or not isinstance(data.get("clusters"), list):
        raise ValueError("Expected the sequence report's nodes and clusters arrays")
    families = {c["cluster"]: c for c in data["clusters"]}
    rows = {}
    for node in data["nodes"]:
        pid = node["protein_id"]
        if pid in rows:
            raise ValueError(f"Duplicate protein in annotation HTML: {pid}")
        family = families.get(node.get("cluster"), {})
        row = {k: node.get(k, "") for k in ANNOTATION_COLUMNS if not k.startswith("family_")}
        row["sequence_cluster"] = node.get("cluster", "")
        row["domains"] = "; ".join(node.get("domains") or [])
        for key in ANNOTATION_COLUMNS:
            if key.startswith("family_"):
                row[key] = family.get(key[len("family_"):], "")
        rows[pid] = row
    return data, rows


def pdb_info(path):
    """Validate a single-chain prediction and calculate residue-weighted CA pLDDT."""
    residues = {}
    chains = set()
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM  ", "HETATM")) or line[12:16].strip() != "CA":
                continue
            if line[16:17] not in {" ", "A"}:
                continue
            chain = line[21:22]
            residue = (chain, line[22:27])
            if residue in residues:
                continue
            score = float(line[60:66])
            if not math.isfinite(score) or not 0 <= score <= 100:
                raise ValueError("Invalid predicted pLDDT in PDB B-factor field")
            xyz = [float(line[a:b]) for a, b in [(30, 38), (38, 46), (46, 54)]]
            if not all(math.isfinite(x) for x in xyz):
                raise ValueError("Non-finite atom coordinate")
            residues[residue] = (AA3.get(line[17:20].strip(), "X"), score)
            chains.add(chain)
    if len(chains) != 1 or not residues:
        raise ValueError(f"Expected one protein chain with CA atoms: {path}")
    sequence = "".join(x[0] for x in residues.values())
    scores = [x[1] for x in residues.values()]
    return {"sequence": sequence, "residues": len(sequence), "chain": next(iter(chains)).strip(),
            "mean_plddt": round(sum(scores) / len(scores), 2),
            "fraction_plddt_ge70": round(sum(x >= 70 for x in scores) / len(scores), 4)}


def extract_chain(source, selected_chain, destination):
    """Use author chain IDs; keep the first model and protein residues with CA."""
    try:
        from Bio.PDB import MMCIFParser, PDBParser, MMCIFIO, Select
        from Bio.PDB.Polypeptide import is_aa
    except ImportError as exc:
        raise RuntimeError("prepare needs Biopython; run it in nr-structures or structure-tools") from exc
    opener = gzip.open if str(source).endswith(".gz") else open
    is_cif = str(source).lower().endswith((".cif", ".mmcif", ".cif.gz", ".mmcif.gz"))
    parser = MMCIFParser(QUIET=True, auth_chains=True) if is_cif else PDBParser(QUIET=True)
    with opener(source, "rt", encoding="utf-8") as handle:
        structure = parser.get_structure("protein", handle)
    model = next(structure.get_models())
    protein_chains = [c for c in model if any(is_aa(r, standard=False) and "CA" in r for r in c)]
    if selected_chain:
        chosen = next((c for c in protein_chains if c.id == selected_chain), None)
        if chosen is None:
            raise ValueError(f"Author chain {selected_chain!r} absent; available: {[c.id for c in protein_chains]}")
    elif len(protein_chains) == 1:
        chosen = protein_chains[0]
    else:
        raise ValueError(f"Missing selected chain for a {len(protein_chains)}-chain structure")
    count = sum(is_aa(r, standard=False) and "CA" in r for r in chosen)

    class ProteinOnly(Select):
        def accept_model(self, item):
            return item is model

        def accept_chain(self, item):
            return item is chosen

        def accept_residue(self, item):
            return is_aa(item, standard=False) and "CA" in item

        def accept_atom(self, item):
            wrapper = item.get_parent()[item.get_name()]
            return item is getattr(wrapper, "selected_child", item)

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(str(temporary), select=ProteinOnly())
    temporary.replace(destination)
    return chosen.id, count


def relative(path, root):
    return os.path.relpath(Path(path).resolve(), Path(root).resolve())


def prepare(args):
    try:
        import Bio.PDB
    except ImportError as exc:
        raise RuntimeError("prepare needs Biopython; activate structure-tools or nr-structures") from exc
    source, output = Path(args.input).resolve(), Path(args.output).resolve()
    results = read_tsv(source / "results.tsv")
    if not results or not {"query_id", "status", "file"}.issubset(results[0]):
        raise ValueError("Expected results.tsv from nr_to_structures.py")
    sequence_file = Path(args.fasta) if args.fasta else source / "queries.unique.faa"
    sequences = read_fasta(sequence_file)
    data, annotations = read_annotations(args.annotations)
    output.mkdir(parents=True, exist_ok=True)
    previous = output / "workflow.json"
    config = {"version": VERSION, "retrieval_directory": str(source),
              "annotations_file": str(Path(args.annotations).resolve()),
              "annotations_sha256": file_hash(args.annotations),
              "results_sha256": file_hash(source / "results.tsv"),
              "query_sequences_sha256": file_hash(sequence_file),
              "predict_nonexact": bool(args.predict_nonexact)}
    if previous.exists():
        recorded = read_json(previous)
        stable = ("retrieval_directory", "query_sequences_sha256", "predict_nonexact")
        if any(recorded.get(key) != config.get(key) for key in stable):
            raise ValueError("This output belongs to different inputs/options; choose a new output directory")
        # Refreshed labels/retrieval results can safely reuse predictions: jobs
        # are keyed by the unchanged sequence, and every coordinate is checked.
    write_json(previous, config)
    write_json(output / "annotations_original.json", data)
    write_json(output / "retrieval_results_original.json", results)
    write_tsv(output / "protein_annotations.tsv", list(annotations.values()), ANNOTATION_COLUMNS)
    audit = {r["query_id"]: r for r in read_tsv(source / "input_audit.tsv")} if (source / "input_audit.tsv").exists() else {}
    rows, jobs, templates, seen, errors = [], {}, {}, set(), []
    for index, result in enumerate(results, 1):
        pid = result["query_id"]
        if pid in seen:
            raise ValueError(f"Duplicate result for {pid}")
        seen.add(pid)
        rep = result.get("representative_query") or audit.get(pid, {}).get("representative_query") or pid
        sequence = sequences.get(pid, sequences.get(rep))
        if not sequence:
            raise ValueError(f"No sequence for {pid}; supply the original FASTA with --fasta")
        row = {"protein_id": pid, **annotations.get(pid, {}),
               "query_length": len(sequence), "sequence_sha256": sha256(sequence.encode()),
               "retrieval_status": result["status"],
               "retrieval_notes": result.get("notes", ""),
               "lookup_reason_codes": result.get("lookup_reason_codes", ""),
               "template_id": "", "template_file": "",
               "source": result.get("source", ""), "structure_id": result.get("structure_id", ""),
               "uniprot_id": result.get("uniprot_id", ""), "chain": result.get("chain", ""),
               "structure_identity": result.get("structure_identity", ""),
               "structure_query_coverage": result.get("structure_query_coverage", ""),
               "structure_chain_coverage": result.get("structure_chain_coverage", ""),
               "exact_sequence_match": result.get("exact_sequence_match", ""),
               "mean_plddt": result.get("mean_plddt", ""), "resolution": result.get("resolution", ""),
               "template_source": result.get("source", ""), "template_structure_id": result.get("structure_id", ""),
               "template_uniprot_id": result.get("uniprot_id", ""),
               "template_mean_plddt": result.get("mean_plddt", ""),
               "original_structure_file": "", "template_error": "", "prediction_job": ""}
        if pid not in annotations:
            row["annotation_status"] = "ID absent from annotation HTML"
        valid_template = False
        if result["status"] in MATCHED and result.get("file"):
            coordinate = Path(result["file"])
            coordinate = coordinate if coordinate.is_absolute() else source / coordinate
            row["original_structure_file"] = relative(coordinate, output)
            try:
                digest = file_hash(coordinate)
                if result.get("file_sha256") and digest != result["file_sha256"]:
                    raise ValueError("Coordinate file differs from its recorded retrieval hash")
                key = (digest, result.get("chain", ""))
                unit = "T" + sha256((digest + "\0" + key[1]).encode())[:24]
                destination = output / "chains" / (unit + ".cif")
                if key not in templates:
                    actual_chain, count = extract_chain(coordinate, key[1], destination)
                    templates[key] = (unit, relative(destination, output), actual_chain, count)
                unit, filename, actual_chain, count = templates[key]
                row.update(template_id=unit, template_file=filename, chain=actual_chain, coordinate_residues=count)
                valid_template = True
            except Exception as exc:
                row["template_error"] = str(exc)
                errors.append({"protein_id": pid, "error": str(exc)})
        if not valid_template or (args.predict_nonexact and result["status"] != "matched_exact"):
            job_id = "E" + sha256(sequence.encode())[:24]
            row["prediction_job"] = job_id
            job = jobs.setdefault(job_id, {"model_id": job_id, "sequence": sequence, "length": len(sequence), "protein_ids": []})
            job["protein_ids"].append(pid)
        rows.append(row)
        if index % 500 == 0:
            print(f"Prepared {index}/{len(results)} proteins", flush=True)
    write_json(output / "proteins.json", rows)
    write_json(output / "prediction_jobs.json", list(jobs.values()))
    write_tsv(output / "prediction_jobs.tsv", [{k: v for k, v in j.items() if k != "sequence"} for j in jobs.values()],
              ["model_id", "length", "protein_ids"])
    atomic_text(output / "to_predict.faa", "".join(f">{j['model_id']}\n{j['sequence']}\n" for j in jobs.values()))
    write_tsv(output / "preparation_errors.tsv", errors, ["protein_id", "error"])
    summary = {"proteins": len(rows), "annotated_proteins": sum(r["protein_id"] in annotations for r in rows),
               "proteins_with_selected_chain": sum(bool(r["template_id"]) for r in rows),
               "unique_selected_chains": len(templates), "proteins_queued_for_prediction": sum(bool(r["prediction_job"]) for r in rows),
               "unique_prediction_sequences": len(jobs), "chain_preparation_errors": len(errors),
               "annotation_ids_not_in_results": len(set(annotations) - seen),
               "retrieval_status_counts": dict(Counter(r["status"] for r in results)),
               "prepared_chain_source_counts": dict(Counter(r["source"] for r in rows if r["template_id"]))}
    lengths = sorted(j["length"] for j in jobs.values())
    if lengths:
        summary["prediction_lengths_aa"] = {"minimum": lengths[0], "median": lengths[len(lengths) // 2],
                                            "p90": lengths[round(0.9 * (len(lengths) - 1))], "maximum": lengths[-1]}
    write_json(output / "preparation_summary.json", summary)
    write_report(output / "structure_report.html", active_rows(output), data,
                 "Prepared structures and prediction queue. Structural clusters have not been computed.")
    print(json.dumps(summary, indent=2))
    if errors:
        print("Some chain extractions failed; those sequences were queued for prediction. See preparation_errors.tsv.")


def valid_prediction(root, job):
    path = root / "predictions" / (job["model_id"] + ".pdb")
    metadata = path.with_suffix(".json")
    if not path.exists() or not metadata.exists():
        return None
    try:
        record = read_json(metadata)
        if record["sequence_sha256"] != sha256(job["sequence"].encode()) or record["file_sha256"] != file_hash(path):
            return None
        info = pdb_info(path)
        if info["sequence"] != job["sequence"]:
            return None
        return {**record, **{k: v for k, v in info.items() if k != "sequence"}}
    except (ValueError, KeyError, OSError):
        return None


def benchmark_selection(jobs, limit):
    ordered = sorted(jobs, key=lambda j: (j["length"], j["model_id"]))
    if not limit or len(ordered) <= limit:
        return ordered
    if limit == 1:
        return [ordered[len(ordered) // 2]]
    return [ordered[round(i * (len(ordered) - 1) / (limit - 1))] for i in range(limit)]


def predict(args):
    root = Path(args.output).resolve()
    jobs = read_json(root / "prediction_jobs.json")
    completed = {j["model_id"] for j in jobs if valid_prediction(root, j)}
    unsupported = [j for j in jobs if set(j["sequence"]) - STANDARD_RESIDUES]
    if unsupported:
        write_tsv(root / "unsupported_sequences.tsv", [
            {"model_id": j["model_id"], "protein_ids": j["protein_ids"],
             "unsupported_residues": "".join(sorted(set(j["sequence"]) - STANDARD_RESIDUES))}
            for j in unsupported], ["model_id", "protein_ids", "unsupported_residues"])
        print(f"Skipping {len(unsupported)} sequences with unsupported residues; see unsupported_sequences.tsv")
    invalid_ids = {j["model_id"] for j in unsupported}
    eligible = [j for j in jobs if j["model_id"] not in completed | invalid_ids and (not args.max_length or j["length"] <= args.max_length)]
    selected = benchmark_selection(eligible, args.limit)
    print(f"{len(completed)} valid models already complete; {len(selected)} selected from {len(eligible)} eligible pending sequences", flush=True)
    if not selected:
        return
    try:
        import torch
        import esm
    except ImportError as exc:
        raise RuntimeError("Run predict in the existing esmfold environment with fair-esm/OpenFold and PyTorch installed") from exc
    torch.set_num_threads(args.threads)
    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA requested but unavailable")
    print("Loading ESMFold v1 weights (the first run may download them)...", flush=True)
    model = esm.pretrained.esmfold_v1()
    model.eval()
    model.set_chunk_size(args.chunk_size)
    if args.device == "cpu":
        model.esm.float()
        model.cpu()
    else:
        model.cuda()
    output = root / "predictions"
    output.mkdir(exist_ok=True)
    run_config = {"model": "esmfold_v1", "device": args.device, "threads": args.threads,
                  "chunk_size": args.chunk_size, "num_recycles": args.recycles,
                  "torch_version": str(torch.__version__), "esm_version": str(getattr(esm, "__version__", "unknown"))}
    write_json(root / "prediction_run.json", {**run_config, "selected_jobs": [j["model_id"] for j in selected]})
    failures, successes = 0, []
    for index, job in enumerate(selected, 1):
        path = output / (job["model_id"] + ".pdb")
        start = time.monotonic()
        record = {**run_config, "model_id": job["model_id"], "length": job["length"], "protein_ids": job["protein_ids"]}
        temporary = path.with_name(path.name + ".tmp")
        try:
            with torch.no_grad():
                pdb = model.infer_pdb(job["sequence"], num_recycles=args.recycles)
            temporary.write_text(pdb, encoding="utf-8")
            info = pdb_info(temporary)
            if info["sequence"] != job["sequence"]:
                raise ValueError("Model coordinate sequence differs from the submitted query sequence")
            temporary.replace(path)
            record.update({k: v for k, v in info.items() if k != "sequence"})
            record.update(status="complete", seconds=round(time.monotonic() - start, 2),
                          sequence_sha256=sha256(job["sequence"].encode()), file_sha256=file_hash(path))
            write_json(path.with_suffix(".json"), record)
            successes.append(record)
            print(f"[{index}/{len(selected)}] {job['model_id']}: {job['length']} aa, mean pLDDT {record['mean_plddt']}, {record['seconds']} s", flush=True)
        except Exception as exc:
            failures += 1
            record.update(status="failed", seconds=round(time.monotonic() - start, 2), error=str(exc))
            temporary.unlink(missing_ok=True)
            print(f"[{index}/{len(selected)}] FAILED {job['model_id']}: {exc}", flush=True)
        finally:
            with (root / "prediction_attempts.jsonl").open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(record) + "\n")
            if args.device == "cuda":
                torch.cuda.empty_cache()
    print(f"Completed {len(successes)} new unique models; {failures} failures. Rerun to resume.", flush=True)
    if successes:
        seconds = sum(r["seconds"] for r in successes)
        print(f"Successful inference time this run: {seconds / 3600:.2f} hours. See prediction_attempts.jsonl for length-specific timings.")
    if failures:
        return 2


def active_rows(root):
    rows = read_json(root / "proteins.json")
    jobs = {j["model_id"]: j for j in read_json(root / "prediction_jobs.json")}
    predictions = {key: valid_prediction(root, job) for key, job in jobs.items()}
    for row in rows:
        row.update(model_id="", model_file="", model_kind="no_structure", structure_cluster="")
        if row.get("template_id"):
            row.update(model_id=row["template_id"], model_file=row["template_file"],
                       model_kind="retrieved_exact" if row["retrieval_status"] == "matched_exact" else "retrieved_homolog_or_partial")
        prediction = predictions.get(row.get("prediction_job"))
        if prediction:
            row.update(model_id=row["prediction_job"], model_file=f"predictions/{row['prediction_job']}.pdb",
                       model_kind="ESMFold_query_prediction", source="ESMFold", structure_id=row["prediction_job"],
                       chain=prediction["chain"], resolution="", uniprot_id="",
                       mean_plddt=prediction["mean_plddt"], fraction_plddt_ge70=prediction["fraction_plddt_ge70"],
                       coordinate_residues=prediction["residues"], structure_identity=100,
                       structure_query_coverage=100, structure_chain_coverage=100, exact_sequence_match=True)
        if row["source"] == "PDB":
            row["mean_plddt"] = ""  # Experimental B-factors are not pLDDT.
    return rows


def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return None


def model_name(value, units):
    name = Path(value).name
    if name in units:
        return name
    matches = [uid for uid in units if name.startswith(uid) and name[len(uid):len(uid)+1] in {".", "_"}]
    if len(matches) != 1:
        raise ValueError(f"Cannot map Foldseek name to one input model: {value}")
    return matches[0]


def cluster(args):
    root = Path(args.output).resolve()
    rows = active_rows(root)
    units = {}
    for row in rows:
        row["cluster_status"] = "no_structure"
        if not row["model_id"]:
            continue
        confidence = number(row.get("mean_plddt"))
        if args.min_plddt and row["source"] in {"ESMFold", "AlphaFold"} and (confidence is None or confidence < args.min_plddt):
            row["cluster_status"] = "excluded_low_or_unknown_plddt"
            continue
        row["cluster_status"] = "pending"
        units[row["model_id"]] = root / row["model_file"]
    if not units:
        write_tsv(root / "structure_clusters.tsv", rows)
        write_tsv(root / "model_clusters.tsv", [], ["model_id", "structure_cluster", "representative_model", "file"])
        write_tsv(root / "cluster_summary.tsv", [], ["structure_cluster", "representative_model", "proteins", "unique_models"])
        write_json(root / "clustering_summary.json", {
            "proteins": len(rows), "proteins_with_coordinates": sum(bool(r["model_id"]) for r in rows),
            "unique_clustered_models": 0, "structure_clusters": 0, "proteins_clustered": 0,
            "tm_score_threshold_query_normalized": args.tm_score, "bidirectional_coverage": args.coverage,
            "min_plddt": args.min_plddt, "note": "No eligible coordinate models; Foldseek was not run."})
        write_report(root / "structure_report.html", rows, read_json(root / "annotations_original.json"),
                     "No eligible coordinate models. All input records and annotations are retained; inspect retrieval/prediction status.")
        print("No eligible coordinate models; wrote the complete unclustered protein inventory.")
        return
    executable = shutil.which(args.foldseek)
    if not executable:
        raise RuntimeError("Foldseek is not on PATH; activate structure-tools or pass --foldseek /path/to/foldseek")
    # Each invocation uses a fresh directory, so new predictions and changed thresholds
    # cannot accidentally reuse a previous Foldseek temporary database.
    runs = root / "foldseek_runs"
    runs.mkdir(exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=time.strftime("%Y%m%d_%H%M%S_"), dir=runs))
    inputs = run / "inputs"
    inputs.mkdir(parents=True)
    for uid, path in units.items():
        if not path.is_file():
            raise ValueError(f"Prepared model missing: {path}; rerun prepare")
        link = inputs / (uid + path.suffix)
        try:
            link.symlink_to(path.resolve())
        except OSError:
            shutil.copyfile(path, link)
    command = [executable, "easy-cluster", str(inputs), str(run / "clusters"), str(run / "tmp"),
               "--alignment-type", "1", "--tmscore-threshold", str(args.tm_score),
               "--tmscore-threshold-mode", "1", "-c", str(args.coverage), "--cov-mode", "0",
               "--min-seq-id", "0", "--cluster-mode", "2", "--single-step-clustering", "1",
               "--threads", str(args.threads)]
    version = subprocess.run([executable, "version"], capture_output=True, text=True, check=False)
    write_json(run / "command.json", {"command": command, "foldseek_version": version.stdout.strip(),
                                      "min_plddt": args.min_plddt, "unique_models": len(units)})
    print(f"Clustering {len(units)} unique coordinate models with Foldseek; log: {run / 'foldseek.log'}", flush=True)
    with (run / "foldseek.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    memberships = next((p for p in (run / "clusters_cluster.tsv", run / "clusters_clu.tsv") if p.exists()), None)
    if memberships is None:
        raise RuntimeError(f"Foldseek did not write a cluster membership table in {run}; see foldseek.log")
    representative = {}
    with memberships.open() as handle:
        for line in handle:
            rep_name, member_name = line.rstrip("\n").split("\t")[:2]
            rep, member = model_name(rep_name, units), model_name(member_name, units)
            if member in representative and representative[member] != rep:
                raise ValueError(f"Model assigned to multiple clusters: {member}")
            representative[member] = rep
    missing = set(units) - set(representative)
    if missing:
        # Do not silently call omitted/unreadable structures biological singletons.
        raise ValueError(f"Foldseek omitted {len(missing)} models; inspect {run / 'foldseek.log'}. Examples: {sorted(missing)[:5]}")
    cluster_ids = {rep: f"SC{i:06d}" for i, rep in enumerate(sorted(set(representative.values())), 1)}
    for row in rows:
        if row["cluster_status"] == "pending":
            rep = representative[row["model_id"]]
            row.update(structure_cluster=cluster_ids[rep], representative_model=rep, cluster_status="clustered")
    write_tsv(root / "structure_clusters.tsv", rows)
    write_tsv(root / "model_clusters.tsv", [{"model_id": uid, "structure_cluster": cluster_ids[representative[uid]],
                                            "representative_model": representative[uid], "file": relative(path, root)}
                                           for uid, path in sorted(units.items())])
    summaries = []
    for rep, cid in cluster_ids.items():
        members = [r for r in rows if r["structure_cluster"] == cid]
        summaries.append({"structure_cluster": cid, "representative_model": rep, "proteins": len(members),
                          "unique_models": len({r["model_id"] for r in members}),
                          "sequence_families": sorted({r.get("sequence_cluster", "") for r in members} - {""}),
                          "family_products": sorted({r.get("family_predicted_product", "") for r in members} - {""})})
    write_tsv(root / "cluster_summary.tsv", summaries)
    write_json(root / "clustering_summary.json", {
        "proteins": len(rows), "proteins_with_coordinates": sum(bool(r["model_id"]) for r in rows),
        "unique_clustered_models": len(units), "structure_clusters": len(cluster_ids),
        "proteins_clustered": sum(r["cluster_status"] == "clustered" for r in rows),
        "tm_score_threshold_query_normalized": args.tm_score, "bidirectional_coverage": args.coverage,
        "min_plddt": args.min_plddt, "run_directory": str(run)})
    write_report(root / "structure_report.html", rows, read_json(root / "annotations_original.json"),
                 f"Foldseek TM-align clustering: query-normalized TM-score > {args.tm_score}, coverage ≥ {args.coverage:.0%} on both structures. "
                 "Clusters compare coordinate models; multiple proteins can share one retrieved template.")
    print(f"Wrote {root / 'structure_clusters.tsv'} and structure_report.html; {len(cluster_ids)} structural clusters")


def write_report(path, rows, annotation_data, note):
    payload = json.dumps({"rows": rows, "annotations": annotation_data, "note": note}, ensure_ascii=False)
    payload = payload.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")
    template = Path(__file__).with_name("report_template.html").read_text(encoding="utf-8")
    atomic_text(path, template.replace("__REPORT_JSON__", payload))


def export_annotations(args):
    data, annotations = read_annotations(args.annotations)
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    rows = list(annotations.values())
    selected = {}
    if args.tree:
        listing = Path(args.tree).read_text(encoding="utf-8")
        for name in re.findall(r"(?m)^│\s+[├└]──\s+([^\n]*?\d{6}_[^\n]*?\.cif)\s*$", listing):
            name = re.sub(r"[*`\\]", "", name).strip()
            selected[name.split("_", 1)[1][:-4]] = "structures/" + name
    for row in rows:
        pid = row["protein_id"]
        row.update(model_file=selected.get(pid, ""),
                   model_kind="structure_file_listed" if pid in selected else "no_listed_structure",
                   structure_cluster="", source="", structure_id="", mean_plddt="")
    write_tsv(output / "protein_annotations.tsv", rows)
    write_json(output / "annotations_original.json", data)
    write_report(output / "sequence_structure_annotations.html", rows, data,
                 "Annotations from the supplied sequence report. Structure-file availability comes only from the directory listing; "
                 "exact/homolog status, confidence and coordinates have not been checked here. Run prepare and cluster on the server to update them.")
    print(f"Exported {len(rows)} protein annotations; {sum(bool(r['model_file']) for r in rows)} have listed structure files")


def positive_int(value):
    value = int(value)
    if value < 1:
        raise argparse.ArgumentTypeError("must be positive")
    return value


def fraction(value):
    value = float(value)
    if not 0 < value <= 1:
        raise argparse.ArgumentTypeError("must be >0 and <=1")
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=VERSION)
    sub = parser.add_subparsers(dest="stage", required=True)
    p = sub.add_parser("prepare", help="Join annotations, extract selected chains and queue distinct missing sequences")
    p.add_argument("-i", "--input", required=True, help="nr_to_structures.py output directory")
    p.add_argument("-a", "--annotations", required=True, help="Original sequence-annotation HTML or extracted annotation JSON")
    p.add_argument("-o", "--output", required=True, help="New analysis directory")
    p.add_argument("--fasta", help="Original FASTA, if queries.unique.faa is unavailable")
    p.add_argument("--predict-nonexact", action="store_true", help="Also predict queries represented by homolog/partial structures")
    p.set_defaults(func=prepare)
    p = sub.add_parser("predict", help="Run/resume ESMFold v1 on the prepared prediction queue")
    p.add_argument("-o", "--output", required=True, help="Prepared analysis directory")
    p.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    p.add_argument("-t", "--threads", type=positive_int, default=8)
    p.add_argument("--chunk-size", type=positive_int, default=128)
    p.add_argument("--recycles", type=positive_int, default=4)
    p.add_argument("--limit", type=positive_int, help="Benchmark this many pending sequences spread across the length range")
    p.add_argument("--max-length", type=positive_int, help="Only schedule sequences at or below this length (others remain pending)")
    p.set_defaults(func=predict)
    p = sub.add_parser("cluster", help="Cluster prepared/retrieved and successfully predicted single-chain structures")
    p.add_argument("-o", "--output", required=True)
    p.add_argument("-t", "--threads", type=positive_int, default=8)
    p.add_argument("--foldseek", default="foldseek", help="Foldseek executable name or absolute path")
    p.add_argument("--tm-score", type=fraction, default=0.5)
    p.add_argument("--coverage", type=fraction, default=0.8)
    p.add_argument("--min-plddt", type=float, default=0, help="Optional mean pLDDT filter for predicted structures only, e.g. 70")
    p.set_defaults(func=cluster)
    p = sub.add_parser("annotations", help="Export annotations and an HTML browser without coordinate files")
    p.add_argument("-a", "--annotations", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--tree", help="Optional saved tree listing for a preliminary file-availability preview")
    p.set_defaults(func=export_annotations)
    args = parser.parse_args(argv)
    if not math.isfinite(getattr(args, "min_plddt", 0)) or not 0 <= getattr(args, "min_plddt", 0) <= 100:
        parser.error("--min-plddt must be between 0 and 100")
    try:
        return args.func(args) or 0
    except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
