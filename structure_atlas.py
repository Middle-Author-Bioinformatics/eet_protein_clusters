#!/usr/bin/env python3
"""Build an offline, interactive structural atlas from structure_followup outputs.

Example: python structure_atlas.py -i structure_analysis -t 40
Needs Foldseek, Biopython, numpy, scipy and umap-learn. No external web service.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import inspect
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import structure_followup as workflow

VERSION = "1.1.0"
SEARCH_FIELDS = "query,target,qtmscore,ttmscore,qcov,tcov,evalue,bits"


def finite_number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def load_models(root):
    """Keep all original proteins; use one map point for each eligible model."""
    rows = workflow.read_tsv(root / "structure_clusters.tsv")
    if not rows:
        raise ValueError("No proteins in structure_clusters.tsv")
    if (root / "proteins.json").exists():
        current = {r["protein_id"]: r.get("model_id", "") for r in workflow.active_rows(root)}
        if current != {r["protein_id"]: r.get("model_id", "") for r in rows}:
            raise ValueError("Prediction/model assignments changed. Rerun structure_followup.py cluster before building the atlas.")
    grouped = defaultdict(list)
    seen = set()
    for row in rows:
        if row["protein_id"] in seen:
            raise ValueError(f"Duplicate protein ID: {row['protein_id']}")
        seen.add(row["protein_id"])
        if row.get("model_id") and row.get("cluster_status") == "clustered":
            grouped[row["model_id"]].append(row)
    models = []
    for uid, members in sorted(grouped.items()):
        clusters = {r.get("structure_cluster") for r in members}
        filenames = {r["model_file"] for r in members}
        if len(clusters) != 1 or len(filenames) != 1:
            raise ValueError(f"Inconsistent model assignment: {uid}")
        filename = next(iter(filenames))
        path = (root / filename).resolve()
        if root.resolve() not in path.parents or not path.is_file():
            raise ValueError(f"Model path missing or outside the analysis directory: {filename}")
        sources = {r.get("source", "") for r in members}
        families = sorted({r.get("sequence_cluster", "") for r in members} - {""})
        products = sorted({r.get("family_predicted_product") or r.get("top_nr_product", "") for r in members} - {""})
        confidence = [finite_number(r.get("mean_plddt")) for r in members if r.get("source") in {"AlphaFold", "ESMFold"}]
        confidence = [x for x in confidence if x is not None]
        models.append({"id": uid, "file": filename, "sha256": workflow.file_hash(path),
                       "structure_cluster": next(iter(clusters)), "source": "/".join(sorted(sources)),
                       "sequence_family": families[0] if len(families) == 1 else "Multiple families",
                       "sequence_families": families, "label": products[0] if products else uid,
                       "mean_plddt": confidence[0] if confidence else None,
                       "protein_ids": [r["protein_id"] for r in members], "protein_count": len(members)})
    return rows, models


def find_model(name, identifiers):
    # Input IDs are stable T/E hashes. Strip only Foldseek's file/chain suffix.
    if name in identifiers:
        return name
    base = Path(name).name
    for separator in (".", "_"):
        stem = base.split(separator, 1)[0]
        if stem in identifiers:
            return stem
    return workflow.model_name(name, identifiers)


def search_models(root, models, args):
    executable = shutil.which(args.foldseek)
    if not executable:
        raise ValueError("Foldseek not found; activate structure-tools or pass --foldseek /path/to/foldseek")
    version = subprocess.run([executable, "version"], capture_output=True, text=True, check=True).stdout.strip()
    parameters = {"version": VERSION, "foldseek_version": version,
                  "max_candidates": len(models) if args.exhaustive else min(args.max_candidates, len(models)), "exhaustive": args.exhaustive,
                  "search_fields": SEARCH_FIELDS,
                  "models": [(m["id"], m["sha256"]) for m in models]}
    signature = hashlib.sha256(json.dumps(parameters, sort_keys=True).encode()).hexdigest()[:24]
    run = root / "atlas_cache" / signature
    output = run / "hits.tsv"
    if (run / "complete.json").exists() and output.exists():
        record = workflow.read_json(run / "complete.json")
        if record.get("output_sha256") == workflow.file_hash(output):
            print(f"Reusing verified structural search: {run}", flush=True)
            command_file = run / "command.json"
            recorded = workflow.read_json(command_file) if command_file.exists() else parameters
            return output, {**recorded, "cache_directory": str(run), "reused_search": True}
    inputs = run / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    for model in models:
        path = (root / model["file"]).resolve()
        link = inputs / (model["id"] + path.suffix)
        if link.is_symlink() and link.resolve() != path:
            link.unlink()
        if not link.exists():
            try:
                link.symlink_to(path)
            except OSError:
                shutil.copyfile(path, link)
    command = [executable, "easy-search", str(inputs), str(inputs), str(output), str(run / "tmp"),
               "--alignment-type", "1", "--format-output", SEARCH_FIELDS,
               "--max-seqs", str(parameters["max_candidates"]), "-s", "9.5", "-e", "1000000",
               "--threads", str(args.threads)]
    if args.exhaustive:
        command.extend(["--exhaustive-search", "1"])
    workflow.write_json(run / "command.json", {**parameters, "command": command})
    print(f"Searching {len(models)} models against one another; progress log: {run / 'foldseek.log'}", flush=True)
    with (run / "foldseek.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not output.exists():
        raise ValueError("Foldseek did not write a similarity table")
    workflow.write_json(run / "complete.json", {"output_sha256": workflow.file_hash(output)})
    return output, {**parameters, "command": command, "cache_directory": str(run), "reused_search": False}


def parse_neighbors(path, identifiers, min_tm, coverage, max_neighbors):
    pairs = {}
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            values = line.rstrip("\n").split("\t")
            if len(values) != 8:
                raise ValueError(f"Unexpected Foldseek columns at line {number}")
            query, target = find_model(values[0], identifiers), find_model(values[1], identifiers)
            if query == target:
                continue
            qtm, ttm, qcov, tcov = map(float, values[2:6])
            if not all(math.isfinite(v) and 0 <= v <= 1.001 for v in [qtm, ttm, qcov, tcov]):
                raise ValueError(f"Invalid score/coverage at Foldseek line {number}")
            score = min(qtm, ttm)
            if score < min_tm or min(qcov, tcov) < coverage:
                continue
            left, right = sorted([query, target])
            edge = {"left": left, "right": right, "score": round(score, 6),
                    "left_coverage": qcov if left == query else tcov,
                    "right_coverage": tcov if right == target else qcov,
                    "left_tm": qtm if left == query else ttm,
                    "right_tm": ttm if right == target else qtm}
            if (left, right) not in pairs or pairs[left, right]["score"] < score:
                pairs[left, right] = edge
    ranked = defaultdict(list)
    for pair, edge in pairs.items():
        ranked[edge["left"]].append((edge["score"], pair))
        ranked[edge["right"]].append((edge["score"], pair))
    retained = set()
    for hits in ranked.values():
        retained.update(pair for score, pair in sorted(hits, reverse=True)[:max_neighbors])
    # Symmetrized union: an edge is kept if either endpoint selected it.
    return [pairs[pair] for pair in sorted(retained)]


def layout_models(models, edges, neighbors=15, seed=42):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    import umap
    if not models:
        return {"components": 0, "UMAP_components": 0, "unlinked_models": 0,
                "seed": seed, "umap_version": umap.__version__, "method": "No eligible coordinate models"}
    ids = {m["id"]: i for i, m in enumerate(models)}
    n = len(models)
    ii, jj, scores = [], [], []
    for edge in edges:
        i, j = ids[edge["left"]], ids[edge["right"]]
        ii.extend([i, j]); jj.extend([j, i]); scores.extend([edge["score"]] * 2)
    graph = coo_matrix((np.ones(len(ii)), (ii, jj)), shape=(n, n)).tocsr()
    count, labels = connected_components(graph, directed=False)
    groups = [np.flatnonzero(labels == label).tolist() for label in range(count)]
    groups.sort(key=lambda group: (-len(group), models[group[0]]["id"]))
    by_component = defaultdict(list)
    for edge in edges:
        by_component[int(labels[ids[edge["left"]]])].append(edge)
    placements = []
    for component, members in enumerate(groups):
        size = len(members)
        if size >= 4:
            lookup = {models[i]["id"]: j for j, i in enumerate(members)}
            # Unobserved comparisons are absent: distance 1 is disconnected by UMAP.
            distance = np.ones((size, size), dtype=np.float32)
            np.fill_diagonal(distance, 0)
            for edge in by_component[int(labels[members[0]])]:
                a, b = lookup[edge["left"]], lookup[edge["right"]]
                distance[a, b] = distance[b, a] = max(0, 1 - edge["score"])
            settings = dict(metric="precomputed", n_components=2, n_neighbors=min(neighbors, size-1),
                            init="random", random_state=seed, n_jobs=1, min_dist=0.15,
                            n_epochs=350, disconnection_distance=1.0)
            if "compatibility_layout" in inspect.signature(umap.UMAP).parameters:
                settings["compatibility_layout"] = True
            xy = umap.UMAP(**settings).fit_transform(distance)
            if not np.isfinite(xy).all():
                raise ValueError("UMAP produced unplaced points. Lower --neighbors or inspect the structural graph.")
            method = "UMAP"
        elif size > 1:
            angles = np.arange(size) * (2 * np.pi / size)
            xy = np.column_stack([np.cos(angles), np.sin(angles)])
            method = "small_component_layout"
        else:
            xy = np.zeros((1, 2))
            method = "unlinked_model"
        xy -= xy.mean(axis=0)
        span = np.max(np.ptp(xy, axis=0))
        if span > 0:
            xy *= max(2.0, math.sqrt(size) * 1.8) / span
        low, high = xy.min(axis=0), xy.max(axis=0)
        width, height = high - low + 5
        placements.append((members, xy - low + 2.5, float(width), float(height), method))
        for i in members:
            models[i].update(component=component + 1, layout_method=method, isolated=size == 1)
    # Pack disconnected islands. Their relative placement carries no similarity claim.
    total_area = sum(width * height for _, _, width, height, _ in placements)
    row_width = max(math.sqrt(total_area) * 1.5, max(p[2] for p in placements))
    x, y, row_height = 0., 0., 0.
    for members, xy, width, height, method in placements:
        if x and x + width > row_width:
            x = 0.; y += row_height; row_height = 0.
        for index, point in zip(members, xy):
            models[index].update(x=round(float(point[0] + x), 6), y=round(float(point[1] + y), 6))
        x += width
        row_height = max(row_height, height)
    return {"components": count, "UMAP_components": sum(p[-1] == "UMAP" for p in placements),
            "unlinked_models": sum(m["isolated"] for m in models), "seed": seed,
            "umap_version": umap.__version__, "neighbors": neighbors, "min_dist": 0.15, "n_epochs": 350,
            "method": "UMAP within connected groups of at least four models; direct layouts for smaller groups; packed disconnected islands"}


def read_backbone(path):
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.PDB.Polypeptide import is_aa
    is_cif = str(path).lower().endswith((".cif", ".mmcif"))
    parser = MMCIFParser(QUIET=True, auth_chains=True) if is_cif else PDBParser(QUIET=True)
    structure = parser.get_structure("model", str(path))
    first = next(structure.get_models())
    chains = [c for c in first if any(is_aa(r, standard=False) and "CA" in r for r in c)]
    if len(chains) != 1:
        raise ValueError(f"Expected one prepared protein chain, found {len(chains)}: {path}")
    xyz, confidence, names, residue_ids, sequence = [], [], [], [], []
    for residue in chains[0]:
        if not is_aa(residue, standard=False) or "CA" not in residue:
            continue
        atom = residue["CA"]
        point = [round(float(v), 3) for v in atom.coord]
        if not all(math.isfinite(v) for v in point):
            raise ValueError(f"Non-finite coordinate in {path}")
        xyz.extend(point)
        confidence.append(round(float(atom.bfactor), 1))
        names.append(residue.resname)
        residue_ids.append(str(residue.id[1]) + residue.id[2].strip())
        sequence.append(workflow.AA3.get(residue.resname, 'X'))
    if not xyz:
        raise ValueError(f"No protein CA atoms in {path}")
    return {"xyz": xyz, "bfactor": confidence, "residue_names": names, "chain": chains[0].id,
            "residue_ids": residue_ids, "sequence": ''.join(sequence)}


def atlas_template():
    root = Path(__file__).parent
    return (root / 'atlas_template.html').read_text(encoding='utf-8').replace('__FEATURE_SCRIPT__', (root / 'atlas_features.js').read_text(encoding='utf-8'))


def render_payload(data):
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    text = text.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")
    return atlas_template().replace("__ATLAS_JSON__", text)


def refresh_data(root, sequence_results=None, fasta=None, domains=None):
    """Reuse measured map positions/scores; only refresh presentation/features."""
    from consolidated_report import payload
    from protein_features import attach_features
    root = Path(root).resolve()
    path = root / 'structure_atlas.html'
    if not path.is_file():
        raise ValueError(f'Build the atlas first with structure_atlas.py -i {root}')
    data = payload(path.read_text(encoding='utf-8'), 'atlas-data')
    if data is None:
        raise ValueError(f'No atlas data in {path}')
    rows, models = load_models(root)
    assignments = lambda items: {r['protein_id']: (r.get('model_id', ''), r.get('structure_cluster', '')) for r in items}
    if assignments(rows) != assignments(data['proteins']):
        raise ValueError('Protein/model/cluster assignments changed; rebuild the atlas before refreshing it.')
    saved = {m['id']: m for m in data['models']}
    if set(saved) != {m['id'] for m in models}:
        raise ValueError('Eligible coordinate models changed; rebuild the atlas.')
    for model in models:
        old = saved[model['id']]
        if old['sha256'] != model['sha256']:
            raise ValueError(f'Coordinate file changed since the structural search: {model["file"]}')
        old['backbone'] = read_backbone(root / model['file'])
    data['proteins'] = rows
    data['metadata']['viewer_version'] = VERSION
    return attach_features(data, root, sequence_results, fasta, domains)


def build(args):
    root = Path(args.input).resolve()
    rows, models = load_models(root)
    if len(models) > args.max_models:
        raise ValueError(f"{len(models)} models exceeds --max-models {args.max_models}; raise it explicitly for larger runs")
    if models:
        hits, provenance = search_models(root, models, args)
        edges = parse_neighbors(hits, {m["id"] for m in models}, args.min_tm, args.coverage, args.max_neighbors)
    else:
        provenance = {"performed": False, "exhaustive": False, "reason": "No eligible coordinate models"}
        edges = []
    print(f"Retained {len(edges)} measured structural neighbor pairs. Computing layout...", flush=True)
    layout = layout_models(models, edges, args.neighbors, args.seed)
    for index, model in enumerate(models, 1):
        model["backbone"] = read_backbone(root / model["file"])
        if index % 500 == 0:
            print(f"Embedded backbones {index}/{len(models)}", flush=True)
    annotation_file = root / "annotations_original.json"
    annotations = workflow.read_json(annotation_file) if annotation_file.exists() else {"nodes": [], "clusters": []}
    cluster_file = root / "clustering_summary.json"
    cluster_summary = workflow.read_json(cluster_file) if cluster_file.exists() else {}
    run = {"version": VERSION, "title": args.title, "demo": args.demo,
           "proteins": len(rows), "models": len(models), "retained_neighbor_pairs": len(edges),
           "map_min_both_normalized_tm": args.min_tm, "map_bidirectional_coverage": args.coverage,
           "max_neighbors_union": args.max_neighbors, "cluster_settings": cluster_summary,
           "search": provenance, "layout": layout}
    payload = {"metadata": run, "proteins": rows, "models": models, "edges": edges,
               "families": annotations.get("clusters", [])}
    from protein_features import attach_features
    attach_features(payload, root, getattr(args, 'sequence_results', None), getattr(args, 'fasta', None), getattr(args, 'domains', None))
    destination = root / "structure_atlas.html"
    workflow.atomic_text(destination, render_payload(payload))
    workflow.write_json(root / "atlas_run.json", run)
    workflow.write_tsv(root / "structure_neighbors.tsv", edges,
                       ["left", "right", "score", "left_tm", "right_tm", "left_coverage", "right_coverage"])
    workflow.write_tsv(root / "atlas_models.tsv", [{k: v for k, v in m.items() if k != "backbone"} for m in models],
                       [k for k in models[0] if k != "backbone"] if models else ["id", "file", "structure_cluster", "protein_ids", "x", "y"])
    print(f"Created {destination} ({destination.stat().st_size / 1024**2:.1f} MiB). Open it directly in your browser.")
    print(f"{layout['components']} structural islands; {layout['unlinked_models']} models with no retained neighbor.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", required=True, help="Analysis directory after structure_followup.py cluster")
    parser.add_argument("-t", "--threads", type=workflow.positive_int, default=8)
    parser.add_argument("--foldseek", default="foldseek")
    parser.add_argument("--min-tm", type=workflow.fraction, default=0.5, help="Map edge cutoff on min(query TM,target TM); cluster labels are unchanged")
    parser.add_argument("--coverage", type=workflow.fraction, default=0.8, help="Map edge coverage of both coordinate chains")
    parser.add_argument("--max-candidates", type=workflow.positive_int, default=200)
    parser.add_argument("--max-neighbors", type=workflow.positive_int, default=25)
    parser.add_argument("--neighbors", type=workflow.positive_int, default=15, help="UMAP neighborhood size")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-models", type=workflow.positive_int, default=6000, help="Explicit size guard for dense component distance matrices")
    parser.add_argument("--exhaustive", action="store_true", help="Skip Foldseek prefilter; much slower on thousands of models")
    parser.add_argument("--title", default="Protein structure atlas")
    parser.add_argument("--demo", action="store_true", help="Visibly mark a demonstration built from public test structures")
    parser.add_argument("--refresh", action="store_true", help="Refresh an existing atlas viewer/features without Foldseek or UMAP")
    parser.add_argument("--sequence-results", type=Path, help="Existing sequence-results folder for saved domain positions; inferred from preparation by default")
    parser.add_argument("--fasta", type=Path, help="Original query FASTA if the stored retrieval FASTA is unavailable")
    parser.add_argument("--domains", type=Path, help="Domain hit/architecture table or results folder, if outside sequence results")
    args = parser.parse_args(argv)
    if args.neighbors < 2:
        parser.error("--neighbors must be at least 2")
    try:
        if args.refresh:
            data = refresh_data(args.input, args.sequence_results, args.fasta, args.domains)
            workflow.atomic_text(Path(args.input) / 'structure_atlas.html', render_payload(data))
            workflow.write_json(Path(args.input) / 'atlas_run.json', data['metadata'])
            print(f'Refreshed {Path(args.input) / "structure_atlas.html"}; structural scores and positions unchanged.')
        else:
            build(args)
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError, ImportError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
