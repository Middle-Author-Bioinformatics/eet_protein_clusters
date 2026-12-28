"""Offline functional tests. Run: python -m pytest -q test_nr_to_structures.py"""
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
import nr_to_structures as m


def settings(**overrides):
    values = dict(min_identity=95, min_query_cover=95, min_target_cover=95,
                  min_plddt=0, evalue=1e-5, max_hits=100, prefer="pdb", format="pdb",
                  max_uniprot_per_hit=100, max_structures_per_hit=50, max_download_mb=250)
    values.update(overrides)
    return SimpleNamespace(**values)


def hit(qid="q", subject="P12345", rank=1):
    return m.Hit(qid, subject, subject, 100, 100, 100, 100, 100, 1e-20, 200, rank)


def candidate(name="model", source="AlphaFold"):
    return dict(source=source, structure_id=name, uniprot_id="P12345", chain="A",
                mean_plddt=90, url="https://example.test/" + name, resolution="", method="predicted")


def make_pdb(path, sequence):
    from Bio.SeqUtils import seq3
    lines = []
    for i, aa in enumerate(sequence, 1):
        res = seq3(aa).upper()
        lines.append("ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f  1.00 90.00           C  " %
                     (i, res, i, i * 1.1, 0.0, 0.0))
    path.write_text("\n".join(lines) + "\nTER\nEND\n")
    return path


@pytest.mark.parametrize("text,expected", [
    ("gi|42|ref|WP_006279458.1|", ("RefSeq_Protein", "WP_006279458.1")),
    ("AAK34500.1", ("EMBL-GenBank-DDBJ_CDS", "AAK34500.1")),
    ("sp|P0C0B6|DNAJ_STRP1", ("UniProtKB", "P0C0B6")),
    ("tr|A0A009IHW8|name", ("UniProtKB", "A0A009IHW8")),
    ("pdb|1BAB|A", ("PDB", "1BAB:A")),
    ("1BAB_A", ("PDB", "1BAB:A")),
    ("pdb|pdb_00001BAB|AB", ("PDB", "PDB_00001BAB:AB")),
    ("gi|123456|", ("GI_number", "123456")),
])
def test_identifiers(text, expected):
    assert expected in m.identifiers(text)


def test_aliases_and_versions():
    h = hit(subject="AAK34500.1")
    h.aliases = "AAK34500.1;sp|P0C0B6|name\x01ref|WP_006279458.1|"
    pairs = m.mapping_pairs(h)
    assert ("EMBL-GenBank-DDBJ_CDS", "AAK34500") in pairs
    assert ("RefSeq_Protein", "WP_006279458") in pairs
    assert ("UniProtKB", "P0C0B6") in pairs


def test_full_exact_and_fragment():
    query = "ACDEFGHIKLMNPQRSTVWY" * 5
    assert m.alignment_metrics(query, query)["exact_sequence_match"]
    result = m.alignment_metrics(query, query[:40])
    assert result["identity"] == 100
    assert result["query_coverage"] == 40
    assert result["chain_coverage"] == 100
    assert not result["exact_sequence_match"]


def test_real_homolog_and_insertions():
    query = "ACDEFGHIKLMNPQRSTVWY" * 10
    mutated = query[:80] + "D" + query[81:]
    result = m.alignment_metrics(query, mutated)
    assert 95 < result["identity"] < 100
    assert result["query_coverage"] == 100
    assert not result["exact_sequence_match"]
    missing = query[:90] + query[94:]
    result = m.alignment_metrics(query, missing)
    assert result["query_coverage"] == 98


def test_unknown_residues_not_exact():
    result = m.alignment_metrics("ACDEFGHIKX", "ACDEFGHIKX")
    assert not result["exact_sequence_match"]


def test_fasta_validation_and_deduplication(tmp_path):
    path = tmp_path / "input.faa"
    path.write_text(">id/unsafe first\nACDEFG*\n>duplicate\nACDEFG\n")
    queries, representatives = m.read_queries(path)
    assert queries[0].sequence == "ACDEFG"
    assert "terminal" in queries[0].note
    assert representatives["duplicate"] == "id/unsafe"
    assert "/" not in m.query_filename(queries[0], "cif")
    path.write_text(">same\nACDE\n>same\nFGHI\n")
    with pytest.raises(ValueError, match="Duplicate"):
        m.read_queries(path)


def test_nr_bidirectional_coverage_and_ranking(tmp_path):
    query = m.Query("q", "ACDEFGHIKLMNPQRSTVWY" * 5, "q", 1)
    path = tmp_path / "hits.tsv"
    path.write_text(
        "q\tfragment\tP12345\t100\t30\t100\t30\t1\t30\t1\t30\t1e-10\t900\n"
        "q\tsecond\tP22222\t96\t100\t100\t100\t1\t100\t1\t100\t1e-20\t200\n"
        "q\tfirst\tP33333\t99\t100\t100\t100\t1\t100\t1\t100\t1e-30\t300\n")
    results = m.parse_hits(path, [query], {"q": "q"}, settings())
    assert [h.subject for h in results["q"]] == ["first", "second"]
    assert [h.rank for h in results["q"]] == [1, 2]


def make_resolver(tmp_path, **overrides):
    api = m.API(m.Cache(tmp_path / "cache.sqlite3"), rate=1000)
    return m.Resolver(settings(**overrides), api, tmp_path)


def test_reject_partial_coordinate_chain(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path)
    query = m.Query("q", "ACDEFGHIKLMNPQRSTVWY" * 5, "q", 1)
    pdb = make_pdb(tmp_path / "fragment.pdb", query.sequence[:40])
    monkeypatch.setattr(resolver, "fetch", lambda _: (pdb, m.read_chains(pdb, "pdb")))
    assert resolver.examine(query, hit(), candidate()) is None
    with resolver.audit_path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[-1]["status"] == "chain_below_threshold"


def test_actual_chain_not_nr_identity_controls_acceptance(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path)
    query = m.Query("q", "ACDEFGHIKLMNPQRSTVWY" * 5, "q", 1)
    target = "Y" * 30 + query.sequence[30:]
    pdb = make_pdb(tmp_path / "wrong.pdb", target)
    monkeypatch.setattr(resolver, "fetch", lambda _: (pdb, {"A": target}))
    assert resolver.examine(query, hit(), candidate()) is None


def test_source_limit_still_allows_alphafold_fallback(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path, max_structures_per_hit=1)
    query = m.Query("q", "ACDEFGHIKLMNPQRSTVWY" * 5, "q", 1)
    monkeypatch.setattr(resolver, "mappings", lambda _: ([], ["P12345"], []))
    monkeypatch.setattr(resolver, "candidates", lambda _, source:
                        [candidate("pdb1", "PDB"), candidate("pdb2", "PDB")] if source == "pdb" else [candidate("af1")])
    seen = []
    def examine(q, h, c):
        seen.append(c["structure_id"])
        return {"status": "matched_exact"} if c["source"] == "AlphaFold" else None
    monkeypatch.setattr(resolver, "examine", examine)
    result, errors = resolver.resolve(query, hit(), set())
    assert result["status"] == "matched_exact"
    assert seen == ["pdb1", "af1"]
    assert any("limit" in error for error in errors)


def test_failed_download_falls_through(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path)
    query = m.Query("q", "ACDEFGHIKLMNPQRSTVWY" * 5, "q", 1)
    monkeypatch.setattr(resolver, "mappings", lambda _: ([], ["P12345"], []))
    monkeypatch.setattr(resolver, "candidates", lambda _, source: [] if source == "pdb" else [candidate("bad"), candidate("good")])
    def examine(q, h, c):
        if c["structure_id"] == "bad":
            raise m.RemoteError("HTTP 503")
        return {"status": "matched_exact"}
    monkeypatch.setattr(resolver, "examine", examine)
    seen = set()
    result, errors = resolver.resolve(query, hit(), seen)
    assert result and errors
    assert ("AlphaFold", "bad", "A") not in seen


def test_unmapped_is_not_silently_reported_absent(tmp_path):
    resolver = make_resolver(tmp_path)
    resolver.api.cache.set("map:EMBL-GenBank-DDBJ_CDS:AAK34500.1", {"ids": []})
    resolver.api.cache.set("map:EMBL-GenBank-DDBJ_CDS:AAK34500", {"ids": []})
    result, errors = resolver.resolve(m.Query("q", "ACDE", "q", 1), hit(subject="AAK34500.1"), set())
    assert result is None
    assert any("No usable" in error for error in errors)


def test_malformed_structure_is_validation_error(tmp_path):
    path = tmp_path / "bad.cif"
    path.write_text("<html>service unavailable</html>")
    with pytest.raises(ValueError):
        m.read_chains(path, "cif")


def test_wrong_mapped_chain_is_not_replaced_by_another(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path)
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 5
    query = m.Query("q", sequence, "q", 1)
    file = make_pdb(tmp_path / "entry.pdb", sequence)
    monkeypatch.setattr(resolver, "fetch", lambda _: (file, {"A": "Y" * 100, "B": sequence}))
    assert resolver.examine(query, hit(), candidate()) is None


class Response:
    def __init__(self, value, next_url=None):
        self.value = value
        self.links = {"next": {"url": next_url}} if next_url else {}
    def json(self):
        return self.value
    def close(self):
        pass


def test_missing_result_cached_but_request_error_retried(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite3"))
    calls = []
    def request(method, url, **kwargs):
        calls.append(url)
        if "error" in url:
            raise m.RemoteError("HTTP 503")
        return None
    monkeypatch.setattr(api, "request", request)
    assert api.json("https://example.test/missing", missing_ok=True) is None
    assert api.json("https://example.test/missing", missing_ok=True) is None
    assert len(calls) == 1
    for _ in range(2):
        with pytest.raises(m.RemoteError):
            api.json("https://example.test/error")
    assert len(calls) == 3


def test_id_mapping_pagination_and_negative_results(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite3"))
    def request(method, url, **kwargs):
        if method == "POST":
            assert kwargs["data"]["from"] == "RefSeq_Protein"
            return Response({"jobId": "testjob"})
        if "/status/" in url:
            return Response({"jobStatus": "FINISHED"})
        if "/details/" in url:
            return Response({"redirectURL": m.UNIPROT + "/idmapping/results/testjob"})
        if url == "https://example.test/second":
            return Response({"results": [{"from": "WP_000000001.1", "to": {"primaryAccession": "P22222"}}]})
        return Response({"results": [{"from": "WP_000000001.1", "to": {"primaryAccession": "P11111"}}]},
                        "https://example.test/second")
    monkeypatch.setattr(api, "request", request)
    errors = api.ensure_mappings([("RefSeq_Protein", "WP_000000001.1"), ("RefSeq_Protein", "WP_000000002.1")])
    assert not errors
    assert api.cache.get("map:RefSeq_Protein:WP_000000001.1")["ids"] == ["P11111", "P22222"]
    assert api.cache.get("map:RefSeq_Protein:WP_000000002.1")["ids"] == []


def test_alphafold_latest_url_and_optional_confidence(tmp_path, monkeypatch):
    resolver = make_resolver(tmp_path, min_plddt=70)
    models = [
        {"modelEntityId": "AF-P12345-F1", "cifUrl": "https://example.test/latest.cif", "pdbUrl": "https://example.test/latest.pdb", "globalMetricValue": 90},
        {"entryId": "AF-P12345-F2", "pdbUrl": "https://example.test/fragment.pdb", "globalMetricValue": 60},
    ]
    monkeypatch.setattr(resolver.api, "json", lambda *a, **k: models)
    candidates = list(resolver.candidates("P12345", "alphafold"))
    assert len(candidates) == 1
    assert candidates[0]["url"] == "https://example.test/latest.pdb"


def test_pipeline_ranked_fallback_duplicates_and_resume(tmp_path, monkeypatch):
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 5
    query = tmp_path / "query.faa"
    query.write_text(">first\n%s\n>duplicate\n%s\n>unresolved\n%s\n" % (sequence, sequence, sequence[::-1]))
    rows = [
        ["first", "P11111", "P11111", "100", "100", "100", "100", "1", "100", "1", "100", "1e-30", "300"],
        ["first", "P22222", "P22222", "99", "100", "100", "100", "1", "100", "1", "100", "1e-20", "200"],
        ["unresolved", "P33333", "P33333", "99", "100", "100", "100", "1", "100", "1", "100", "1e-20", "200"],
    ]
    hits = tmp_path / "hits.tsv"
    hits.write_text("\n".join("\t".join(row) for row in rows) + "\n")
    fragment = make_pdb(tmp_path / "fragment.pdb", sequence[:40])
    complete = make_pdb(tmp_path / "complete.pdb", sequence)
    def candidates(self, uniprot, source):
        if source == "pdb" or uniprot == "P33333":
            return []
        return [candidate("fragment" if uniprot == "P11111" else "complete")]
    def fetch(self, c):
        path = fragment if c["structure_id"] == "fragment" else complete
        return path, m.read_chains(path, "pdb")
    monkeypatch.setattr(m.Resolver, "candidates", candidates)
    monkeypatch.setattr(m.Resolver, "fetch", fetch)
    output = tmp_path / "output"
    argv = ["-i", str(query), "--hits", str(hits), "-o", str(output), "--format", "pdb"]
    assert m.main(argv) == 0
    with (output / "results.tsv").open() as handle:
        results = list(csv.DictReader(handle, delimiter="\t"))
    assert results[0]["hit_rank"] == "2"
    assert results[0]["status"] == results[1]["status"] == "matched_exact"
    assert results[2]["status"] == "no_acceptable_structure"
    assert len(list((output / "structures").glob("*.pdb"))) == 2
    assert [q.id for q in m.SeqIO.parse(str(output / "unresolved.faa"), "fasta")] == ["unresolved"]
    mtime = (output / results[0]["file"]).stat().st_mtime_ns
    assert m.main(argv) == 0
    assert (output / results[0]["file"]).stat().st_mtime_ns == mtime
    with pytest.raises(ValueError, match="different FASTA/database/settings"):
        m.main(argv + ["--min-identity", "90"])
    (output / results[0]["file"]).write_text("modified by user")
    with pytest.raises(ValueError, match="has changed"):
        m.main(argv)
