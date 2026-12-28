"""Recovery regressions: saved NR searches, legacy statuses and remote protocols."""
import csv
import json

import pytest

import nr_to_structures as m
import retry_structure_lookups as retry
from test_nr_to_structures import Response, candidate, make_pdb, hit, make_resolver


def test_uniprot_supplied_results_url_and_pagination_are_used(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    calls = []
    def request(method, url, **kwargs):
        calls.append(url)
        if method == "POST":
            return Response({"jobId": "j"})
        if "/status/" in url:
            return Response({"jobStatus": "FINISHED"})
        if "/details/" in url:
            return Response({"redirectURL": m.UNIPROT + "/idmapping/results/j?size=25"})
        if "cursor=next" in url:
            return Response({"results": [{"from": "WP_000000001.1", "to": "P22222"}]})
        assert "/idmapping/results/j" in url and "size=500" in url
        return Response({"results": [{"from": "WP_000000001.1", "to": {"primaryAccession": "P11111"}}]},
                        m.UNIPROT + "/idmapping/results/j?cursor=next")
    monkeypatch.setattr(api, "request", request)
    assert not api.ensure_mappings([("RefSeq_Protein", "WP_000000001.1")])
    assert api.cache.get("map:RefSeq_Protein:WP_000000001.1")["ids"] == ["P11111", "P22222"]
    assert len(calls) == 5


@pytest.mark.parametrize("bad_page", [{}, {"results": "not a list"}])
def test_invalid_mapping_page_never_becomes_a_cached_negative(tmp_path, monkeypatch, bad_page):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    def request(method, url, **kwargs):
        if method == "POST": return Response({"jobId": "j"})
        if "/status/" in url: return Response({"jobStatus": "FINISHED"})
        if "/details/" in url: return Response({"redirectURL": m.UNIPROT + "/idmapping/results/j"})
        return Response(bad_page)
    monkeypatch.setattr(api, "request", request)
    pair = ("RefSeq_Protein", "WP_000000001.1")
    errors = api.ensure_mappings([pair])
    assert pair in errors and api.cache.get("map:RefSeq_Protein:WP_000000001.1") is None
    resolver = m.Resolver(None, api, tmp_path)
    _, _, notes = resolver.mappings(hit(subject="WP_000000001.1"))
    assert any("Unexpected UniProt mapping-results response" in note for note in notes)


def test_incomplete_page_count_is_not_negative_cached(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    def request(method, url, **kwargs):
        if method == "POST": return Response({"jobId": "j"})
        if "/status/" in url: return Response({"jobStatus": "FINISHED"})
        if "/details/" in url: return Response({"redirectURL": m.UNIPROT + "/idmapping/results/j"})
        response = Response({"results": [{"from": "WP_000000001.1", "to": "P11111"}]})
        response.headers = {"x-total-results": "2"}
        return response
    monkeypatch.setattr(api, "request", request)
    assert api.ensure_mappings([("RefSeq_Protein", "WP_000000001.1")])
    assert api.cache.get("map:RefSeq_Protein:WP_000000001.1") is None


def test_mapping_submission_retries_429_and_503(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    codes = iter([429, 503, 200])
    calls = []
    class HTTPResponse:
        headers = {"Retry-After": "0"}
        def __init__(self, code): self.status_code = code
        def raise_for_status(self): assert self.status_code == 200
        def close(self): pass
    class Session:
        def request(self, method, url, **kwargs):
            calls.append(method)
            return HTTPResponse(next(codes))
    monkeypatch.setattr(api, "session", lambda: Session())
    monkeypatch.setattr(m.time, "sleep", lambda _: None)
    assert api.request("POST", m.UNIPROT + "/idmapping/run").status_code == 200
    assert calls == ["POST"] * 3


def test_refresh_missing_preserves_successful_lookups(tmp_path):
    cache = m.Cache(tmp_path / "cache.sqlite")
    values = {"map:x:negative": {"ids": []}, "map:x:positive": {"ids": ["P12345"]},
              "json:absent": {"data": None}, "json:empty": {"data": []},
              "json:positive": {"data": [{"entryId": "AF-P12345-F1"}]},
              "job:old": {"jobId": "expired"}}
    for key, value in values.items(): cache.set(key, value)
    assert cache.refresh_missing() == 4
    assert cache.get("map:x:positive") == values["map:x:positive"]
    assert cache.get("json:positive") == values["json:positive"]


def test_cross_reference_fallback_recovers_when_async_service_fails(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    monkeypatch.setattr(api, "_map_batch", lambda *a: (_ for _ in ()).throw(m.RemoteError("backend SSL/HTTP 503")))
    calls = []
    def request(method, url, **kwargs):
        calls.append(url)
        assert method == "GET" and "/uniprotkb/search?" in url
        return Response({"results": [{"primaryAccession": "P0C0B6", "uniProtKBCrossReferences": [
            {"database": "EMBL", "id": "AE004092", "properties": [{"key": "ProteinId", "value": "AAK34500.1"}]}]}]})
    monkeypatch.setattr(api, "request", request)
    pairs = [("EMBL-GenBank-DDBJ_CDS", accession) for accession in ("AAK34500.1", "AAK34500", "AAK34500.2")]
    assert api.ensure_mappings(pairs) == {}
    assert api.cache.get("map:EMBL-GenBank-DDBJ_CDS:AAK34500.1")["ids"] == ["P0C0B6"]
    assert api.cache.get("map:EMBL-GenBank-DDBJ_CDS:AAK34500")["ids"] == ["P0C0B6"]
    assert api.cache.get("map:EMBL-GenBank-DDBJ_CDS:AAK34500.2")["ids"] == []
    assert len(calls) == 1


def test_cross_reference_pagination_and_refseq_accession_validation(tmp_path, monkeypatch):
    api = m.API(m.Cache(tmp_path / "cache.sqlite"))
    def request(method, url, **kwargs):
        accession = "P22222" if "cursor=next" in url else "P11111"
        values = [{"primaryAccession": accession, "uniProtKBCrossReferences": [
                    {"database": "RefSeq", "id": "WP_000000001.1"},
                    {"database": "RefSeq", "id": "XP_000000002.2"}]}]
        response = Response({"results": values}, None if "cursor=next" in url else m.UNIPROT + "/uniprotkb/search?cursor=next")
        response.headers = {"x-total-results": "2"}
        return response
    monkeypatch.setattr(api, "request", request)
    api._map_xrefs("RefSeq_Protein", ["WP_000000001.1", "XP_000000002.1"])
    assert api.cache.get("map:RefSeq_Protein:WP_000000001.1")["ids"] == ["P11111", "P22222"]
    assert api.cache.get("map:RefSeq_Protein:XP_000000002.1")["ids"] == []


def test_completed_unmapped_result_is_distinct_from_http_failure():
    assert m.unresolved_status(True, ["No usable UniProt/PDB mapping for NR hit AAK34500.1"]) == "no_usable_mapping"
    assert m.unresolved_status(True, ["[mapping_error] HTTP 503"]) == "lookup_error_or_limit"
    assert m.unresolved_status(True, ["Reached --max-structures-per-hit limit"]) == "lookup_error_or_limit"
    assert m.unresolved_status(True, []) == "no_acceptable_structure"


def legacy_run(tmp_path, monkeypatch):
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 5
    fasta = tmp_path / "input.faa"
    fasta.write_text(">kept original header\n" + sequence + "*\n>duplicate\n" + sequence +
                     "\n>retry\n" + sequence[::-1] + "\n>no_nr\n" + sequence[2:] + "\n")
    hits = tmp_path / "hits.tsv"
    hits.write_text("\n".join("\t".join([qid, accession, accession, "100", "100", "100", "100",
                                         "1", "100", "1", "100", "1e-30", "300"])
                              for qid, accession in [("kept", "P11111"), ("retry", "P22222")]) + "\n")
    coordinate = make_pdb(tmp_path / "coordinate.pdb", sequence)
    monkeypatch.setattr(m.Resolver, "candidates", lambda *a: [])
    calls = []
    def resolve(self, query, h, seen):
        calls.append(query.id)
        if query.id == "kept":
            return {"status": "matched_exact", "cache_path": str(coordinate), "exact_sequence_match": True}, []
        return None, ["Mapping lookup failed: RefSeq_Protein:WP_000000001.1: HTTP 503"]
    monkeypatch.setattr(m.Resolver, "resolve", resolve)
    output = tmp_path / "structures"
    assert m.main(["-i", str(fasta), "--hits", str(hits), "-o", str(output), "--format", "pdb"]) == 0
    config = json.loads((output / "run_config.json").read_text())
    config["version"] = "1.0.0"
    m.atomic_json(output / "run_config.json", config)
    return output, coordinate, calls


def test_retry_legacy_directory_reuses_nr_and_keeps_successes_and_other_statuses(tmp_path, monkeypatch):
    output, coordinate, calls = legacy_run(tmp_path, monkeypatch)
    before_rows = retry.read_rows(output / "results.tsv")
    kept = output / before_rows[0]["file"]
    before = kept.read_bytes(), kept.stat().st_mtime_ns
    original_audit = (output / "input_audit.tsv").read_bytes()
    original_config = (output / "run_config.json").read_bytes()
    def no_search(*a, **k): pytest.fail("DIAMOND must not run on lookup retry")
    monkeypatch.setattr(m.subprocess, "run", no_search)
    def recover(self, query, h, seen):
        calls.append(query.id)
        return {"status": "matched_exact", "cache_path": str(coordinate), "exact_sequence_match": True}, []
    monkeypatch.setattr(m.Resolver, "resolve", recover)
    calls.clear()
    assert retry.main(["-i", str(output)]) == 0
    assert calls == ["retry"]
    assert (kept.read_bytes(), kept.stat().st_mtime_ns) == before
    assert (output / "input_audit.tsv").read_bytes() == original_audit
    assert (output / "run_config.json").read_bytes() == original_config
    rows = retry.read_rows(output / "results.tsv")
    assert rows[0]["status"] == rows[1]["status"] == rows[2]["status"] == "matched_exact"
    assert rows[3] == before_rows[3]
    report = json.loads((output / "retry_summary.json").read_text())
    assert report["newly_recovered"] == ["retry"]
    assert (output / "unresolved.faa").read_text().count(">") == 1
    assert (output / "queries.unique.faa").read_text().count(">") == 3
    assert list((output / "retry_history").glob("*/results.tsv"))
    assert retry.main(["-i", str(output)]) == 0
    assert calls == ["retry"]


def test_diagnosis_does_not_query_services(tmp_path, monkeypatch):
    output, _, _ = legacy_run(tmp_path, monkeypatch)
    monkeypatch.setattr(m.API, "request", lambda *a, **k: pytest.fail("No network for diagnosis"))
    before = (output / "results.tsv").read_bytes()
    assert retry.main(["-i", str(output), "--diagnose-only"]) == 0
    assert (output / "results.tsv").read_bytes() == before
    assert "mapping_error" in (output / "lookup_diagnostics.tsv").read_text()


def test_retry_rejects_changed_saved_sequences(tmp_path, monkeypatch):
    output, _, _ = legacy_run(tmp_path, monkeypatch)
    path = output / "queries.unique.faa"
    path.write_text(path.read_text().replace("ACDEFG", "YCDEFG", 1))
    before = (output / "results.tsv").read_bytes()
    assert retry.main(["-i", str(output)]) == 1
    assert (output / "results.tsv").read_bytes() == before


def test_retry_rejects_modified_accepted_coordinates(tmp_path, monkeypatch):
    output, _, _ = legacy_run(tmp_path, monkeypatch)
    rows = retry.read_rows(output / "results.tsv")
    (output / rows[0]["file"]).write_text("user modification")
    before = (output / "results.tsv").read_bytes()
    assert retry.main(["-i", str(output)]) == 1
    assert (output / "results.tsv").read_bytes() == before
