"""Mocked API only: fixed CSV output, complete evidence, and resumable requests."""
import csv
import json
from pathlib import Path
from argparse import Namespace
import subprocess
import sys

import pytest

import predict_cluster_annotations as llm
from test_csv_export import saved, csv_rows
import export_cluster_csvs as ex


def setup(tmp_path):
    root, membership, nr, domains, *_ = saved(tmp_path)
    ex.export_csvs(membership, nr, domains, root/'cluster_csvs')
    return root/'cluster_csvs', root/'predictions.csv'


def argv(folder, output):
    return ['--input', str(folder), '--output', str(output)]


def response(result=None, status='completed'):
    result = result or dict(predicted_gene='unknown', predicted_product='Putative oxidoreductase family protein',
                            notes='Product labels differ; a specific gene symbol is unsupported.')
    return dict(status=status, id='response-test', model=llm.DEFAULT_MODEL,
                usage=dict(input_tokens=100, output_tokens=20, total_tokens=120),
                output=[dict(type='message', content=[dict(type='output_text', text=json.dumps(result))])])


def test_dry_run_is_keyless_complete_and_has_exact_columns(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    monkeypatch.delenv('OPENAI_API_KEY', raising=False)
    monkeypatch.setattr(llm, 'call_api', lambda *a: pytest.fail('Dry run called the API'))
    assert llm.main(argv(folder, output)+['--dry-run']) == 0
    rows = csv_rows(output)
    assert list(rows[0]) == ['cluster', 'predicted_gene', 'predicted_product', 'notes']
    assert len(rows) == 2 and all(not r['predicted_product'] for r in rows)
    requests = [json.loads(p.read_text()) for p in output.with_name('predictions_work').glob('*.request.json')]
    first = next(r for r in requests if json.loads(r['input'][1]['content'])['cluster'] == 'cluster_000001')
    evidence = json.loads(first['input'][1]['content'])
    assert evidence['n_proteins'] == 2 and len(evidence['proteins']) == 2
    assert evidence['proteins'][0]['heme_motif_count'] == 2
    assert first['text']['format']['strict'] and first['text']['format']['schema'] == llm.SCHEMA
    assert first['store'] is False and first['model'] == llm.DEFAULT_MODEL
    assert 'sequence' not in evidence['proteins'][0]
    assert 'untrusted DATA' in first['input'][0]['content']


def test_api_csv_cache_and_changed_evidence_no_secret_in_artifacts(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    calls = []
    monkeypatch.setenv('OPENAI_API_KEY', 'test-secret-value')
    def fake(body, key, args):
        assert key == 'test-secret-value'
        calls.append(body)
        return response()
    monkeypatch.setattr(llm, 'call_api', fake)
    assert llm.main(argv(folder, output)) == 0
    assert len(calls) == 2 and len(csv_rows(output)) == 2
    assert all(r['predicted_gene'] == 'unknown' for r in csv_rows(output))
    work = output.with_name('predictions_work')
    assert all('test-secret-value' not in p.read_text() for p in work.iterdir())
    monkeypatch.delenv('OPENAI_API_KEY')
    assert llm.main(argv(folder, output)+['--resume']) == 0
    assert len(calls) == 2
    manifest = json.loads((work/'manifest.json').read_text())
    assert all(c['status'] == 'cached_api' for c in manifest['clusters'].values())
    monkeypatch.setenv('OPENAI_API_KEY', 'test-secret-value')
    # A changed model requires fresh requests even when CSV bytes are unchanged.
    assert llm.main(argv(folder, output)+['--resume', '--model', 'test-model']) == 0
    assert len(calls) == 4
    # Corrupted response bytes are never accepted as a matching cache.
    next(work.glob('*.response.json')).write_text('{}')
    assert llm.main(argv(folder, output)+['--resume', '--model', 'test-model']) == 0
    assert len(calls) == 5
    # CSV evidence changes invalidate only the corresponding cluster request.
    (folder/'export_manifest.json').unlink()
    path = folder/'cluster_000001.csv'
    path.write_text(path.read_text().replace('ferredoxin', 'putative ferredoxin'))
    assert llm.main(argv(folder, output)+['--resume', '--model', 'test-model']) == 0
    assert len(calls) == 6


def test_dry_run_then_resume_calls_api_and_force_makes_new_requests(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    calls = []
    monkeypatch.setenv('OPENAI_API_KEY', 'test-key')
    monkeypatch.setattr(llm, 'call_api', lambda *a: calls.append(a) or response())
    assert llm.main(argv(folder, output)+['--dry-run', '--max-clusters', '1']) == 0
    assert llm.main(argv(folder, output)+['--resume', '--max-clusters', '1']) == 0
    assert len(calls) == 1 and len(csv_rows(output)) == 1
    assert llm.main(argv(folder, output)+['--force', '--max-clusters', '1']) == 0
    assert len(calls) == 2


def test_legacy_csv_reports_missing_motifs_and_unrelated_csv_is_ignored(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    (folder/'notes.csv').write_text('unrelated,user data\n')
    assert llm.main(argv(folder, output)+['--dry-run']) == 0
    assert len(csv_rows(output)) == 2  # exporter manifest excludes user notes.csv
    (folder/'notes.csv').unlink()
    (folder/'export_manifest.json').unlink()
    for path in folder.glob('*.csv'):
        rows = csv_rows(path)
        for row in rows:
            row.pop('heme_motif_count')
        with path.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, llm.INPUT_FIELDS);writer.writeheader();writer.writerows(rows)
    monkeypatch.setenv('OPENAI_API_KEY', 'test-key')
    monkeypatch.setattr(llm, 'call_api', lambda *a: response())
    assert llm.main(argv(folder, output)+['--resume']) == 0
    assert len(csv_rows(output)) == 2
    # Unavailability is evidence for the model, never a note appended by Python.
    assert all(r['notes'] == 'Product labels differ; a specific gene symbol is unsupported.' for r in csv_rows(output))
    request = json.loads(next(output.with_name('predictions_work').glob('*.request.json')).read_text())
    assert json.loads(request['input'][1]['content'])['heme_motif_definition'].startswith('Unavailable')


@pytest.mark.parametrize('result', [
    dict(predicted_gene='geneA/geneB', predicted_product='Product', notes='Uncertain'),
    dict(predicted_gene='geneA', predicted_product='', notes='Uncertain'),
    dict(predicted_gene='unknown', predicted_product='Product\ncontinued', notes='Uncertain'),
    dict(predicted_gene='unknown', predicted_product='Product', notes='x'*1501),
    dict(predicted_gene='unknown', predicted_product='Product', notes='Uncertain', extra='invalid'),
])
def test_invalid_prediction_shapes_or_alternatives_are_rejected(result):
    with pytest.raises(ValueError):
        llm.decode_response(response(result))


def test_refusal_and_incomplete_output_are_not_accepted():
    with pytest.raises(ValueError, match='Incomplete'):
        llm.decode_response(response(status='incomplete'))
    with pytest.raises(ValueError, match='refused'):
        llm.decode_response(dict(status='completed', output=[dict(type='message', content=[dict(type='refusal')])]))


def test_api_failures_are_explicit_not_scientific_predictions(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    monkeypatch.setenv('OPENAI_API_KEY', 'test-key')
    monkeypatch.setattr(llm, 'call_api', lambda *a: response(status='incomplete'))
    assert llm.main(argv(folder, output)) == 2
    assert len(csv_rows(output)) == 2
    assert all(r['predicted_gene'] == '' and 'API error' in r['notes'] for r in csv_rows(output))
    assert not list(output.with_name('predictions_work').glob('*.cache.json'))
    def fatal(*a):
        raise llm.APIError('OpenAI HTTP 401', fatal=True)
    monkeypatch.setattr(llm, 'call_api', fatal)
    assert llm.main(argv(folder, output)+['--resume']) == 2
    manifest = json.loads((output.with_name('predictions_work')/'manifest.json').read_text())
    assert manifest['status'] == 'failed' and manifest['api_requests'] == 1


def test_changed_export_and_invalid_inputs_fail_before_api_calls(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    monkeypatch.setattr(llm, 'call_api', lambda *a: pytest.fail('Invalid data called API'))
    path = folder/'cluster_000002.csv'
    path.write_text(path.read_text().replace('negative', 'p1'))
    assert llm.main(argv(folder, output)) == 2
    assert not output.exists()
    (folder/'export_manifest.json').unlink()
    assert llm.main(argv(folder, output)) == 2  # duplicated protein ID across clusters
    path.unlink()
    first = folder/'cluster_000001.csv'
    first.write_text(first.read_text().replace(',2\n', ',-2\n'))
    assert llm.main(argv(folder, output)) == 2
    assert not output.exists()


def test_oversized_evidence_is_not_silently_sampled_and_output_is_protected(tmp_path):
    folder, output = setup(tmp_path)
    path = folder/'cluster_000001.csv'
    with pytest.raises(ValueError, match='No rows were silently dropped'):
        llm.evidence(path, 100)
    assert llm.main(argv(folder, folder/'predictions.csv')+['--dry-run']) == 2
    output.write_text('existing data')
    assert llm.main(argv(folder, output)+['--dry-run']) == 2
    assert output.read_text() == 'existing data'


def test_standard_library_cli_dry_run(tmp_path):
    folder, output = setup(tmp_path)
    command = [sys.executable, '-S', str(Path(llm.__file__)), *argv(folder, output), '--dry-run']
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert len(csv_rows(output)) == 2
