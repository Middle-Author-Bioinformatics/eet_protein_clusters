"""Saved-result exports must preserve proteins and never launch analysis tools."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import pytest

import export_cluster_csvs as ex


def tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def csv_rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def saved(tmp_path, cdd=False):
    root = tmp_path/'run'
    membership, nr, domains = root/'clustering/membership.tsv', root/'nr_annotated/annotations.tsv', root/'domains'
    tsv(membership, ['cluster', 'protein_id'], [dict(cluster='cluster_000001', protein_id='p2'),
        dict(cluster='cluster_000001', protein_id='p1'), dict(cluster='cluster_000002', protein_id='negative')])
    tsv(nr, ['protein_id', 'status', 'annotation'], [dict(protein_id='p1', status='hit', annotation='ferredoxin [2Fe-2S] [Thermincola potens JR]'),
        dict(protein_id='p2', status='hit', annotation='protein disulfide, oxidoreductase [Bacillus sp. strain "A"]'),
        dict(protein_id='negative', status='no_qualifying_hit', annotation='')])
    a, b = ('cd00001', 'pfam00002') if cdd else ('PF00001.2', 'PF00002.3')
    tsv(domains/'protein_architectures.tsv', ['protein_id', 'cluster', 'domain_set', 'domain_names'],
        [dict(protein_id='p1', cluster='cluster_000001', domain_set=a, domain_names='Anchor'),
         dict(protein_id='p2', cluster='cluster_000001', domain_set=f'{a};{b}', domain_names='Anchor;Binding'),
         dict(protein_id='negative', cluster='cluster_000002', domain_set='', domain_names='')])
    tsv(domains/'model_inventory.tsv', ['accession', 'name'], [dict(accession=a, name='Anchor'), dict(accession=b, name='Binding')])
    for folder in [root/'clustering/clusters', root/'nr_annotated']:
        folder.mkdir(parents=True, exist_ok=True)
        (folder/'cluster_000001.faa').write_text('>p2 product\nmcaachGCAACH*\n>p1\nMCAGCH\n')
        (folder/'cluster_000002.faa').write_text('>negative\nMACDEFG\n')
    return root, membership, nr, domains, a, b


@pytest.mark.parametrize('title,product,taxon', [
    ('ferredoxin [2Fe-2S] [Thermincola potens JR]', 'ferredoxin [2Fe-2S]', 'Thermincola potens JR'),
    ('ATPase [Bacillus sp. [strain A]]', 'ATPase', 'Bacillus sp. [strain A]'),
    ('ATPase [uncultured bacterium]', 'ATPase', 'uncultured bacterium'),
    ('ATPase', 'ATPase', 'Unavailable'),
    ('ATPase [unclosed', 'ATPase [unclosed', 'Unavailable'),
    ('[title unavailable]', '[title unavailable]', 'Unavailable'),
])
def test_product_and_recorded_organism_are_split_without_losing_product_brackets(title, product, taxon):
    assert ex.split_title(title) == (product, taxon)


@pytest.mark.parametrize('cdd', [False, True])
def test_named_pipe_domains_no_hits_and_csv_quoting(tmp_path, monkeypatch, cdd):
    root, membership, nr, domains, a, b = saved(tmp_path, cdd)
    hashes = {p: ex.digest(p) for p in root.rglob('*.tsv')}
    def forbidden(*a, **k):
        raise AssertionError('Export must not launch any external command')
    monkeypatch.setattr(subprocess, 'run', forbidden)
    manifest = ex.export_csvs(membership, nr, domains, root/'cluster_csvs')
    rows = csv_rows(root/'cluster_csvs/cluster_000001.csv')
    assert list(rows[0]) == ex.FIELDS
    assert [r['protein_id'] for r in rows] == ['p2', 'p1']
    assert rows[0]['top_nr_product'] == 'protein disulfide, oxidoreductase'
    assert rows[0]['top_nr_taxon'] == 'Bacillus sp. strain "A"'
    assert rows[0]['domains'] == f'Anchor [{a}]|Binding [{b}]'
    assert rows[0]['heme_motif_count'] == '2' and rows[1]['heme_motif_count'] == '1'
    assert rows[1]['top_nr_product'] == 'ferredoxin [2Fe-2S]'
    assert rows[1]['top_nr_taxon'] == 'Thermincola potens JR'
    assert csv_rows(root/'cluster_csvs/cluster_000002.csv') == [dict(protein_id='negative', top_nr_product='No qualifying NR hit', top_nr_taxon='Unavailable', domains='', heme_motif_count='0')]
    assert manifest['clusters'] == 2 and manifest['counts']['proteins'] == 3
    assert manifest['counts']['no_nr_hit'] == manifest['counts']['no_domains'] == 1
    assert manifest['counts']['canonical_heme_motifs'] == 3
    assert manifest['heme_motif']['regex'] == 'C..CH'
    assert {p: ex.digest(p) for p in hashes} == hashes


def test_repeated_domains_collapse_and_names_work_without_inventory(tmp_path):
    root, membership, nr, domains, a, b = saved(tmp_path)
    (domains/'model_inventory.tsv').unlink()
    path = domains/'protein_architectures.tsv'
    path.write_text(path.read_text().replace(f'{a};{b}\tAnchor;Binding', f'{a};{a};{b}\tAnchor;Anchor;Binding'))
    ex.export_csvs(None, nr, domains, root/'csv')
    assert csv_rows(root/'csv/cluster_000001.csv')[1]['domains'] == f'Anchor [{a}]|Binding [{b}]'


def test_single_fasta_domains_need_membership_and_explicit_membership_overrides_old_groups(tmp_path):
    root, membership, nr, domains, a, b = saved(tmp_path)
    path = domains/'protein_architectures.tsv'
    rows = list(ex.table(path, ['protein_id']))
    for row in rows:
        row.pop('cluster')
    tsv(path, ['protein_id', 'domain_set', 'domain_names'], rows)
    with pytest.raises(ValueError, match='Single-FASTA'):
        ex.export_csvs(None, nr, domains, root/'csv')
    ex.export_csvs(membership, nr, domains, root/'csv')
    for row in rows:
        row['cluster'] = 'old_family'
    tsv(path, ['protein_id', 'cluster', 'domain_set', 'domain_names'], rows)
    manifest = ex.export_csvs(membership, nr, domains, root/'csv', force=True)
    assert manifest['counts']['domain_cluster_assignments_overridden'] == 3
    assert (root/'csv/cluster_000002.csv').exists() and not (root/'csv/old_family.csv').exists()


@pytest.mark.parametrize('source', ['nr', 'domains', 'membership'])
def test_missing_or_extra_records_are_errors_before_writes(tmp_path, source):
    root, membership, nr, domains, *_ = saved(tmp_path)
    path = {'nr': nr, 'domains': domains/'protein_architectures.tsv', 'membership': membership}[source]
    lines = path.read_text().splitlines()
    path.write_text('\n'.join(lines[:-1])+'\n')
    with pytest.raises(ValueError, match='protein IDs differ'):
        ex.export_csvs(membership, nr, domains, root/'csv')
    assert not (root/'csv').exists()


def test_duplicates_and_unsafe_cluster_names_fail(tmp_path):
    root, membership, nr, domains, *_ = saved(tmp_path)
    original = membership.read_text()
    membership.write_text(original+original.splitlines()[1]+'\n')
    with pytest.raises(ValueError, match='repeated protein'):
        ex.export_csvs(membership, nr, domains, root/'csv')
    membership.write_text(original.replace('cluster_000001', '../escape'))
    with pytest.raises(ValueError, match='Unsafe'):
        ex.export_csvs(membership, nr, domains, root/'csv')
    assert not (tmp_path/'escape.csv').exists()


def test_saved_nr_title_fallback_and_missing_title_are_explicit():
    assert ex.nr_description(dict(protein_id='p', status='hit', annotation='', nr_hit='WP_1',
                                  nr_title='WP_1 product [Bacterium]')) == ('product', 'Bacterium')
    assert ex.nr_description(dict(protein_id='p', status='hit_title_unavailable', annotation='')) == ('NR hit; description unavailable', 'Unavailable')
    with pytest.raises(ValueError, match='unsupported NR status'):
        ex.nr_description(dict(protein_id='p', status='unknown', annotation=''))


def test_force_only_refreshes_managed_files_and_protects_sources(tmp_path):
    root, membership, nr, domains, *_ = saved(tmp_path)
    output = root/'csv'
    ex.export_csvs(membership, nr, domains, output)
    before = (output/'cluster_000001.csv').read_bytes()
    with pytest.raises(ValueError, match='not empty'):
        ex.export_csvs(membership, nr, domains, output)
    assert (output/'cluster_000001.csv').read_bytes() == before
    (output/'notes.csv').write_text('user data')
    membership.write_text(membership.read_text().replace('cluster_000002', 'cluster_renamed'))
    ex.export_csvs(membership, nr, domains, output, force=True)
    assert (output/'cluster_renamed.csv').exists() and not (output/'cluster_000002.csv').exists()
    assert (output/'notes.csv').read_text() == 'user data'
    other = tmp_path/'unmanaged'; other.mkdir(); (other/'keep.csv').write_text('keep')
    with pytest.raises(ValueError, match='not a managed'):
        ex.export_csvs(membership, nr, domains, other, force=True)
    with pytest.raises(ValueError, match='does not contain input'):
        ex.export_csvs(membership, nr, domains, root, force=True)


def test_no_name_falls_back_to_accession(tmp_path):
    root, membership, nr, domains, a, b = saved(tmp_path)
    (domains/'model_inventory.tsv').unlink()
    path = domains/'protein_architectures.tsv'
    rows = list(ex.table(path, ['protein_id']))
    for row in rows:
        row.pop('domain_names')
    tsv(path, ['protein_id', 'cluster', 'domain_set'], rows)
    ex.export_csvs(membership, nr, path, root/'csv')
    assert csv_rows(root/'csv/cluster_000001.csv')[0]['domains'] == a+'|'+b


def test_pipeline_and_explicit_cli_work_without_site_packages(tmp_path):
    root, membership, nr, domains, *_ = saved(tmp_path)
    command = [sys.executable, '-S', str(Path(ex.__file__)), '--pipeline', str(root)]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    result = subprocess.run(command+['--force'], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert len(list((root/'cluster_csvs').glob('*.csv'))) == 2
    manifest = json.loads((root/'cluster_csvs/export_manifest.json').read_text())
    assert manifest['counts']['proteins'] == 3
    assert ex.main(['--nr-annotations', str(nr), '--domains', str(domains), '--output', str(root/'explicit')]) == 0
    assert ex.main(['--pipeline', str(root), '--domains', str(domains)]) == 2


def test_missing_proteins_is_not_silently_reported_as_zero(tmp_path):
    root, membership, nr, domains, *_ = saved(tmp_path)
    import shutil
    shutil.rmtree(root/'clustering/clusters')
    for path in (root/'nr_annotated').glob('*.faa'):
        path.unlink()
    with pytest.raises(ValueError, match='require sequences'):
        ex.export_csvs(membership, nr, domains, root/'csv')
    assert not (root/'csv').exists()


def test_single_gzipped_fasta_and_sequence_id_validation(tmp_path):
    import gzip
    root, membership, nr, domains, *_ = saved(tmp_path)
    source = tmp_path/'all.faa.gz'
    with gzip.open(source, 'wt') as stream:
        stream.write('>p1\nMCXXCHCAACH\n>p2\nMCXXXCH\n>negative\nMACDE\n')
    ex.export_csvs(membership, nr, domains, root/'csv', proteins=source)
    rows = csv_rows(root/'csv/cluster_000001.csv')
    assert rows[0]['heme_motif_count'] == '0' and rows[1]['heme_motif_count'] == '2'
    with gzip.open(source, 'wt') as stream:
        stream.write('>p1\nCAACH\n>p1\nCAACH\n')
    with pytest.raises(ValueError, match='repeated protein'):
        ex.export_csvs(membership, nr, domains, root/'csv', force=True, proteins=source)
    with gzip.open(source, 'wt') as stream:
        stream.write('>p1\nCAACH\n')
    with pytest.raises(ValueError, match='protein FASTA protein IDs differ'):
        ex.export_csvs(membership, nr, domains, root/'csv', force=True, proteins=source)
