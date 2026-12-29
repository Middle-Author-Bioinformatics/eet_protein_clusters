"""Methods use recorded settings, and CSV export retains every saved family."""
import copy
import csv
import io

from report_methods import family_analysis_csv, methods_html
from test_presentation import recorded_data


def test_family_csv_includes_small_families_and_preserves_saved_values():
    data=recorded_data()
    data['family_summary']=[{'cluster':'a','proteins':'3','hmm_status':'built_uncalibrated'},
                            {'cluster':'b','proteins':'2','hmm_status':'insufficient_unique_training_sequences'}]
    data['documents'][data['tabs']['families']]={'data':{'nodes':[
        {'cluster':'a','predicted_product':'heme protein, putative\nsecond annotation','predicted_gene':'geneA'}]}}
    original=copy.deepcopy(data)
    export=family_analysis_csv(data)
    rows=list(csv.DictReader(io.StringIO(export['csv'])))
    assert export['filename']=='family_analysis.csv' and export['rows']==3
    assert [r['cluster'] for r in rows]==['a','b','c']
    assert [r['proteins'] for r in rows]==['3','2','1']
    assert rows[0]['predicted_product']=='heme protein, putative\nsecond annotation'
    assert rows[1]['hmm_status']=='insufficient_unique_training_sequences'
    assert data==original


def test_methods_do_not_assign_defaults_to_missing_imported_settings():
    data=recorded_data()
    data['run']['parameters']={'imported_results':True}
    text=methods_html(data)
    assert 'thresholds were not recorded' in text
    assert '35%' not in text and '95%' not in text and '80%' not in text
    assert '6 protein sequences' in text
    assert 'No de novo predictions are included' in text
    assert 'an unresolved database lookup does not establish structural novelty' in text


def test_methods_use_saved_sequence_and_structural_settings():
    data=recorded_data()
    data['run']['parameters']={'min_identity':35,'min_coverage':.5,'inflation':2,
                              'structure_identity':95,'structure_query_coverage':95,
                              'structure_chain_coverage':95,'tm_score':.5,'structural_coverage':.8}
    data['documents'][data['tabs']['families']]={'data':{'nodes':[], 'similarity':{
        'original_search_parameters':{'weight':'neglog10-evalue','evalue_cap':200,'evalue':1e-5,'sensitivity':'very-sensitive'},
        'software':{'diamond':'diamond version 2.2.9','mcl':'mcl 22-282\nCopyright'}}}}
    data['documents']['atlas']['data']['metadata']['layout']={'method':'UMAP within groups','neighbors':15}
    text=methods_html(data)
    assert '35% amino-acid identity' in text and '50% alignment coverage' in text
    assert 'inflation parameter of 2' in text and 'very-sensitive mode' in text
    assert '−log₁₀(E-value), capped at 200' in text
    assert '95% sequence identity, 95% query coverage and 95% target coverage' in text
    assert 'TM-score threshold of 0.5' in text and '80% alignment coverage' in text
    assert 'distances and orientations between disconnected islands' in text
    assert 'v2.2.9' in text and 'v22-282' in text


def test_methods_distinguish_predictions_from_downloaded_templates():
    data=recorded_data()
    data['summary']['esmfold_predictions']=1
    data['summary']['retrieved_homolog_or_partial']=1
    text=methods_html(data)
    assert '1 ESMFold predictions' in text and 'No de novo predictions' not in text
    assert '10.1126/science.ade2574' in text
    data['summary']['structure_analysis_complete']=False
    assert 'Structural analysis was incomplete' in methods_html(data)


def test_recorded_metadata_is_escaped_in_methods_markup():
    data=recorded_data()
    data['documents'][data['tabs']['families']]={'data':{'similarity':{'software':{'diamond':'<img src=x onerror=alert(1)>'}}}}
    text=methods_html(data)
    assert '<img' not in text and '&lt;img' in text


def test_optional_candidate_filter_is_reported_before_clustering():
    data=recorded_data()
    data['run']['candidate_filter']={'input_proteins':9,'excluded_proteins':3,'retained_proteins':6}
    text=methods_html(data)
    assert 'input contained 9 proteins' in text
    assert '3 proteins with concordant' in text
    assert 'retained dataset comprised 6 protein sequences' in text
    assert 'Generic zinc-binding annotations and unresolved cases were retained' in text


def test_dnaj_only_methods_do_not_claim_uvra_was_filtered():
    data=recorded_data()
    data['run']['candidate_filter']={'input_proteins':7,'excluded_proteins':1,
                                    'retained_proteins':6,'inputs':{'dnaj_only':True}}
    text=methods_html(data)
    assert 'DnaJ chaperone function was excluded' in text
    assert 'UvrA DNA-repair' not in text
