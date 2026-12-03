"""Build default family/sequence evidence reports without paid inference."""
import json
from pathlib import Path

from cluster_evidence_report import write_report, read_predictions
from export_cluster_csvs import export_csvs
from predict_cluster_annotations import input_files, evidence
from common import LOG, sha256


def generate(output, predictions_path=None, sequence_max_edges=0, rules=None, family_decisions=None, structures=None, sequence_network='balanced', sequence_neighbors=5, sequence_min_identity=35):
    output=Path(output).resolve();folder=output/'cluster_csvs'
    if not folder.is_dir():
        export_csvs(output/'clustering/membership.tsv',output/'nr_annotated/annotations.tsv',
                    output/'domains',folder)
    prepared=[(path,sha256(path),evidence(path,None),None) for path in input_files(folder)]
    if predictions_path is None:
        candidates=[output/name for name in ['cluster_predictions.csv','cluster_predictions_llm.csv'] if (output/name).is_file()]
        if len(candidates)==1:predictions_path=candidates[0]
        elif len(candidates)>1:
            LOG.warning('Multiple cluster prediction CSVs found; no labels selected. Use --cluster-predictions to choose one.')
    clusters={data['cluster'] for _,_,data,_ in prepared}
    if predictions_path is not None:
        predictions_path=Path(predictions_path).resolve()
        predictions=read_predictions(predictions_path)
        if set(predictions)!=clusters:
            raise ValueError('Saved cluster predictions do not cover exactly the current families; '
                             'provide matching --cluster-predictions or move stale predictions out of the run folder')
        stamp=predictions_path.with_name(predictions_path.stem+'_work')/'manifest.json'
        if stamp.is_file():
            recorded=json.loads(stamp.read_text()).get('input_sha256',{})
            if recorded and recorded!={path.name:checksum for path,checksum,_,_ in prepared}:
                raise ValueError('Saved cluster predictions used different annotation CSVs; refresh inference explicitly '
                                 'or move stale predictions out of the run folder. No API call was made.')
    else:
        # No hardcoded majority assignment and no automatic API calls. The
        # functional color rules still evaluate observed products/domains.
        predictions={cluster:dict(predicted_gene='',predicted_product='',notes='') for cluster in clusters}
    report=write_report(output/'cluster_report.csv',prepared,output/'clustering',rules,
                        0,sequence_max_edges,predictions=predictions,prediction_source=predictions_path,family_decisions=family_decisions,structures=structures,sequence_network=sequence_network,sequence_neighbors=sequence_neighbors,sequence_min_identity=sequence_min_identity)
    LOG.info('Family evidence report: %s',report)
    LOG.info('Sequence evidence report: %s',output/'cluster_report_sequences.html')
    return json.loads((output/'cluster_report_report_manifest.json').read_text())


def add_index_links(output):
    path=Path(output)/'index.html'
    if not path.is_file():return
    page=path.read_text()
    if 'id="eet-evidence-reports"' in page:return
    nav=('<nav id="eet-evidence-reports"><p><a href="cluster_report.html">Family evidence overview</a> | '
         '<a href="cluster_report_sequences.html">Protein sequence network (color = MCL cluster)</a> | '
         '<a href="cluster_report_evidence.csv">Family evidence CSV</a></p></nav>')
    page=page.replace('<h1>Protein family analysis</h1>','<h1>Protein family analysis</h1>'+nav)
    path.write_text(page)
