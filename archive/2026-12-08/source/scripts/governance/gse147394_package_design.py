"""Seal design and input audit; no biological analysis."""
import csv
import json
from pathlib import Path
from gse147394_input_design_audit import ROOT, TASK, OUT, sha, now, write_json, log


def main():
    tables=ROOT/'results/tables'
    next_task='HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01'
    book=ROOT/'reports/tasks'/f'{next_task}_executor_task_v1.md'
    report=ROOT/'reports'/f'{TASK}_controller_review_v1.md'
    def rows(p):
        with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
    universe=rows(tables/f'{TASK}_nondefinition_feature_universe_v1.csv')
    ids={r['feature_id'] for r in universe}; assert len(ids)==844
    olddir=ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/LOO_5'
    extras=[olddir/'all_gene_effects.csv',olddir/'patient_paired_logCPM_delta.csv',olddir/'fit_receipt.json',
        tables/'HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv',
        tables/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv',
        tables/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz',
        tables/f'{TASK}_nondefinition_feature_universe_v1.csv',
        tables/f'{TASK}_library_count_label_audit_v1.csv',tables/f'{TASK}_gene_coverage_and_exclusions_v1.csv']
    query=rows(tables/'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_patient_paired_logCPM_delta_v1.csv')
    old=rows(olddir/'patient_paired_logCPM_delta.csv')
    expected=['GSE253903::carotid_'+s for s in ('9','13','15','16','18','19')]
    assert list(query[0])[1:]==list(old[0])[1:]==expected
    assert ids <= {r['feature_id'] for r in query} and ids <= {r['feature_id'] for r in old}
    integrity=rows(tables/f'{TASK}_input_integrity_v1.csv')
    scientific=[]; administrative=[]
    for r in integrity:
        p=ROOT/r['path']; assert sha(p)==r['post_sha256']
        item=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
        (administrative if p.name in ('STATUS.md','PROJECT_CURRENT.md') else scientific).append(item)
    scientific += [dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in extras]
    freeze=dict(task=next_task,status='DESIGN_FROZEN_NOT_AUTHORIZED_NOT_STARTED',utc=now(),
        taskbook=dict(path=book.relative_to(ROOT).as_posix(),bytes=book.stat().st_size,sha256=sha(book)),
        inputs=scientific,administrative_snapshot_only=administrative,
        query_patient_keys=expected,query_units=6,reference_donors=5,
        nondefinition_universe=844,numeric_comparison_executed=False,
        prohibitions=['cell_mapping','new_candidate_selection','AB_protein_validation','query_DE_refit','atlas_changes'],
        checksum_scope='downloaded-source fingerprint, not publisher-signed authenticity certificate')
    freeze_path=tables/f'{next_task}_design_freeze_v1.json'; write_json(freeze_path,freeze)
    nb=dict(nbformat=4,nbformat_minor=5,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},cells=[
        dict(cell_type='markdown',metadata={},source=['# GSE147394 input-quality evidence\n','Read existing audit outputs only. No normalization, DE, scoring, or mapping. Full reproducible checks are in the two governance Python scripts.']),
        dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[
            'import json, csv\n','from pathlib import Path\n',f'root = Path({str(ROOT)!r})\n',
            f'run = root / {OUT.relative_to(ROOT).as_posix()!r}\n',
            "summary = json.loads((run / 'input_audit_summary.json').read_text(encoding='utf-8'))\n",'summary']),
        dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[
            f"path = root / 'results/tables/{TASK}_library_count_label_audit_v1.csv'\n",
            "with path.open(encoding='utf-8-sig', newline='') as f:\n    libraries = list(csv.DictReader(f))\n",
            "assert len(libraries) == 18 and len({x['donor_id'] for x in libraries}) == 5\n",
            "[(x['library'], x['GSM'], x['n_total_counts']) for x in libraries]"])
    ])
    write_json(OUT/'input_audit_companion.ipynb',nb)
    log(event='design_sealed',taskbook_sha256=sha(book),gene_keys_query_closure='844/844 both six-patient tables',
        input_count=len(scientific),administrative_files_modified=False,analysis_started=False,
        engineering_note='Final manifest QA Path subscript typo corrected to path join; no scientific computation')
    paths=[p for p in OUT.rglob('*') if p.is_file()]
    paths+=list(tables.glob(f'{TASK}_*_v1.csv'))+[freeze_path,book,report]
    paths += [ROOT/'scripts/governance'/n for n in ('gse147394_input_design_audit.py','gse147394_offline_input_audit.py','gse147394_package_design.py')]
    records=[]
    for p in sorted(set(paths)):
        item=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
        if p.suffix=='.csv': item['data_rows']=len(rows(p))
        records.append(item)
    manifest=tables/f'{TASK}_output_manifest_v1.json'
    write_json(manifest,dict(task=TASK,utc=now(),status='INPUT_AUDIT_COMPLETE_DESIGN_FROZEN',files=records,
        excludes='manifest self-hash; no new scientific comparison'))
    assert all(sha(ROOT/r['path'])==r['sha256'] for r in records)
    print(json.dumps(dict(taskbook_sha256=sha(book),manifest_entries=len(records),
        inputs=len(scientific),all_output_hashes_match=True,design_only=True),indent=2))


if __name__=='__main__':main()
