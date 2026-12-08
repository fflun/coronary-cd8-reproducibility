"""Seal authorized Phase C-D outputs. No expression analysis."""
from pathlib import Path
import hashlib, json, shutil
from datetime import datetime, timezone
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
B='HUMAN-GSE253903-CD8-ENTRY-STATE-01';P=B+'_PhaseCD_'
RUN=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_cd_run01'
TAB=ROOT/'results/tables';LOG=ROOT/('logs/'+P+'execution.log')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf-8')
lock=json.loads((RUN/'method_freeze.json').read_text(encoding='utf-8'))
for a in lock['inputs']:
    f=ROOT/a['path'];assert f.stat().st_size==a['bytes'] and sha(f)==a['sha256'],str(f)
for a in lock['parent_artifacts']:assert sha(ROOT/a['path'])==a['sha256'],a['path']
receipt=json.loads((RUN/'execution_receipt.json').read_text(encoding='utf-8'))
checks=pd.read_csv(TAB/(P+'independent_readback_qc.csv'))
assert (checks.status=='PASS').all()
summary=json.loads((RUN/'numerical_summary.json').read_text(encoding='utf-8'))
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
    before=RUN/('pre_'+name);after=ROOT/name
    admin.append(dict(path=name,pre_sha256=sha(before),post_sha256=sha(after),changed=sha(before)!=sha(after),role='ADMINISTRATIVE_VERSION_NOT_SCIENTIFIC_INPUT'))
js(RUN/'administrative_version_record.json',admin)
js(RUN/'report_delivery_receipt.json',dict(
    report_markdown_complete=True,scientific_pngs_visually_checked=8,pdf_same_figure_exports=8,
    report_app_build='PASS_AUTHORED_BOUNDARY_COMPILED',
    report_app_browser_QA='NOT_COMPLETED_BROWSER_CONNECTION_ERROR',
    browser_attempt=dict(url='http://127.0.0.1:8776/',result='ERR_CONNECTION_RESET; generated data:error page blocked by Browser Use URL policy',
       followup='same URL getTab returned Tab not found in browser 1',local_server_log='GET / HTTP/1.1 200',
       bypass_attempts=0,alternative_hosting=False),
    RDS_reads=0,RDS_writes=0,SSH_attempts=0,scientific_stop_reason=None,
    full_cell_RNA_exports=True,average_marker_table_substitution=False,
    reviewed_by='CONTROLLER_SAME_TURN_WITH_SEPARATE_ARITHMETIC_IMPLEMENTATION_NOT_INDEPENDENT_REVIEWER'))
freeze=dict(version='GSE253903_PhaseCD_exploratory_reviewed_v1',
    status='COMPLETE_WITH_LIMITATIONS / EXPLORATORY_LAYER_REVIEWED / CLOSED_FOR_AUTHORIZED_SCOPE',
    frozen_utc=datetime.now(timezone.utc).isoformat(),
    scope='PRESPECIFIED_EXPLORATORY_RNA_PROGRAM_AND_PATTERN_LAYER_NOT_TARGET_IDENTITY',
    entry=dict(core=2698,extended=4088,boundary=617,unchanged=True),
    cluster_counts={'0':946,'1':708,'2':404,'3':303,'4':241,'5':76,'6':20},
    layers=summary['layers'],Tpex_final_list='NOT_DEFINED',TCF7_PDCD1_TOX_observations=4,
    C6='Mixed_CD8_mural_RNA_unresolved / HOLD_BIOLOGICAL_INTERPRETATION',
    candidate_definition_scope='THIS_COHORT_ONLY_NOT_EQUAL_TO_CORONARY_127',
    method_taskbook_sha256=lock['method_taskbook_sha256'],
    identity_certified=False,disease_inference_authorized=False,pseudobulk_authorized=False,
    Mouse_authorized=False,new_stage_started=False,
    limitations=['Naive/Tcm and ordinary memory alternatives unresolved',
      'Selection-associated marker confirmation is not independent identity evidence',
      'GSM within-source quantiles influence candidate rates; patient links not verified',
      'Source concentration remains; memory score correlates with depth',
      'Nested extended medians are not an equivalence test',
      'Tpex RNA co-detection is neither proof nor absence test',
      'Web preview visual QA unavailable; static scientific PNGs inspected'],
    receipt=receipt,
    artifacts=[])
for name in ['core_cell_scores_and_layers.csv.gz','extended_cell_program_scores.csv.gz','CD8_state_atlas.csv','candidate_by_source.csv','source_aware_interpretation.csv']:
    f=TAB/(P+name);freeze['artifacts'].append(dict(path=f.relative_to(ROOT).as_posix(),bytes=f.stat().st_size,sha256=sha(f)))
freeze_path=TAB/(P+'reviewed_exploratory_v1_freeze.json')
assert not freeze_path.exists();js(freeze_path,freeze)
with LOG.open('a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' CONTROLLER READBACK: 28/28 formula/membership/aggregation/image checks; 8 PNG visually inspected; no scientific rerun\n')
    f.write(datetime.now(timezone.utc).isoformat()+' REPORT APP: compiled; local IAB ERR_CONNECTION_RESET, same-URL tab lookup unavailable; no browser bypass or alternate hosting; static report/tables/figures complete\n')
    f.write(datetime.now(timezone.utc).isoformat()+' CONTROLLER CLOSE: COMPLETE_WITH_LIMITATIONS / EXPLORATORY_LAYER_REVIEWED; PROJECT_CURRENT/STATUS updated with administrative pre/post snapshots; no new phase started\n')
sealed=Path(str(LOG)+'.sealed');assert not sealed.exists();shutil.copy2(LOG,sealed)
paths=set()
for parent,pat in [(TAB,P+'*'),(ROOT/'results/figures',P+'*'),(ROOT/'reports',P+'*'),(ROOT/'scripts/atlas','HUMAN_GSE253903_PhaseCD*.py')]:
    paths.update(x for x in parent.glob(pat) if x.is_file())
paths.update(x for x in RUN.rglob('*') if x.is_file())
paths.update([LOG,sealed,ROOT/('reports/tasks/'+B+'_PhaseCD_method_lock_v1.md')])
app=ROOT/'reports/HUMAN-GSE253903-PhaseCD-report-app'
paths.update(x for x in (app/'dist').glob('*') if x.is_file())
paths.update([app/'src/data.json',app/'src/content/report/ReportContent.jsx'])
rows=[]
for p in sorted(paths):
    rows.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),
       role='DELIVERY_OR_EVIDENCE_NOT_FROZEN_RDS'))
manifest=TAB/(P+'output_manifest.json');assert not manifest.exists()
js(manifest,dict(status='SEALED_EXECUTION_AND_CONTROLLER_REVIEW_PACKAGE',created_at_utc=datetime.now(timezone.utc).isoformat(),
    artifact_count=len(rows),artifacts=rows,manifest_self_excluded=True,old_scientific_inputs_unchanged=True))
for a in rows:
    p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
assert sha(LOG)==sha(sealed)
print(json.dumps(dict(status=freeze['status'],manifest_artifacts=len(rows),
    manifest_sha256=sha(manifest),freeze_sha256=sha(freeze_path),
    method_sha256=lock['method_taskbook_sha256'],
    scientific_tables=len(list(TAB.glob(P+'*.csv*'))),scientific_figures_png=8,reports=5,
    scientific_processes_running=False,local_readonly_report_server_only=True),indent=2))
