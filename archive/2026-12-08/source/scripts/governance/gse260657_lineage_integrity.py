"""Delivery integrity only; never starts a model or changes review labels."""
import sys,math,shutil
from gse260657_full_lineage01 import ROOT,OUT,QC,rows,read,save,rec,log,csvwrite,sha

def audit():
 before=read(OUT/'input_freeze.json');checks=[]
 for x in before:
  y=rec(ROOT/x['path']);assert x==y,x['path'];checks.append({**y,'pre_post_same':True})
 csvwrite(OUT/'input_integrity_post.csv',checks)
 for x in read(QC/'frozen_inputs.json'):assert rec(ROOT/x['path'])==x,x['path']
 staged=read(OUT/'staging_manifest.json')
 for x in staged:
  p=ROOT/x['binary'];assert sha(p)==x['sha256']
  assert p.stat().st_size==4*x['n_cells']*x['n_features']
 raw={r['blind_id']:r for r in rows(OUT/'blind_marker_counts.csv')};n=0
 for x in staged:
  m=read(OUT/'staged'/f"{x['gsm']}_markers.json")
  for g,arr in m['markers'].items():
   for i,bid in enumerate(m['blind_ids']):assert int(raw[bid][g])==arr[i];n+=1
 mapping=read(OUT/'feature_mapping.json');features=set((OUT/'space_features.txt').read_text(encoding='utf-8-sig').splitlines())
 assert len(features)==27909
 assert all(m['feature'] not in features for m in mapping if m['hla'])
 lk=read(OUT/'annotation_lock.json');assert rec(OUT/'blinded_review_labels_locked.csv')==lk['labels']
 for x in lk['review_inputs']:assert rec(ROOT/x['path'])==x
 assert sha(ROOT/'STATUS.md')==sha(OUT/'STATUS.md.before')
 assert sha(ROOT/'PROJECT_CURRENT.md')==sha(OUT/'PROJECT_CURRENT.md.before')
 repairs=[
  dict(stage='synthetic R preflight',issue='Windows locale could not save JSON at Chinese absolute path',action='relative working-directory paths; original failure logs and code retained',scientific_change=False),
  dict(stage='space guard',issue='unanchored HLA string guard also matched HHLA/SCHLAP',action='anchored guard in v1a; actual 31-row HLA mask unchanged; first attempt stopped before VST/PCA',scientific_change=False),
  dict(stage='space tail',issue='UTF-8 BOM in blind metadata header after PCA/NN already saved',action='tail-only header repair reused completed PCA and NN; original nonzero exit retained',scientific_change=False),
  dict(stage='summary',issue='old-label enum expected PROVISIONAL_CD8_SUPPORTED rather than PANEL_SUPPORTED_PROVISIONAL',action='corrected export enum; assertion stopped before summary output; locked annotation unchanged',scientific_change=False),
  dict(stage='independent R QA',issue='Python True CSV imported as string, not R logical',action='explicit logical parsing; initial setequal assertion failed before QA output',scientific_change=False),
  dict(stage='PNG export',issue='ragg could not write Unicode-path PNG; ggsave device png still resolved to ragg',action='direct grDevices::png cairo export succeeded; v1/v2 render receipts do not prove PNG success; v3 plus actual files controls',scientific_change=False)
 ]
 save(OUT/'technical_repair_closeout.json',dict(repairs=repairs,raw_logs='Original R logs retained; summary/QA/export diagnostics additionally recorded from tool returns.',R_QA_final_exit_code=0))
 for item in repairs:log('technical_repair_closeout',**item)
 save(OUT/'visual_qa.json',dict(status='PASS',reviewer='same assistant',inspected_pngs=3,
  no_visible_clipping=True,heatmap_all67=True,PCA_not_clustering=True,PDF_rendered=True,PDF_separate_visual_inspection=False,
  method='view_image at delivered image resolution; captions and axes inspected'))
 save(OUT/'integrity_audit.json',dict(status='PASS',scientific_inputs=len(checks),prior_QC_inputs=len(read(QC/'frozen_inputs.json')),
  staged_binary_hashes=len(staged),raw_marker_export_values_checked=n,locked_labels_unchanged=True,
  STATUS_unchanged_before_authorized_append=True,PROJECT_CURRENT_unchanged_before_authorized_update=True,
  models_rerun_for_delivery=False,clinical_or_HLA_analysis=False))
 log('delivery_integrity_pass',inputs=len(checks),staging=len(staged),raw_marker_checks=n)
 print(read(OUT/'integrity_audit.json'))

def seal():
 assert read(OUT/'integrity_audit.json')['status']=='PASS'
 assert read(OUT/'independent_export_qa.json')['status']=='PASS'
 assert read(OUT/'visual_qa.json')['status']=='PASS'
 for x in read(OUT/'input_freeze.json'):assert rec(ROOT/x['path'])==x
 report=ROOT/'reports/HUMAN-GSE260657-FULL-TRANSCRIPTOME-LINEAGE-REVIEW-01_completion_v1.md'
 assert report.exists()
 save(OUT/'administrative_update_receipt.json',dict(
  before=[rec(OUT/(f+'.before')) for f in ('PROJECT_CURRENT.md','STATUS.md')],
  after=[rec(ROOT/f) for f in ('PROJECT_CURRENT.md','STATUS.md')],
  scope='Authorized execution completion; PROJECT_CURRENT prepend and STATUS append; not scientific input drift'))
 log('execution_complete',status='RNA LINEAGE REVIEW COMPLETE / NOT READY FOR SYMPTOM COMPARISON / STOPPED',
  no_formal_membership_replacement=True,no_downstream=True)
 shutil.copyfile(OUT/'execution.jsonl',OUT/'execution.jsonl.sealed')
 files=[p for p in OUT.rglob('*') if p.is_file()]
 files+=[report]+list((ROOT/'scripts/governance').glob('gse260657*lineage*.py'))+list((ROOT/'scripts/governance').glob('gse260657*lineage*.R'))
 entries=[rec(p) for p in sorted(set(files))]
 csvwrite(OUT/'output_manifest.csv',entries)
 for x in entries:assert rec(ROOT/x['path'])==x
 save(OUT/'completion_receipt.json',dict(status='COMPLETE / STOPPED / AWAITING CONTROLLER ACCEPTANCE',
  manifest=rec(OUT/'output_manifest.csv'),artifact_count=len(entries),all_manifest_hashes_verified=True,
  sealed_log_equal=sha(OUT/'execution.jsonl')==sha(OUT/'execution.jsonl.sealed'),
  no_further_computation_authorized=True))
 print(read(OUT/'completion_receipt.json'))

if __name__=='__main__':{'audit':audit,'seal':seal}[sys.argv[1]]()
