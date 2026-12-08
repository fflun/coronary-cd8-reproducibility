"""Controller verification and design freeze only; no expression or clinical tests."""
import csv, json, hashlib, collections, datetime, shutil, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
PARENT=ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
OUT=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_design_v1'
TASK='HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01'
OLD='HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,obj):
 with p.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def record(p):return dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p))
def verify():
 OUT.mkdir(exist_ok=False)
 for name in ('PROJECT_CURRENT.md','STATUS.md'):shutil.copyfile(ROOT/name,OUT/(name+'.before'))
 man=load(PARENT/'output_manifest.json');bad=[]
 for r in man['files']:
  p=ROOT/r['path']
  if not p.exists() or p.stat().st_size!=r['bytes'] or sha(p)!=r['sha256']:bad.append(r['path'])
 assert not bad,bad
 checks=[];core=rows(ROOT/f'results/tables/{OLD}_CD8_core_v1.csv')
 ext=rows(ROOT/f'results/tables/{OLD}_CD8_extended_v1.csv');boundary=rows(ROOT/f'results/tables/{OLD}_CD8_boundary_v1.csv')
 sets=[]
 for title,rr in [('core',core),('extended',ext),('boundary',boundary)]:
  ss={r['canonical_cell_key'] for r in rr};assert len(ss)==len(rr);sets.append(ss)
 assert sets[0]<=sets[1] and not(sets[1]&sets[2])
 coverage={r['sample']:r for r in rows(ROOT/f'results/tables/{OLD}_patient_coverage_v1.csv') if r['layer']=='core'}
 clinic={r['sample']:r for r in rows(ROOT/'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/patient_sample_cd8_coverage.csv')}
 eligible=[];by=collections.defaultdict(collections.Counter)
 for r in core:by[r['sample']][r['old_state']]+=1
 for i in range(1,13):
  name=f'Sample{i}';c=by[name];v=coverage[name];meta=clinic[name]
  assert sum(c.values())==int(v['n'])
  for st in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']:assert c[st]==int(v[st])
  assert v['GSM']==meta['GSM'] and v['author_clinical_group']==meta['clinical_group']
  comp=load(PARENT/f'remote_final/outputs/{name}/complete.json')
  assert comp['model_evaluable'] and comp['seed']==20261015+i
  assert comp['coverage'][0]['n']==sum(c.values())
  eligible.append(dict(sample=name,GSM=v['GSM'],author_clinical_group=v['author_clinical_group'],n_core=sum(c.values()),n_memory=c['MEMORY_ONLY'],n_cytotoxic=c['CYTOTOXIC_ONLY'],primary_ge5=min(c['MEMORY_ONLY'],c['CYTOTOXIC_ONLY'])>=5,sensitivity_ge3=min(c['MEMORY_ONLY'],c['CYTOTOXIC_ONLY'])>=3,Sample4_diagnostic_caveat=name=='Sample4',patient_basis='paper 12 patients / 12 libraries; individual bridge incomplete'))
 for cutoff,field,expected in [(5,'primary_ge5',(5,5)),(3,'sensitivity_ge3',(6,5))]:
  cnt=collections.Counter(r['author_clinical_group'] for r in eligible if r[field]);assert (cnt['symptomatic'],cnt['asymptomatic'])==expected
 with (OUT/'frozen_patient_eligibility.csv').open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(eligible[0]));w.writeheader();w.writerows(eligible)
 protected=load(PARENT/'summary/input_post.json')['files'];assert all(sha(ROOT/r['path'])==r['sha256'] for r in protected)
 save(OUT/'entry_acceptance_checks.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),parent_manifest_files=len(man['files']),mismatches=bad,protected_input_files=len(protected),core=len(core),extended=len(ext),boundary=len(boundary),core_states=dict(collections.Counter(r['old_state'] for r in core)),unique_and_nested=True,patient_coverage_recomputed_from_cell_list=True,clinical_labels_crosschecked=True,raw_expression_read=False,clinical_tests_run=False,model_rerun=False))
 print(json.dumps(load(OUT/'entry_acceptance_checks.json'),ensure_ascii=False))
def freeze():
 assert load(OUT/'entry_acceptance_checks.json')['mismatches']==[]
 inputs=[PARENT/'output_manifest.json',PARENT/'execution_freeze.json',PARENT/'summary/input_post.json',PARENT/'input_pre.json',PARENT/'summary/summary.json',PARENT/'summary/depth_and_boundary_summary.json',PARENT/'environment_preflight.json',ROOT/f'reports/tasks/{OLD}_executor_task_v1.md',ROOT/f'reports/{OLD}_executor_evidence_v1.md',ROOT/'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/patient_sample_cd8_coverage.csv',ROOT/'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/article_relevant_paragraphs.txt',ROOT/'results/HUMAN_GSE309462_MINIMAL_CD8_COVERAGE_01_v1/patient_cd8_state_coverage.csv']
 inputs.extend((ROOT/'results/tables').glob(OLD+'_*_v1.csv'))
 for i in range(1,13):
  inputs.extend([PARENT/f'remote_final/outputs/Sample{i}/cell_entry_evidence.csv',PARENT/f'remote_final/outputs/Sample{i}/complete.json'])
 taskbook=ROOT/f'reports/tasks/{TASK}_executor_task_v1.md'
 save(OUT/'freeze_record.json',dict(task=TASK,status='DESIGN FROZEN / NOT EXECUTED',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),taskbook=record(taskbook),inputs=[record(p) for p in sorted(set(inputs))],eligibility=record(OUT/'frozen_patient_eligibility.csv'),source_archives='12 canonical source hashes inherited from frozen parent input_pre.json; reverify at execution M0',authorization='Design only. Future explicit execution authorization required.',no_expression_read=True,no_new_clinical_tests=True))
 for name in ('PROJECT_CURRENT.md','STATUS.md'):shutil.copyfile(ROOT/name,OUT/(name+'.completion_snapshot'))
 files=[p for p in OUT.iterdir() if p.is_file()]+[taskbook,ROOT/f'reports/{OLD}_controller_acceptance_v1.md',Path(__file__)]
 save(OUT/'output_manifest.json',{'files':[record(p) for p in files],'administrative_files':'Point-in-time snapshots; STATUS must remain unchanged this review/design turn'})
 assert sha(OUT/'STATUS.md.before')==sha(ROOT/'STATUS.md')
 print(json.dumps({'taskbook_sha256':sha(taskbook),'files':len(files),'status':'DESIGN FROZEN / NOT EXECUTED'}))
if __name__=='__main__':{'verify':verify,'freeze':freeze}[sys.argv[1]]()
