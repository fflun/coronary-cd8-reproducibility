import json,hashlib,csv,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01'
T=ROOT/'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01';F=ROOT/'results/figures/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
cfg=json.loads((RUN/'config.json').read_text(encoding='utf-8'))
original={
 'stem_related':'Tcf7 Sell Il7r Ccr7'.split(),
 'cytotoxic':'Prf1 Gzmb Gzmk Tigit Ifng Nkg7'.split(),
 'exhaustion':'Havcr2 Lag3 Pdcd1 Ctla4 Tigit Cd160 Tox'.split(),
 'proliferation':'Aurka Bub1 Ccnb1 Ccnd1 Ccne1 Dek E2f1 Fen1 Foxm1 H2afz Hmgb2 Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mki67 Mybl2 Pcna Plk1 Top2a Tyms Zwint'.split()}
with (T/'program_gene_source_mapping.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=['program','thesis_symbol','human_object_symbol','source','mapping_note']);w.writeheader()
 for prog,genes in original.items():
  assert [g.upper() for g in genes]==cfg['programs'][prog]
  for g,h in zip(genes,cfg['programs'][prog]):w.writerow(dict(program=prog,thesis_symbol=g,human_object_symbol=h,source='Luo thesis Table2.10 PDF32-33',mapping_note='Exact human row symbol in frozen catalog; H2AFZ retained; no extra alias row added'))
old=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')); rows=[]
for x in old:
 h=sha(Path(x['path']));rows.append(dict(path=x['path'],pre=x['sha256'],post=h,administrative=x['administrative'],same=h==x['sha256']))
 assert x['administrative'] or h==x['sha256']
(RUN/'input_post_integrity.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
rc=json.loads((RUN/'collect01_result.json').read_text());assert json.loads(rc['exit.json'])['exit_code']==0 and not rc['processes']
for x in rc['manifest']:
 p=RUN/'remote'/x['name'];assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes']
assert sha(RUN/'config.json')==sha(RUN/'remote/config.json')
assert sha(ROOT/'scripts/atlas/HUMAN_CD8_LUO_run.R')==sha(RUN/'remote/run.R')
ann=list(csv.DictReader((T/'Luo_state_annotation_layer_v1.csv').open(encoding='utf-8')))
assert len(ann)==15 and sum(int(x['cells']) for x in ann)==16323 and all(x['membership_changed']=='False' for x in ann)
receipt=dict(status='EXECUTION_COMPLETE_AWAITING_ORCHESTRATOR_REVIEW',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),science_runs=1,remote_files_verified=len(rc['manifest']),frozen_nonadministrative_inputs_unchanged=True,administrative_updates_logged=True,visual_QA='4 PNG inspected; corresponding PDFs exported',execution_notes='execution_notes.md')
(RUN/'completion.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
files=list(RUN.rglob('*'))+list(T.glob('*'))+list(F.glob('*'))+list((ROOT/'scripts/atlas').glob('HUMAN_CD8_LUO_*.*'))+[ROOT/'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_executor_evidence.md']
dest=T/'output_manifest.csv'
with dest.open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
 for p in sorted(set(files)):
  if p.is_file() and p!=dest and '__pycache__' not in str(p):w.writerow(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
records=list(csv.DictReader(dest.open(encoding='utf-8-sig')))
assert all((ROOT/x['path']).stat().st_size==int(x['bytes']) and sha(ROOT/x['path'])==x['sha256'] for x in records)
print(json.dumps(dict(**receipt,output_files_verified=len(records)),ensure_ascii=False))
