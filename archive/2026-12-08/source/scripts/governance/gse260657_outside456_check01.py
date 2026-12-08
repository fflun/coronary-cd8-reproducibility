"""One bounded outside review. Reuses exports only. No model or outcome access."""
import csv,json,hashlib,sys,datetime,shutil,math,statistics
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'results/HUMAN_GSE260657_FULL_TRANSCRIPTOME_LINEAGE_REVIEW_01_v1'
OUT=ROOT/'results/HUMAN_GSE260657_OUTSIDE456_OMISSION_CHECK_01_v1'
OLD=ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
SCOPE=ROOT/'reports/tasks/HUMAN-GSE260657-OUTSIDE456-OMISSION-CHECK-01_execution_scope_v1.md'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def writecsv(p,r):
 r=list(r)
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def rec(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def log(event,**kw):
 with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
CORE='CD3D CD3E CD3G TRAC TRBC1 TRBC2'.split()
AUX='CD247 LCK ZAP70 TRAT1 LAT CD2 CD5 CD6 BCL11B'.split()
def route(r):
 vals=[float(r[g]) for g in CORE+AUX+['CD8A','CD8B']]
 assert all(math.isfinite(x) and x>=0 for x in vals)
 t=sum(float(r[g])>0 for g in CORE);a=sum(float(r[g])>0 for g in AUX);cd=float(r['CD8A'])>0 or float(r['CD8B'])>0
 if cd and (t>=1 or a>=2):return 'CD8_WITH_T_EVIDENCE'
 if not cd and t>=3:return 'T_WITHOUT_CD8_DETECTION'
 return 'NOT_INDIVIDUALLY_ADJUDICATED'
def prepare():
 OUT.mkdir(exist_ok=True);assert not (OUT/'input_freeze.json').exists()
 test={g:0 for g in CORE+AUX+['CD8A','CD8B']}
 assert route(test)=='NOT_INDIVIDUALLY_ADJUDICATED'
 assert route(test|{'CD8B':1,'CD3E':1})=='CD8_WITH_T_EVIDENCE'
 assert route(test|{'CD8A':1,'LCK':1,'CD2':1})=='CD8_WITH_T_EVIDENCE'
 assert route(test|{'CD3D':1,'CD3E':1,'TRAC':1})=='T_WITHOUT_CD8_DETECTION'
 for x in rows(P/'output_manifest.csv'):assert rec(ROOT/x['path'])==x or (rec(ROOT/x['path'])['sha256']==x['sha256'] and rec(ROOT/x['path'])['bytes']==int(x['bytes']))
 save(OUT/'environment_preflight.json',dict(status='PASS',python=sys.version,stdlib_only=True,synthetic_route_tests=4,threads=1,new_expression_read=False))
 inputs=[SCOPE,Path(__file__),P/'output_manifest.csv',P/'completion_receipt.json']
 inputs +=[P/n for n in ['blind_marker_counts.csv','blind_marker_logexpression.csv','blind_cells.csv','all_cell_evidence_cards.csv','gamma_delta_variable_context.csv','marker_same_gene_distributions.csv','neighbors_index.csv','blinded_review_labels_locked.csv','identity_key_do_not_review.json','old456_new_review_comparison.csv','outside_review_proposals.csv','patient_coverage.csv','programs.json']]
 inputs+=sorted((OLD/'cell_calls').glob('*.json'))
 save(OUT/'input_freeze.json',[rec(p) for p in inputs]);
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(ROOT/n,OUT/(n+'.before'))
 raw=rows(P/'blind_marker_counts.csv');m={r['blind_id']:r for r in rows(P/'blind_marker_logexpression.csv')};meta={r['blind_id']:r for r in rows(P/'blind_cells.csv')}
 old={r['blind_id'] for r in rows(P/'blinded_review_labels_locked.csv')};cards={r['blind_id']:r for r in rows(P/'all_cell_evidence_cards.csv')}
 gd={r['blind_id']:r for r in rows(P/'gamma_delta_variable_context.csv')};programs=read(P/'programs.json')
 assert len(raw)==7690 and len(old)==456
 routes=[];queue=[]
 for r in raw:
  bid=r['blind_id']
  if bid in old:continue
  rt=route(r);d=dict(blind_id=bid,route=rt,CD8A_reads=r['CD8A'],CD8B_reads=r['CD8B'],core_detected=sum(float(r[g])>0 for g in CORE),aux_detected=sum(float(r[g])>0 for g in AUX));routes.append(d)
  if rt!='NOT_INDIVIDUALLY_ADJUDICATED':queue.append(d)
 assert len(routes)==7234 and len({r['blind_id'] for r in routes})==7234
 writecsv(OUT/'outside7234_route_table.csv',routes);writecsv(OUT/'review_queue.csv',queue)
 writecsv(OUT/'review_queue_full_cards.csv',[dict(route=q['route'],**cards[q['blind_id']],gamma_variable=gd[q['blind_id']]['variable_counts']) for q in queue])
 with (OUT/'review_queue_compact.txt').open('x',encoding='utf-8') as f:
  for q in queue:
   b=q['blind_id'];r=m[b];parts=[]
   for role,gs in programs.items():
    gs=gs if role in ['T_core','CD8_CD4','gamma_delta'] else sorted(gs,key=lambda g:float(r[g]),reverse=True)[:4]
    parts.append(role+':'+','.join(f'{g}={float(r[g]):.1f}' for g in gs))
   f.write(b+' '+q['route']+' '+meta[b]['plate']+' n='+meta[b]['detected_endogenous_features']+' '+';'.join(parts)+'\n')
 save(OUT/'routing_summary.json',dict(outside=7234,routes=dict(Counter(r['route'] for r in routes)),queue=len(queue),clinical_or_patient_fields_in_review=False))
 log('prepared',**read(OUT/'routing_summary.json'));print(read(OUT/'routing_summary.json'))
if __name__=='__main__':prepare()
