"""Bounded author metadata/export availability check. No expression or classification."""
from pathlib import Path
import json, hashlib, datetime, sys, urllib.request, urllib.error, shutil, csv

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_AUTHOR_CELL_LABEL_QC_RECONCILIATION_01_v1'
OLD=ROOT/'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1'
REPO='https://api.github.com/repos/BjorkegrenLab/scRNAseq-HCP/'
URLS={
 'readme.txt':'https://raw.githubusercontent.com/BjorkegrenLab/scRNAseq-HCP/1f47f21f7c7b54eb5d8deb6058e57fc7adc144c7/README.md',
 'branches.json':REPO+'branches?per_page=100',
 'tags.json':REPO+'tags?per_page=100',
 'releases.json':REPO+'releases?per_page=100',
}
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def load(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,x):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: json.dump(x,f,ensure_ascii=False,indent=2); f.write('\n')
def rec(p):
 p=Path(p); return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def log(**kw):
 with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps({'time':now(),**kw},ensure_ascii=False)+'\n')
def prepare():
 OUT.mkdir(parents=True,exist_ok=False); (OUT/'sources').mkdir()
 paths=[OLD/x for x in ['cell_lineage_review.csv','summary.json','patient_coverage.csv','output_manifest.json']]
 paths += [ROOT/'STATUS.md',ROOT/'PROJECT_CURRENT.md',ROOT/'reports/tasks/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_design_v1.md']
 save(OUT/'protected_before.json',[rec(p) for p in paths])
 log(event='prepared',scope='Author final QC and label availability; no expression; old resolved inventory reused',network_policy='One initial attempt; temporary failure needs separate logged retry after >=60s; identity/access failures stop')
def fetch(name):
 assert name in URLS; dest=OUT/'sources'/name; assert not dest.exists()
 url=URLS[name]; start=now()
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'GSE260657 author metadata audit','Accept':'application/vnd.github+json' if name.endswith('.json') else 'text/plain'})
  with urllib.request.urlopen(req,timeout=30) as r:
   b=r.read(2_000_001); assert len(b)<=2_000_000,'Metadata size cap'
   assert b'recaptcha' not in b.lower(),'ACCESS_CHALLENGE'
   dest.write_bytes(b)
   log(event='fetch_success',start=start,end=now(),url=url,http_status=r.status,exit_code=0,content_type=r.headers.get('Content-Type'),pagination_link=r.headers.get('Link'),artifact=rec(dest))
   print(name,len(b))
 except Exception as e:
  log(event='fetch_failure',start=start,end=now(),url=url,exit_code=1,exception_type=type(e).__name__,error=str(e),auto_retry=False)
  raise
def reconcile_missing():
 # Missing author outcomes remain explicit NA; this does not simulate a join.
 src=list(csv.DictReader((OLD/'cell_lineage_review.csv').open(encoding='utf-8-sig',newline='')))
 assert len(src)==456 and len({x['review_id'] for x in src})==456
 fields=['review_id','gsm','patient','cell','plate','existing_review_label','author_final_qc','author_cell_type','author_cluster','comparison_status','reason']
 with (OUT/'456_author_correspondence_unresolved.csv').open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
  for r in src:
   w.writerow({**{k:r[k] for k in ['review_id','gsm','patient','cell','plate']},'existing_review_label':r['new_review_label'],
    'author_final_qc':'NA','author_cell_type':'NA','author_cluster':'NA','comparison_status':'NOT_EVALUABLE_AUTHOR_CELL_EXPORT_UNAVAILABLE',
    'reason':'Source cell identity exists; author final QC/label key table not obtained. Missing is not QC failure or non-T label.'})
 log(event='metadata_correspondence_table',rows=456,labels_unchanged=True,author_outcomes='NA',expression_read=False,classification_run=False)
def seal():
 before=load(OUT/'protected_before.json'); after=[dict(rec(ROOT/r['path']),unchanged=rec(ROOT/r['path'])==r) for r in before]
 assert all(r['unchanged'] for r in after); save(OUT/'protected_after.json',after)
 log(event='completed',protected=len(after),no_expression=True,no_reclassification=True,no_hla=True,no_symptom_statistics=True)
 shutil.copy2(OUT/'execution.jsonl',OUT/'execution.jsonl.sealed')
 files=[p for p in OUT.rglob('*') if p.is_file() and p.name!='output_manifest.json']+[Path(__file__).resolve(),ROOT/'reports/HUMAN-GSE260657-AUTHOR-CELL-LABEL-QC-RECONCILIATION-01_completion_v1.md']
 manifest=[rec(p) for p in sorted(files)]; save(OUT/'output_manifest.json',manifest)
 assert all(rec(ROOT/r['path'])==r for r in manifest); print('SEALED',len(manifest),'files; protected',len(after))
if __name__=='__main__':
 if sys.argv[1]=='fetch': fetch(sys.argv[2])
 else: {'prepare':prepare,'reconcile-missing':reconcile_missing,'seal':seal}[sys.argv[1]]()
