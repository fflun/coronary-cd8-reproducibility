"""New task lock; no project/reference RDS reads or previous analysis reruns."""
import json,hashlib,datetime,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
if __name__=='__main__':
 task=ROOT/'reports/tasks/HUMAN-CD8-STATE-REFERENCE-01_executor_task_v1.md';fp=ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_input_freeze_v1.json'
 assert task.stat().st_size==14433 and sha(task)=='dade9a8effb955cf482ccbd08fed9b053ee866403c2ea71f41c3b660b8c5feb7'
 assert fp.stat().st_size==16942 and sha(fp)=='2924c52e7442f15db24e813e9d7a4c47906dc671702340fabd4c9b99fdc036b3'
 f=json.loads(fp.read_text(encoding='utf-8'));assert len(f['inputs'])==53
 for x in f['inputs']:
  p=Path(x['path']);assert p.is_file() and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path']
 assert not RUN.exists(),'Existing run must be reviewed before any restart'
 RUN.mkdir(parents=True)
 for name in ['logs','sources','A','B','tables','rendered_source_pages']:(RUN/name).mkdir()
 save(RUN/'input_pre.json',dict(time=now(),inputs=f['inputs'],taskbook_sha256=sha(task),input_freeze_sha256=sha(fp)))
 save(RUN/'logs/start_receipt.json',dict(pid=os.getpid(),time=now(),script_sha256=sha(__file__),inputs_verified=53,project_RDS_reads=0,reference_RDS_reads=0,query_mapping=False,old_analyses_rerun=False,status='LOCAL_LOCK_COMPLETE'))
 print(json.dumps(dict(pid=os.getpid(),verified_inputs=53,run=str(RUN),script_sha256=sha(__file__)),ensure_ascii=True))
