"""Lock new IR1 inputs and paths without opening expression or membership values."""
import json,hashlib,datetime,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
if __name__=='__main__':
 task=ROOT/'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_executor_task_v1.md'
 fp=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_input_freeze_v1.json'
 assert task.stat().st_size==11402 and sha(task)=='a263a77571c9a5f82c5aaef78e9d877cb10e301ea26cba79fb5a0c5ff32ab986'
 assert sha(fp)=='98552a2d5e3edcf2b039915f8a2e477c6b735896786953e6a616a1a32ab28a87'
 freeze=json.loads(fp.read_text(encoding='utf-8'));assert len(freeze['inputs'])==189
 for row in freeze['inputs']:
  p=ROOT/row['relative_path'];assert p.is_file() and p.stat().st_size==row['bytes'] and sha(p)==row['sha256'],row['relative_path']
 assert not RUN.exists(),'Existing run requires checkpoint review, not overwrite'
 RUN.mkdir()
 for n in ['logs','staging','preflight','canonical','summaries','pairs','tables','figures']: (RUN/n).mkdir()
 save(RUN/'input_pre.json',dict(time=now(),inputs=freeze['inputs'],taskbook_sha256=sha(task),freeze_sha256=sha(fp)))
 save(RUN/'logs/local_lock_receipt.json',dict(pid=os.getpid(),time=now(),inputs_verified=189,project_RDS_reads=0,membership_values_read=False,script_sha256=sha(__file__),status='LOCAL_INPUT_LOCK_COMPLETE'))
 print(json.dumps(dict(pid=os.getpid(),inputs=189,status='LOCAL_INPUT_LOCK_COMPLETE',freeze_other_fields={k:v for k,v in freeze.items() if k!='inputs'}),ensure_ascii=True))
