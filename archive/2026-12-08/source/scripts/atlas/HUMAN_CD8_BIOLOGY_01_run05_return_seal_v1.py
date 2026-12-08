"""Seal local transport return only. No SSH, RDS, numerical main or retries."""
from pathlib import Path
import json,hashlib
ROOT=Path(__file__).resolve().parents[2];PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight'
def sha(p):
    assert p.suffix.lower()!='.rds'
    return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def record(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
pre=json.loads((PRE/'authorization_input_pre.json').read_text(encoding='utf-8'));post=[]
for x in pre:
    p=ROOT/x['path'];assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes']
    post.append(dict(x,post_sha256=sha(p),unchanged=True))
save(PRE/'authorization_input_pre_post.json',post)
status=dict(status='RETURN / TRANSPORT CONNECTION CONFLICT',local_authority_inputs_unchanged=18,local_parse_and_API='PASS',remote_parallel_equivalence='NOT_EXECUTED_OR_NO_RECEIPT',remote_staging_state='UNKNOWN_AFTER_CONNECTION_CLOSE',implementation_lock='NOT_CREATED',run05_launcher_invoked=False,RDS_reads=0,RDS_hashes=0,real_scientific_result='NOT_EXECUTED',further_SSH_attempts_stopped=True)
save(PRE/'return_status.json',status)
(PRE/'return_execution.sealed.log').write_text(json.dumps(status,indent=2)+'\n',encoding='utf-8')
files=sorted(p for p in PRE.rglob('*') if p.is_file())+sorted((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_run05_*'))+[ROOT/'reports/HUMAN-CD8-BIOLOGY-01_run05_executor_evidence_v1.md']
records=[record(p) for p in files];assert len(records)==len({r['path'] for r in records})
save(PRE/'return_manifest.json',records)
save(PRE/'return_seal.json',dict(manifest=record(PRE/'return_manifest.json'),registered_files=len(records),status=status['status'],self_referential_exclusions=['return_manifest.json','return_seal.json']))
print(json.dumps(status));print('manifest_sha256='+sha(PRE/'return_manifest.json'))
