import HUMAN_GSE246315_paired_replication_control_v1a as c
import base64,json,sys,shutil
def freeze():
 rows=c.check_inputs()
 paths=[c.ROOT/f'reports/tasks/{c.TASK}_QL_order_erratum_v1a.md',c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1a.R',c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_control_v1a.py',c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_resume_v1a.py']
 c.put(c.RUN/'v1a_authorization_and_freeze.json',dict(at=c.now(),authorization='批准仅勘误QL检验的截取顺序，通过合成预检后继续原任务，其余冻结内容不变。',original_inputs=rows,amendment=[dict(path=str(p.relative_to(c.ROOT)),bytes=p.stat().st_size,sha256=c.sha(p)) for p in paths]))
 c.t.log('V1A_ERRATUM_FROZEN',original_inputs=len(rows),change='Full official QL test followed immediately by fixed853 extraction; BH n853 unchanged')
 print('V1A FROZEN',len(rows))
def env():
 f=c.load(c.RUN/'v1a_authorization_and_freeze.json')
 for x in f['amendment']:assert c.sha(c.ROOT/x['path'])==x['sha256']
 c.check_inputs();script=c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1a.R'
 cfg=dict(root=c.REMOTE,script=script.name,data=base64.b64encode(script.read_bytes()).decode(),sha=c.sha(script))
 payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,base64,hashlib,shutil
from pathlib import Path
r=Path(cfg['root']);assert not (r/'analysis').exists();assert not (r/'input').exists();assert not (r/'M0/receipt.json').exists()
assert 'subset_QL_equivalence' in (r/'M0.stderr').read_text()
available=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
assert available>4*1024*1024 and os.getloadavg()[0]<os.cpu_count()-2
a=r/'preflight_attempt2';a.mkdir()
for n in ['M0.stdout','M0.stderr','environment_repaired.json','HUMAN_GSE246315_paired_replication_v1.R']:shutil.copy2(r/n,a/n)
b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha'];s=r/cfg['script'];assert not s.exists();s.write_bytes(b)
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla',str(s),str(r),'M0'],capture_output=True,env=e,timeout=40)
(r/'M0_v1a.stdout').write_bytes(p.stdout);(r/'M0_v1a.stderr').write_bytes(p.stderr)
reply=dict(exit=p.returncode,host=os.uname().nodename,available_KiB=available,load=os.getloadavg(),script_sha256=cfg['sha'],stdout=p.stdout.decode(),stderr=p.stderr.decode(),receipt=json.loads((r/'M0/receipt.json').read_text()) if (r/'M0/receipt.json').exists() else None)
(r/'environment_v1a.json').write_text(json.dumps(reply,indent=2));print(json.dumps(reply))
'''
 r=json.loads(c.t.request('ssh01e_v1a_environment',payload));c.put(c.RUN/'environment_v1a.json',r);print(json.dumps(r,indent=2));assert r['exit']==0 and r['receipt']['status']=='ACTUAL_ENVIRONMENT_PASS'
 c.t.log('V1A_SYNTHETIC_M0_PASS',real_expression_read=False)
if __name__=='__main__':{'freeze':freeze,'env':env}[sys.argv[1]]()
