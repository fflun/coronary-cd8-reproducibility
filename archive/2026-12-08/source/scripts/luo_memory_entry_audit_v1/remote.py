from pathlib import Path
import sys,json,base64,hashlib
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'))
import transport
RUN=ROOT/'results/LUO_MEMORY_ENTRY_AUDIT_v1/run01';transport.RUN=RUN
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/LUO_MEMORY_ENTRY_AUDIT_v1/run01'
CACHE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds'
def reconcile(label):
 d=RUN/'logs'/label;receipt=json.loads((d/'1_receipt.json').read_text())
 err=(d/'1_stderr.log').read_text(errors='replace');b=(d/'1_stdout.log').read_bytes()
 assert receipt['exit_code'] in (3221225477,3221226356) and 'debug1: Exit status 0' in err
 json.loads(b)
 (d/'client_cleanup_reconciliation.json').write_text(json.dumps(dict(local_exit=receipt['exit_code'],remote_exit=0,complete_JSON=True,replayed=False,reason='Windows OpenSSH cleanup crash after complete remote result'),indent=2))
 return b
def request(label,code,timeout=90):
 try:return transport.request(label,code,timeout)
 except RuntimeError:return reconcile(label)
def req(label,code,timeout=90):
 b=request(label,code,timeout);z=json.loads(b);(RUN/(label+'.json')).write_text(json.dumps(z,indent=2),encoding='utf-8');return z
def probe():
 code='root='+repr(REMOTE)+'\ncache='+repr(CACHE)+'\n'+r'''
import os,json,subprocess
from pathlib import Path
r=Path(root);assert not r.exists(), 'Existing run: inspect, never restart'
c=Path(cache);assert c.is_file()
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
rcode=".libPaths(c('/home/data/t130627/R_libs',.libPaths()));library(Matrix);library(jsonlite);library(digest);m<-Matrix(matrix(c(0,2,4,1,0,3),nrow=2),sparse=TRUE);d<-exp(colSums(log1p(m))/nrow(m));stopifnot(all(is.finite(log1p(as.matrix(m[1,,drop=FALSE])/d))));cat(toJSON(list(status='PASS',R=R.version.string,packages=as.list(sapply(c('Matrix','jsonlite','digest'),function(p)as.character(packageVersion(p)))),synthetic_only=TRUE),auto_unbox=TRUE))"
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',rcode],env=e,capture_output=True,text=True,timeout=45)
receipt=dict(status='PREFLIGHT_PASS' if p.returncode==0 else 'PREFLIGHT_FAIL',exit=p.returncode,R=json.loads(p.stdout) if p.returncode==0 else None,stderr=p.stderr,cache=str(c),cache_bytes=c.stat().st_size,load=os.getloadavg(),memory=next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')),resources=dict(threads=1,budget_GiB=4),read_real_object=False)
if p.returncode==0:r.mkdir(parents=True);(r/'preflight.json').write_text(json.dumps(receipt))
print(json.dumps(receipt))
'''
 print(json.dumps(req('ssh01_preflight',code),indent=2))
def export():
 assert json.loads((RUN/'ssh01_preflight.json').read_text())['status']=='PREFLIGHT_PASS'
 files=[(RUN/'ADT_requested_cells.csv','requested.csv'),(ROOT/'scripts/luo_memory_entry_audit_v1/export_ADT.R','export_ADT.R'),(ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/panel_presence.csv','panel_presence.csv')]
 rows=[dict(name=n,data=base64.b64encode(p.read_bytes()).decode(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p,n in files]
 code='root='+repr(REMOTE)+'\ncache='+repr(CACHE)+'\nrows='+repr(rows)+'\n'+r'''
import json,os,base64,hashlib,subprocess
from pathlib import Path
r=Path(root);assert json.loads((r/'preflight.json').read_text())['status']=='PREFLIGHT_PASS';assert not (r/'started.json').exists(),'Already started'
for x in rows:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(r/x['name']).write_bytes(b)
(r/'started.json').write_text(json.dumps(dict(started=True)))
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla',str(r/'export_ADT.R'),root,cache],env=e,capture_output=True,timeout=70)
(r/'stdout.log').write_bytes(p.stdout);(r/'stderr.log').write_bytes(p.stderr);(r/'exit.json').write_text(json.dumps(dict(exit=p.returncode)))
print(json.dumps(dict(exit=p.returncode,stdout=p.stdout.decode(errors='replace'),stderr=p.stderr.decode(errors='replace'),receipt=json.loads((r/'receipt.json').read_text()) if (r/'receipt.json').exists() else None)))
'''
 print(json.dumps(req('ssh02_export',code,90),indent=2))
def collect():
 code='root='+repr(REMOTE)+'\n'+r'''
import json,hashlib,base64
from pathlib import Path
r=Path(root);assert json.loads((r/'exit.json').read_text())['exit']==0
names=['ADT_cells.csv.gz','marker_availability.csv','receipt.json','stdout.log','stderr.log','preflight.json']
files=[]
for n in names:
 b=(r/n).read_bytes();files.append(dict(name=n,sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(dict(files=files)))
'''
 z=json.loads(request('ssh03_collect',code,90));out=RUN/'ADT';out.mkdir(exist_ok=False)
 for item in z['files']:
  b=base64.b64decode(item.pop('data'));assert hashlib.sha256(b).hexdigest()==item['sha256'];(out/item['name']).write_bytes(b)
 (RUN/'ADT_collection_manifest.json').write_text(json.dumps(z,indent=2));print('COLLECTED',len(z['files']))
def reconcile_export():
 z=json.loads(reconcile('ssh02_export'));(RUN/'ssh02_export.json').write_text(json.dumps(z,indent=2));print('REMOTE_EXPORT_COMPLETE; NO_REPLAY')
if __name__=='__main__':globals()[sys.argv[1]]()
