"""Task transport: immutable source read; new isolated audit outputs only."""
from pathlib import Path
import sys,json,base64,csv,hashlib,shutil
B=Path(__file__).resolve().parents[1];R=B/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
sys.path.insert(0,str(B/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=R
if sys.argv[1]=='launch':
    source=B/'scripts/gse196943_stream_audit_remote.py';compile(source.read_text(encoding='utf-8'),str(source),'exec')
    setpath=B/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/inputs/PROPOSED_SENSITIVITY_SETS.json'
    defpath=B/'results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1/inputs/definition25.csv'
    rulepath=B/'results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1/inputs/RULE_PARAMETERS.json'
    sets0=json.loads(setpath.read_text());rules=json.loads(rulepath.read_text())
    sets={k:sets0[k] for k in ['gamma_full','alpha_full']};sets['definition25']=[x['gene'] for x in csv.DictReader(defpath.open(encoding='utf-8-sig'))];sets['required16']=rules['memory8']+rules['effector4']+rules['cytotoxic4']
    assert {k:len(v) for k,v in sets.items()}==dict(gamma_full=200,alpha_full=97,definition25=25,required16=16)
    cfg=dict(counts='/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943/GSE196943_counts_matrix.txt',sets=sets)
    (R/'receipts/SET_PROVENANCE.json').write_text(json.dumps([dict(path=str(p.relative_to(B)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [setpath,defpath,rulepath]],indent=2))
    shutil.copy2(source,R/'code'/source.name);(R/'code/config.json').write_text(json.dumps(cfg,indent=2))
    payload='root='+repr(REMOTE)+'\ncode='+repr(base64.b64encode(source.read_bytes()).decode())+'\ncfg='+repr(cfg)+'\n'+r'''
from pathlib import Path
import base64,json,subprocess,os,time
r=Path(root);assert not r.exists(),'Audit already exists; inspect instead of relaunch';r.mkdir(parents=True)
(r/'audit.py').write_bytes(base64.b64decode(code));(r/'config.json').write_text(json.dumps(cfg))
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (r/'stdout.log').open('wb') as o,(r/'stderr.log').open('wb') as e:p=subprocess.Popen(['python3',str(r/'audit.py')],stdout=o,stderr=e,start_new_session=True,env=env)
rec=dict(pid=p.pid,root=root,start_epoch=time.time());(r/'LAUNCH.json').write_text(json.dumps(rec));print(json.dumps(rec))
'''
    raw=t.request('ssh02_launch_input_stream_audit',payload);(R/'receipts/REMOTE_LAUNCH.json').write_text(raw);print(raw)
else:
    label=sys.argv[2]
    payload='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
r=Path(root);done=(r/'COMPLETE.json').exists();failed=(r/'FAILURE.json').exists();files=[]
for p in r.iterdir():
 if p.is_file() and (done or failed or p.suffix in ['.json','.log']):
  b=p.read_bytes();files.append(dict(name=p.name,sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(dict(complete=done,failed=failed,files=files)))
'''
    d=json.loads(t.request(label,payload))
    for x in d['files']:
        b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];dest=R/('tables' if x['name'].endswith('.csv') else 'receipts')/x['name'];dest.write_bytes(b)
    print(json.dumps({k:v for k,v in d.items() if k!='files'}));p=R/'receipts/COMPLETE.json';print(p.read_text() if p.exists() else 'NOT_COMPLETE')
