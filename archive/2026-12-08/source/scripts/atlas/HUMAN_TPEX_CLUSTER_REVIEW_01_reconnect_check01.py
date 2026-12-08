"""Read-only reconnect to the existing run; no reader or analysis launch."""
import json
import hashlib
from HUMAN_TPEX_CLUSTER_REVIEW_01_transport import RUN, request, save

payload = r'''
import os,json,subprocess
from pathlib import Path
run=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01')
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,stat=,pcpu=,rss=,args='],text=True)
result={'hostname':os.uname().nodename,'uid':os.getuid(),'run_exists':run.is_dir(),'related_processes':[s for s in ps.splitlines() if 'HUMAN_TPEX_CLUSTER_REVIEW_01' in s or s.strip().split()[0] in ['1780080','1780081']], 'files':[]}
if run.is_dir():
 result['files']=[{'path':str(p.relative_to(run)),'bytes':p.stat().st_size} for p in sorted(run.rglob('*')) if p.is_file()]
 for name in ['reader_exit_receipt.json','reader_stderr.log']:
  hits=list(run.rglob(name))
  result[name]=[{'path':str(p.relative_to(run)),'text':p.read_text()} for p in hits]
print(json.dumps(result))
'''
if __name__ == '__main__':
    manifest=json.loads((RUN/'canonical/canonical_readout_manifest.json').read_text(encoding='utf-8'))
    checks=[]
    for row in manifest['files']:
        p=RUN/'canonical/collected'/row['name']
        checks.append({'name':row['name'],'intact':p.is_file() and p.stat().st_size==row['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']})
    assert all(x['intact'] for x in checks)
    result=json.loads(request('reconnect_check01',payload))
    result['local_collected_checks']=checks
    result['new_readRDS']=0
    result['analysis_launched']=False
    save(RUN/'logs/reconnect_check01_result.json',result)
    print(json.dumps(result,ensure_ascii=False))
