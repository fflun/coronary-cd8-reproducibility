"""Reuse the project's logged, bounded SSH transport."""
from pathlib import Path
import base64
import datetime
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/LUO_GSE155512_CD8_v1/B'
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN.parent
BASE = '/home/data/t130627/coronary_Tcell/atlas'
DEST = BASE+'/results/LUO_GSE155512_CD8_v1/B'
HEADER = f"from pathlib import Path\nimport os,json,subprocess,hashlib,shutil,base64,gzip\nb=Path({BASE!r});d=Path({DEST!r})\n"

def call(label, code, timeout=120):
    return json.loads(transport.request(label,HEADER+code,timeout))

def main():
    mode = sys.argv[1]
    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    if mode == 'launch':
        assert not (RUN/'launch.json').exists()
        files = {name:base64.b64encode((RUN/name).read_bytes()).decode() for name in ['config.json','author_GSE155512.R','evidence_methods.R']}
        files.update({name:base64.b64encode((RUN/name).read_bytes()).decode() for name in ['pipeline.R','worker.py']})
        result = call('launch_'+stamp,f'files={files!r}\n'+'''
assert not d.exists(), 'existing task must be reconciled'
available=int(next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')).split()[1])*1024
assert available>55*1024**3 and os.getloadavg()[0]<os.cpu_count()-8, 'resource budget unavailable'
d.mkdir(parents=True)
for name,value in files.items():(d/name).write_bytes(base64.b64decode(value))
(d/'task_library').symlink_to(b/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library',target_is_directory=True)
env=os.environ.copy();env['R_LIBS_USER']='/home/data/t130627/R_libs'
env['RETICULATE_PYTHON']=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
process=subprocess.Popen(['python3','worker.py'],cwd=d,env=env,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
receipt=dict(pid=process.pid,directory=str(d),phase='synthetic subset and paired UMAP preflight then 187-cell CD8 fit')
(d/'launch.json').write_text(json.dumps(receipt));print(json.dumps(receipt))
''')
        (RUN/'launch.json').write_text(json.dumps(result,indent=2))
        print(result)
    elif mode == 'status':
        result = call('status_'+stamp,'''
out={}
for file in list(d.glob('*_exit.json'))+list(d.glob('*done.json')):
 out[file.name]=json.loads(file.read_text())
for name in ['preflight.json','download_complete.json','worker_finished.json','DOWNLOAD_STOP.json']:
 if (d/name).exists():out[name]=json.loads((d/name).read_text())
for file in d.glob('*.log'):out[file.name]=file.read_text(errors='replace')[-1800:]
out['downloads']={file.name:file.stat().st_size for file in (d/'inputs').glob('*')} if (d/'inputs').exists() else {}
print(json.dumps(out))
''')
        (RUN/('status_'+stamp+'.json')).write_text(json.dumps(result,indent=2))
        for key,value in result.items():
            if key=='preflight.json':value=dict(status=value.get('status'),real_input_read=value.get('real_input_read'))
            print(key,json.dumps(value) if not key.endswith('.log') else value[-800:])
    elif mode == 'collect':
        result = call('collect_'+stamp,'''
assert (d/'worker_finished.json').exists(), 'compute incomplete'
out={}
files=[f for f in d.iterdir() if f.is_file() and f.suffix!='.rds']+list((d/'inputs').glob('*.json'))+list((d/'preflight_evidence').glob('*.json'))
for f in files:
 value=f.read_bytes();out[str(f.relative_to(d))]=dict(sha256=hashlib.sha256(value).hexdigest(),data=base64.b64encode(gzip.compress(value,3)).decode())
print(json.dumps(out))
''',180)
        exports = RUN/'exports'
        for name,entry in result.items():
            value = gzip.decompress(base64.b64decode(entry['data']))
            path = exports/name;path.parent.mkdir(parents=True,exist_ok=True)
            import hashlib
            assert hashlib.sha256(value).hexdigest()==entry['sha256']
            path.write_bytes(value)
        (RUN/'collection.json').write_text(json.dumps({name:entry['sha256'] for name,entry in result.items()},indent=2))
        print('Collected',len(result),'verified files')

if __name__=='__main__':
    main()
