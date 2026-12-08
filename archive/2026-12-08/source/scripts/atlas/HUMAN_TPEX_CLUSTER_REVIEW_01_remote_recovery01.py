"""Launch once / query-only / collect existing small files. No automatic restart."""
import json,base64,sys,hashlib
from pathlib import Path
import HUMAN_TPEX_CLUSTER_REVIEW_01_transport as tr
ROOT,RUN=tr.ROOT,tr.RUN
REMOTE=tr.REMOTE+'/resume01'
def encode(p):return base64.b64encode(Path(p).read_bytes()).decode()
mode=sys.argv[1]
if mode=='launch':
    assert not (RUN/'logs/remote_launch').exists()
    conf=json.loads((RUN/'input_config.json').read_text())
    files={'reader.R':encode(ROOT/'scripts/atlas/HUMAN_TPEX_CLUSTER_REVIEW_01_reader_recovery01.R'),
      'supervisor.py':encode(ROOT/'scripts/atlas/HUMAN_TPEX_CLUSTER_REVIEW_01_remote_supervisor_recovery01.py'),
      'expected_barcodes_clusters.csv':encode(RUN/'canonical/expected_barcodes_clusters.csv'),
      'genes.txt':base64.b64encode(('\n'.join(conf['fixed_genes'])+'\n').encode()).decode()}
    payload='''import json,base64,subprocess,os\nfrom pathlib import Path\nrun=Path(%r)\nfiles=json.loads(%r)\nrun.mkdir(parents=True,exist_ok=False)\nfor n,v in files.items():\n with (run/n).open('xb') as f:f.write(base64.b64decode(v))\nwith (run/'supervisor_stdout.log').open('xb') as so,(run/'supervisor_stderr.log').open('xb') as se:\n p=subprocess.Popen(['python3',str(run/'supervisor.py')],cwd=run,stdout=so,stderr=se,start_new_session=True)\nprint(json.dumps({'remote_run':str(run),'supervisor_pid':p.pid,'launch':'STARTED_ONCE'}))\n'''%(REMOTE,json.dumps(files))
    out=tr.request('remote_launch',payload);d=json.loads(out);tr.save(RUN/'logs/remote_launch_receipt.json',d);print(out.decode())
elif mode=='query':
    label=sys.argv[2]
    payload='''import json,os\nfrom pathlib import Path\nr=Path(%r)\nd={'remote_run':str(r),'exists':r.exists(),'files':[p.name for p in r.iterdir()] if r.exists() else []}\nfor n in ['reader_start_receipt.json','reader_exit_receipt.json','RDS_post.json']:\n if (r/n).exists():d[n]=json.loads((r/n).read_text())\nfor n in ['reader_stdout.log','reader_stderr.log','supervisor_stderr.log']:\n if (r/n).exists():d[n]=(r/n).read_text()[-6000:]\nprint(json.dumps(d))\n'''%REMOTE
    out=tr.request(label,payload);tr.save(RUN/'logs'/f'{label}_result.json',json.loads(out));print(out.decode())
elif mode=='collect':
    payload='''import json,base64,hashlib\nfrom pathlib import Path\nr=Path(%r)\nassert (r/'reader_exit_receipt.json').exists(),'RUNNING_OR_UNSEALED_QUERY_ONLY'\nfor p in sorted(r.iterdir()):\n if p.is_file():\n  b=p.read_bytes();print(json.dumps({'name':p.name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'data':base64.b64encode(b).decode()}),flush=True)\n'''%REMOTE
    out=tr.request('remote_collect',payload)
    dest=RUN/'canonical/collected';dest.mkdir(exist_ok=False);items=[]
    for line in out.splitlines():
        d=json.loads(line);assert Path(d['name']).name==d['name'];b=base64.b64decode(d.pop('data'))
        assert len(b)==d['bytes'] and hashlib.sha256(b).hexdigest()==d['sha256']
        with (dest/d['name']).open('xb') as f:f.write(b)
        items.append(d)
    tr.save(RUN/'canonical/canonical_readout_manifest.json',dict(remote=REMOTE,files=items,readRDS='See reader log and receipt; no rerun on transfer'))
    print('COLLECTED',len(items))
