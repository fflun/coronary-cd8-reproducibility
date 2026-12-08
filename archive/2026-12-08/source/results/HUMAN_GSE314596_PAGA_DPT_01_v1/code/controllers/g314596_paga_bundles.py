"""Transport completed outputs in bounded verified chunks; preserve server originals."""
from pathlib import Path
import sys,json,base64,hashlib,tarfile
from g314596_paga_control import W,REMOTE,t,put,sha,progress
action=sys.argv[1];tag=sys.argv[2]
if action=='pack':
    payload='root='+repr(REMOTE)+'\ntag='+repr(tag)+'\n'+r'''
from pathlib import Path
import json,tarfile,hashlib,time
r=Path(root);a=r/'analysis';o=r/'delivery_bundles';o.mkdir(exist_ok=True)
if tag=='common':
 assert (a/'receipt.json').exists() and json.loads((a/'receipt.json').read_text())['qc_fail']==0
 assert json.loads((a/'exit.json').read_text())['exit']==0
 files=[p for p in a.iterdir() if p.is_file() and p.suffix!='.h5ad']
 files += [p for k in [15,30] for p in (a/f'k{k}').iterdir() if p.is_file() and p.suffix!='.h5ad']
else:
 k,rt=tag.split('_');d=a/k/rt
 assert json.loads((d/'plot_receipt.json').read_text())['complete']
 files=[p for p in d.iterdir() if p.is_file()]
dest=o/(tag+'.tar.gz');receipt=o/(tag+'.json')
assert not dest.exists() and not receipt.exists(),'Do not overwrite bundle'
with tarfile.open(dest,'w:gz',compresslevel=3) as tf:
 for p in sorted(files):tf.add(p,arcname=str(p.relative_to(a)),recursive=False)
with dest.open('rb') as h:hs=hashlib.file_digest(h,'sha256').hexdigest()
rec=dict(tag=tag,bytes=dest.stat().st_size,sha256=hs,files=len(files),path=str(dest),time=time.time());receipt.write_text(json.dumps(rec));print(json.dumps(rec))
'''
    z=json.loads(t.request('pack_'+tag,payload));put(W/'receipts'/('bundle_'+tag+'.json'),z);print(z)
elif action=='get':
    rec=json.loads((W/'receipts'/('bundle_'+tag+'.json')).read_text());o=W/'bundles';o.mkdir(exist_ok=True);parts=o/(tag+'_parts');parts.mkdir(exist_ok=True)
    size=8*1024*1024
    for i,start in enumerate(range(0,rec['bytes'],size)):
        dest=parts/f'{i:04d}.bin';receipt=parts/f'{i:04d}.json'
        if dest.exists():
            check=json.loads(receipt.read_text());assert sha(dest)==check['sha256'];continue
        payload='path='+repr(rec['path'])+'\nstart='+str(start)+'\nsize='+str(size)+'\n'+r'''
import json,base64,hashlib
with open(path,'rb') as h:h.seek(start);b=h.read(size)
print(json.dumps(dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode())))
'''
        z=json.loads(t.request('get_'+tag+'_'+str(i),payload));b=base64.b64decode(z.pop('data'));assert hashlib.sha256(b).hexdigest()==z['sha256'];dest.write_bytes(b);put(receipt,z);print(tag,'CHUNK',i,flush=True)
    target=o/(tag+'.tar.gz')
    if not target.exists():
        with target.open('xb') as out:
            for p in sorted(parts.glob('*.bin')):out.write(p.read_bytes())
    assert sha(target)==rec['sha256']
    base=(W/'remote/analysis').resolve()
    with tarfile.open(target,'r:gz') as tf:
        for member in tf.getmembers():
            dest=(base/member.name).resolve();assert dest.is_relative_to(base) and member.isfile()
            b=tf.extractfile(member).read();dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():assert dest.read_bytes()==b,'Existing artifact mismatch: '+str(dest)
            else:dest.write_bytes(b)
    progress('完整图表包已取回并校验 '+tag+'，文件 '+str(rec['files']));print('VERIFIED',tag,rec['files'])
else:raise ValueError(action)
