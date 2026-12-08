from bootstrap import *
import csv,base64
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=RUN
core=list(csv.DictReader((ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv').open(encoding='utf-8-sig')))
keys={}
for r in core:keys.setdefault(r['gsm'],[]).append(r['cell_key'].split('__',1)[1])
payload='keys='+repr(keys)+'\n'+r'''
import json,hashlib,gzip,io,zipfile,time
from pathlib import Path
source=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/input/GSE253903')
dest=Path('/home/data/t130627/coronary_Tcell/atlas/results/GSE253903_C2_STAGE_B_20261208_v1/run01/input_recovery/attempt02')
dest.mkdir(parents=True,exist_ok=True)
# Same stdlib reader on synthetic sparse integer input before any real count read.
synthetic='%%MatrixMarket matrix coordinate integer general\n2 3 2\n1 2 4\n2 3 8\n'
assert [(int(a),int(c)) for a,b,c in (l.split() for l in synthetic.splitlines()[2:]) if int(b)==2]==[(1,4)]
manifest=[]
with zipfile.ZipFile(dest/'frozen_core_original_features.zip','a',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
 for gsm,bcs in keys.items():
  fs=list(source.glob(gsm+'_*.gz'));assert len(fs)==3, [p.name for p in fs]
  files={('matrix' if '_matrix.' in p.name else 'barcodes' if '_barcodes.' in p.name else 'features'):p for p in fs}
  for p in fs:
   with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
   manifest.append(dict(file=p.name,bytes=p.stat().st_size,sha256=h))
  if gsm+'/barcodes.tsv' in z.namelist():continue
  ft=gzip.decompress(files['features'].read_bytes());allbc=gzip.decompress(files['barcodes'].read_bytes()).decode().splitlines();loc={b:i+1 for i,b in enumerate(allbc)}
  assert len(loc)==len(allbc) and set(bcs)<=set(loc)
  remap={loc[b]:i+1 for i,b in enumerate(bcs)};rows=[]
  with gzip.open(files['matrix'],'rt') as f:
   header=f.readline();assert 'integer' in header
   line=f.readline()
   while line.startswith('%'):line=f.readline()
   nr,nc,nnz=map(int,line.split());assert nr==len(ft.splitlines()) and nc==len(allbc)
   observed=0
   for line in f:
    a,b,c=map(int,line.split());observed+=1;assert c>=0
    if b in remap:rows.append(f'{a} {remap[b]} {c}\n')
   assert observed==nnz
  mat='%%MatrixMarket matrix coordinate integer general\n'+f'{nr} {len(bcs)} {len(rows)}\n'+''.join(rows)
  z.writestr(gsm+'/matrix.mtx',mat);z.writestr(gsm+'/features.tsv',ft);z.writestr(gsm+'/barcodes.tsv','\n'.join(bcs)+'\n')
  print('RECOVERED '+gsm+' '+str(len(bcs)),flush=True)
p=dest/'frozen_core_original_features.zip'
with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
r=dict(pass_=True,archive=str(p),bytes=p.stat().st_size,sha256=h,cells=sum(map(len,keys.values())),source_manifest=manifest,synthetic_stdlib_reader_pass=True,scientific_mapping_started=False)
(dest/'recovery_receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
# The prior 55s command deadline interrupted a healthy remote program, not SSH transport.
# Resume only missing sample members in its closed ZIP; no automatic relaunch on failure.
start=now();p=subprocess.run(t.SSH,input=payload.encode(),capture_output=True,timeout=240)
(RUN/'logs/core_recovery_resume.stdout').write_bytes(p.stdout);(RUN/'logs/core_recovery_resume.stderr').write_bytes(p.stderr)
dump(RUN/'core_recovery_resume_execution.json',dict(start=start,end=now(),exit=p.returncode,timeout=False,protocol='SSH',stage='REMOTE_EXEC',command='ssh frozen core recovery only',automatic_retry=False))
assert p.returncode==0
out=p.stdout.decode();r=json.loads(out.splitlines()[-1]);dump(RUN/'input_recovery_receipt.json',r)
expected={v['file']:v for v in json.loads((ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/resume01/remote/manual_input01/input_manifest.json').read_text())}
assert len(r['source_manifest'])==36 and all(v['sha256']==expected[v['file']]['sha256'] and v['bytes']==expected[v['file']]['bytes'] for v in r['source_manifest'])
print('FROZEN CORE RECOVERY VERIFIED',r['bytes'],r['sha256'],flush=True)
