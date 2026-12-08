"""Bounded local retention repair; no scientific computation."""
from pathlib import Path
import sys,json,hashlib,importlib.util,shutil,base64,datetime
R=Path(__file__).resolve().parents[1];D=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3';W=D/'local_retention'
sp=importlib.util.spec_from_file_location('transport',R/'scripts/atlas/HUMAN_GSE253903_feasibility_transport.py');t=importlib.util.module_from_spec(sp);sp.loader.exec_module(t);t.RUN=W;t.REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
targets=['merge_v3/counts.mtx','merge_v3/genes.txt','merge_v3/cells.csv','context/working_annotation.rds','cd8/working_annotation.rds']
if sys.argv[1]=='probe':
 W.mkdir(exist_ok=False)
 for n in ['receipts','objects','before']:(W/n).mkdir()
 for rel in ['MANIFEST.json','reports/RESULTS.md','receipts/COMPLETE.json']:
  p=D/rel;shutil.copy2(p,W/'before'/p.name)
 # Respect an exhausted task-level connection budget; do not reset it in a subdirectory.
 assert not (D/'CONNECTION_STOP.json').exists(),'Task connection budget exhausted'
 payload='rootpath='+repr(t.REMOTE)+'\ntargets='+repr(targets)+'\n'+r'''
from pathlib import Path
import hashlib,json
root=Path(rootpath).resolve();rows=[]
for rel in targets:
 p=(root/rel).resolve();assert p.is_relative_to(root) and p.is_file();before=p.stat()
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 after=p.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
 rows.append(dict(relative_path=rel,remote_path=str(p),bytes=before.st_size,mtime_ns=before.st_mtime_ns,sha256=h))
print(json.dumps(rows))
'''
 rows=json.loads(t.request('ssh01_retention_probe',payload));free=shutil.disk_usage(D).free
 for row in rows:
  existing=D/'remote'/row['relative_path'];present=existing.is_file() and existing.stat().st_size==row['bytes'] and sha(existing)==row['sha256']
  row['local_existing_verified']=present;row['local_path']=str(existing.resolve()) if present else str((W/'objects'/row['relative_path']).resolve())
 missing=sum(x['bytes'] for x in rows if not x['local_existing_verified']);assert free>missing+1024**3,'Insufficient local space'
 save(W/'receipts/INVENTORY.json',dict(time_UTC=t.now(),free_bytes=free,missing_bytes=missing,files=rows));print(json.dumps(dict(free_bytes=free,missing_bytes=missing,files=rows),ensure_ascii=False,indent=2))
elif sys.argv[1]=='download':
 assert not (D/'CONNECTION_STOP.json').exists() and not (W/'CONNECTION_STOP.json').exists(),'Task connection budget exhausted'
 inventory=json.loads((W/'receipts/INVENTORY.json').read_text(encoding='utf-8'));rows=inventory['files'];done=[]
 assert shutil.disk_usage(D).free>inventory['missing_bytes']*3+1024**3
 for number,row in enumerate(rows):
  dest=Path(row['local_path'])
  if dest.is_file():
   assert dest.stat().st_size==row['bytes'] and sha(dest)==row['sha256'],'Existing file mismatch; preserve and inspect'
   done.append(dict(**row,status='EXISTING_LOCAL_VERIFIED_NO_DOWNLOAD'));continue
  dest.parent.mkdir(parents=True,exist_ok=True);partial=dest.with_suffix(dest.suffix+'.partial');receipt=W/'receipts'/('file_'+str(number)+'_chunks.json')
  chunks=json.loads(receipt.read_text(encoding='utf-8')) if receipt.exists() else [];offset=sum(x['bytes'] for x in chunks)
  assert (partial.stat().st_size if partial.exists() else 0)==offset,'Partial/receipt mismatch; preserve for review'
  if offset:
   with partial.open('rb') as f:
    for x in chunks:assert hashlib.sha256(f.read(x['bytes'])).hexdigest()==x['sha256']
  while offset<row['bytes']:
   size=min(8*1024**2,row['bytes']-offset);cfg=dict(path=row['remote_path'],total=row['bytes'],mtime_ns=row['mtime_ns'],offset=offset,size=size)
   payload='cfg='+repr(cfg)+'\n'+r'''
from pathlib import Path
import json,hashlib,base64
p=Path(cfg['path']);s=p.stat();assert s.st_size==cfg['total'] and s.st_mtime_ns==cfg['mtime_ns']
with p.open('rb') as f:f.seek(cfg['offset']);b=f.read(cfg['size'])
assert len(b)==cfg['size'];s=p.stat();assert s.st_size==cfg['total'] and s.st_mtime_ns==cfg['mtime_ns']
print(json.dumps(dict(offset=cfg['offset'],bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode())))
'''
   label='ssh_file'+str(number)+'_chunk'+str(len(chunks)).zfill(4)
   try:r=json.loads(t.request(label,payload))
   except Exception:
    if (W/'CONNECTION_STOP.json').exists() and not (D/'CONNECTION_STOP.json').exists():shutil.copy2(W/'CONNECTION_STOP.json',D/'CONNECTION_STOP.json')
    save(W/'receipts/BLOCKED.json',dict(time_UTC=t.now(),file=row['relative_path'],remote=row['remote_path'],expected_bytes=row['bytes'],verified_partial_bytes=offset,reason='See original transport stdout/stderr and retry/stop receipt',completed=done));raise
   b=base64.b64decode(r.pop('data'));assert r['offset']==offset and r['bytes']==size and hashlib.sha256(b).hexdigest()==r['sha256']
   with partial.open('ab') as f:f.write(b)
   chunks.append(r);save(receipt,chunks);offset+=size
   save(W/'receipts/PROGRESS.json',dict(time_UTC=t.now(),file=row['relative_path'],verified_bytes=offset,total_bytes=row['bytes'],completed_files=len(done)))
  localsha=sha(partial);assert partial.stat().st_size==row['bytes'] and localsha==row['sha256'],'Destination SHA mismatch; preserve partial'
  assert not dest.exists();partial.rename(dest);done.append(dict(**row,status='DOWNLOADED_SIZE_SHA256_VERIFIED',local_sha256=localsha,completed_UTC=t.now()))
  save(W/'receipts/FILES_COMPLETED.json',done);print('FILE_VERIFIED '+row['relative_path'],flush=True)
 save(W/'receipts/COMPLETE.json',dict(status='ALL_FIVE_NECESSARY_OBJECTS_LOCALLY_VERIFIED',time_UTC=t.now(),files=done,new_download_bytes=inventory['missing_bytes'],new_download_files=3,reused_files=2,scientific_runs=0))
 print('LOCAL_RETENTION_COMPLETE',flush=True)
elif sys.argv[1]=='finish':
 complete=json.loads((W/'receipts/COMPLETE.json').read_text(encoding='utf-8'));assert complete['status']=='ALL_FIVE_NECESSARY_OBJECTS_LOCALLY_VERIFIED'
 for x in complete['files']:
  p=Path(x['local_path']);assert p.is_file() and p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
 baseline=json.loads((W/'before/MANIFEST.json').read_text(encoding='utf-8'));unchanged=[]
 for x in baseline:
  p=D/x['path'];assert sha(p)==x['sha256'],'Previous artifact changed before delivery update: '+x['path'];unchanged.append(x['path'])
 report=D/'reports/RESULTS.md';old=report.read_text(encoding='utf-8');assert '新矩阵仅存R3服务器目录' in old
 updated=old.replace('新矩阵仅存R3服务器目录，原counts和R2矩阵未覆盖。','本轮新矩阵及context/CD8新RDS现已补齐完整本地副本，大小与源/目的SHA-256全部一致；genes/cells复用已核验本地文件，未重复下载。原counts和R2矩阵未覆盖。详见文末本地留存回执。')
 text='\n\n## 本地留存补齐（仅传输，不重算）\n\n'
 text+='已核验5项必要复现文件全部在本地：新下载3项共608,574,483字节；genes.txt和cells.csv两项此前完整，直接复用。下载前本地可用空间231,994,933,248字节。文件按8MiB分块校验，完成后逐文件比对远端预检SHA-256、实际大小与本地完整SHA-256；无科学对象读取/重算。\n\n'
 text+='|文件|实际字节数|本地完整副本|SHA-256|\n|---|---:|---|---|\n'
 for x in complete['files']:
  p=Path(x['local_path']);rel=p.relative_to(D).as_posix();text+='|'+x['relative_path']+'|'+str(x['bytes'])+'|[本地文件](../'+rel+')|`'+x['sha256']+'`|\n'
 text+='\n[完整交付位置与校验回执](../local_retention/receipts/COMPLETE.json)。本地对象均为本轮修正后产物；不重复下载原始输入。此前“仅服务器”记载已更正，报告与清单旧版保存在local_retention/before。科学结论、成员判读、AB/DE/GSEA未运行的状态均不变。\n'
 report.write_text(updated+text,encoding='utf-8')
 save(W/'receipts/DELIVERY_UPDATE.json',dict(time_UTC=t.now(),previous_R3_artifacts_checked=len(unchanged),all_previous_artifacts_verified_before_update=True,only_existing_scientific_report_changed='reports/RESULTS.md',report_before_sha256=sha(W/'before/RESULTS.md'),report_after_sha256=sha(report),scientific_computation_runs=0,root_project_status_changed=False))
 shutil.copy2(Path(__file__),D/'code'/Path(__file__).name)
 manifest=[dict(path=str(p.relative_to(D)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(D.rglob('*')) if p.is_file() and p!=D/'MANIFEST.json']
 save(D/'MANIFEST.json',manifest)
 assert all(sha(D/x['path'])==x['sha256'] for x in manifest)
 print(json.dumps(dict(status='LOCAL_DELIVERY_COMPLETE',verified_files=5,new_download_bytes=complete['new_download_bytes'],previous_artifacts_verified=len(unchanged),manifest_files=len(manifest),scientific_runs=0)))
