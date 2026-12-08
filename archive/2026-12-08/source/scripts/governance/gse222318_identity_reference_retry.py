from pathlib import Path
import sys,json,time,datetime,hashlib,urllib.request,urllib.parse,shutil,re,subprocess
root=Path(sys.argv[1]);rec=root/'receipts';first=json.loads((rec/'REFERENCE_CACHE.json').read_text());assert first['old_process_stopped'] and first['retry_budget_remaining']==1
stop_time=datetime.datetime.fromisoformat(first['time_UTC']).timestamp();delay=max(0,60-(time.time()-stop_time))
print('Wait before the only server retry:',delay,flush=True);time.sleep(delay)
assert not (rec/'REFERENCE_CACHE_RETRY.json').exists()
cache=root/'public_reference_cache/bucket/celldex/monaco_immune/2024-02-26';src=root/'sources/MONACO_attempt1.partial';out=root/'sources/MONACO_attempt2.partial';target=cache/'assays/0/array.h5';assert not out.exists() and not target.exists()
old=cache/'assays/0/file23f715104966ca'
if old.exists():old.rename(root/'sources/MONACO_attempt1_original.partial')
url='https://gypsum.artifactdb.com/file/'+urllib.parse.quote('celldex/monaco_immune/2024-02-26/assays/0/array.h5',safe='')
n=src.stat().st_size;record={'attempt':2,'url':url,'start_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'resume_requested_from':n,'no_further_retry':True}
try:
 request=urllib.request.Request(url,headers={'Range':f'bytes={n}-'})
 started=time.monotonic();window=started;wb=0
 with urllib.request.urlopen(request,timeout=45)as response:
  record['HTTP_status']=response.status;record['Content_Range']=response.headers.get('Content-Range')
  if response.status==206:
   match=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',record['Content_Range'] or '')
   assert match and int(match[1])==n and int(match[3])==24050007,'Invalid range response'
   shutil.copy2(src,out);mode='ab';record['range_honored']=True
  elif response.status==200:
   mode='xb';record['range_honored']=False
  else:raise RuntimeError(f'Unexpected HTTP {response.status}')
  with out.open(mode)as f:
   while True:
    b=response.read1(65536)
    if not b:break
    f.write(b);wb+=len(b)
    elapsed=time.monotonic()-started
    if f.tell()>24050007:raise RuntimeError('Oversized reference')
    if elapsed>600:raise TimeoutError('Only retry exceeded 600 second total limit')
    if time.monotonic()-window>=120:
     if wb/(time.monotonic()-window)<1024:raise TimeoutError('Only retry remained below 1KB/s over 120 seconds')
     window=time.monotonic();wb=0
 record['bytes']=out.stat().st_size;record['md5']=hashlib.md5(out.read_bytes()).hexdigest();record['sha256']=hashlib.sha256(out.read_bytes()).hexdigest()
 assert record['bytes']==24050007 and record['md5']=='387ad77c59a41da5129af7653d469b97','Publisher checksum mismatch'
 out.rename(target)
 rcode='.libPaths(c("'+str(root/'private_R_library')+'",.libPaths()));gypsum::saveVersion("celldex","monaco_immune","2024-02-26",cache="'+str(root/'public_reference_cache')+'",overwrite=FALSE,concurrent=1)'
 with (root/'logs/REFERENCE_RETRY_FINISH.stdout').open('xb')as stdout,(root/'logs/REFERENCE_RETRY_FINISH.stderr').open('xb')as stderr:
  p=subprocess.run(['Rscript','-e',rcode],stdout=stdout,stderr=stderr,timeout=180)
 assert p.returncode==0,'Official remaining-file cache completion failed; no retry'
 record['status']='PUBLIC_REFERENCE_CACHE_PASS'
except Exception as e:record.update(status='REFERENCE_RETRY_FAILED_STOP',error=str(e),partial_bytes=out.stat().st_size if out.exists()else 0)
record['end_UTC']=datetime.datetime.now(datetime.timezone.utc).isoformat();(rec/'REFERENCE_CACHE_RETRY.json').write_text(json.dumps(record,indent=2));print(json.dumps(record),flush=True)
if record['status']!='PUBLIC_REFERENCE_CACHE_PASS':raise SystemExit(1)
