from pathlib import Path
import sys,time,json,subprocess,datetime,os
root=Path(sys.argv[1]);receipts=root/'receipts'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
try:
 while not (receipts/'REFERENCE_CACHE_RETRY.json').exists():
  stat=Path('/proc/2381371/stat')
  if not stat.exists() or stat.read_text().split()[2]=='Z':raise RuntimeError('Existing reference process ended without receipt; inspect before continuing')
  time.sleep(10)
 assert json.loads((receipts/'REFERENCE_CACHE_RETRY.json').read_text())['status']=='PUBLIC_REFERENCE_CACHE_PASS','Reference download failed; no automatic retry'
 stages=[('IDENTITY_REFERENCE_VALIDATE_01','gse222318_identity_reference_validate_v2.R','ENVIRONMENT_REFERENCE_PASS.json'),('IDENTITY_RNA_01','gse222318_identity_rna.R','RNA_IDENTITY_COMPLETE.json'),('IDENTITY_TCR_01','gse222318_identity_tcr.R','TCR_COMPLETE.json')]
 for label,entry,done in stages:
  assert not (receipts/(label+'_STARTED.json')).exists(),'Existing scientific stage: inspect, do not rerun'
  with (root/'logs'/(label+'.stdout')).open('xb')as out,(root/'logs'/(label+'.stderr')).open('xb')as err:
   p=subprocess.Popen(['Rscript',str(root/'code'/entry),str(root)],cwd=root,stdin=subprocess.DEVNULL,stdout=out,stderr=err)
   (receipts/(label+'_STARTED.json')).write_text(json.dumps({'pid':p.pid,'stage':label,'entry':entry,'start_UTC':now()}))
   print(label,'STARTED',p.pid,flush=True);rc=p.wait()
  (receipts/(label+'_EXIT.json')).write_text(json.dumps({'exit_code':rc,'end_UTC':now()}))
  assert rc==0,f'{label} failed exit {rc}; inspect logs, no automatic retry'
  record=json.loads((receipts/done).read_text());assert record['status']=='PASS'
  print(label,'COMPLETE',json.dumps(record),flush=True)
 (receipts/'PIPELINE_RESUME_COMPLETE.json').write_text(json.dumps({'status':'PASS','end_UTC':now()}))
except Exception as e:
 (receipts/'PIPELINE_RESUME_STOP.json').write_text(json.dumps({'status':'STOP','error':str(e),'time_UTC':now()}));raise
