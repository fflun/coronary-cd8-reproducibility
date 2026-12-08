"""Transfer only the verified official software archive to the authorized task-private server directory."""
from pathlib import Path
import subprocess,hashlib,json,datetime,shlex,time
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1'
SRC=Path('C:/Users/CYZ20/Downloads/cellranger-5.0.1.tar')
assert not (OUT/'receipts/CONNECTION_STOP.json').exists()
expected='8b9d217c160d52902ebcde8608765119'
assert hashlib.file_digest(SRC.open('rb'),'md5').hexdigest()==expected
receiver="""from pathlib import Path
import sys,hashlib,json,os,time
p=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01/software/packages')
p.mkdir(parents=True,exist_ok=True)
f=p/'cellranger-5.0.1.tar.gz.partial'; final=p/'cellranger-5.0.1.tar.gz'
assert not final.exists() and not f.exists(), 'Existing transfer: inspect rather than repeat'
h=hashlib.md5();sha=hashlib.sha256();n=0
with f.open('xb') as out:
 while True:
  b=sys.stdin.buffer.read(8*1024*1024)
  if not b:break
  out.write(b);h.update(b);sha.update(b);n+=len(b)
 out.flush();os.fsync(out.fileno())
r=dict(bytes=n,md5=h.hexdigest(),sha256=sha.hexdigest(),expected_md5='8b9d217c160d52902ebcde8608765119')
r['pass']=n==1001366437 and r['md5']==r['expected_md5']
if r['pass']:f.rename(final)
r['path']=str(final if r['pass'] else f)
(p/'TRANSFER_RECEIPT.json').write_text(json.dumps(r,indent=2))
print(json.dumps(r));sys.exit(0 if r['pass'] else 3)
"""
argv=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -c '+shlex.quote(receiver)]
folder=OUT/'logs/SOFTWARE_TRANSFER_05';folder.mkdir(exist_ok=False)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
for attempt in (1,2):
 start=now();timeout=False
 with SRC.open('rb') as inp,(folder/f'attempt{attempt}.stdout').open('xb') as stdout,(folder/f'attempt{attempt}.stderr').open('xb') as stderr:
  p=subprocess.Popen(argv,stdin=inp,stdout=stdout,stderr=stderr)
  try:rc=p.wait(timeout=1800)
  except subprocess.TimeoutExpired:p.kill();p.wait();rc=None;timeout=True
 err=(folder/f'attempt{attempt}.stderr').read_text(errors='replace')
 stage='REMOTE_EXEC' if 'Sending command:' in err else 'AUTH' if 'Authenticated to ' in err else 'TRANSPORT'
 record=dict(start=start,end=now(),target='t130627@biotrainee.cn:8061',source=str(SRC),action='exclusive task-private software archive upload',attempt=attempt,exit_code=rc,timeout=timeout,stage=stage)
 (folder/f'attempt{attempt}.json').write_text(json.dumps(record,indent=2))
 print(json.dumps(record),flush=True)
 if rc==0:
  result=json.loads((folder/f'attempt{attempt}.stdout').read_text())
  (OUT/'receipts/SOFTWARE_TRANSFER_05.json').write_text(json.dumps(result,indent=2))
  print(json.dumps(result),flush=True);break
 hard=any(x in err for x in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'])
 transient=timeout or any(x in err.lower() for x in ['could not resolve hostname','connection closed','connection reset','connection timed out','maxstartups'])
 if stage=='REMOTE_EXEC' or hard or not transient or attempt==2:
  record['uncertain_remote_outcome']=stage=='REMOTE_EXEC'
  (OUT/'receipts/CONNECTION_STOP.json').write_text(json.dumps(record,indent=2));raise RuntimeError('STOP: inspect outcome before any recovery')
 print('Transient failure before remote execution: waiting 60 seconds for sole retry.',flush=True);time.sleep(60)
