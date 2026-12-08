"""Bounded sequential SSH transport; never imports or retries scientific jobs."""
import sys,json,time,subprocess,datetime,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
SSH=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,o):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
def request(label,payload):
    directory=RUN/'logs'/label;directory.mkdir(exist_ok=False)
    start=time.monotonic()
    for attempt in range(1,4):
        t=time.monotonic();utc=now();timeout=False
        try:
            p=subprocess.run(SSH,input=payload.encode(),capture_output=True,timeout=min(180,900-(t-start)))
            so,se,code=p.stdout,p.stderr,p.returncode
        except subprocess.TimeoutExpired as e:so,se,code=e.stdout or b'',e.stderr or b'',None;timeout=True
        with (directory/f'attempt{attempt}_stdout.bin').open('xb') as f:f.write(so)
        with (directory/f'attempt{attempt}_stderr_vvv.log').open('xb') as f:f.write(se)
        st=se.decode('utf-8',errors='replace')
        stage='REMOTE_EXEC' if 'Sending command:' in st else 'AUTHENTICATED' if 'Authenticated to ' in st else 'KEX' if 'SSH2_MSG_KEXINIT' in st else 'TCP' if 'Connection established' in st else 'UNKNOWN'
        save(directory/f'attempt{attempt}_receipt.json',dict(start=utc,end=now(),elapsed=time.monotonic()-t,attempt=attempt,argv=SSH,ssh_exit=code,timeout=timeout,last_confirmed_stage=stage,payload_sha256=hashlib.sha256(payload.encode()).hexdigest()))
        print(label,'attempt',attempt,'exit',code,'stage',stage,flush=True)
        if code==0:return so
        hard=any(x in st for x in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Permission denied','Host key verification failed'])
        transient=timeout or any(x.lower() in st.lower() for x in ['connection closed','connection reset','connection timed out','MaxStartups'])
        if hard or stage=='REMOTE_EXEC' or not transient or attempt==3:raise RuntimeError(f'{label}: STOP ssh exit {code}; {stage}')
        delay=60 if attempt==1 else 180
        if time.monotonic()-start+delay+12>900:raise RuntimeError('SSH budget exhausted')
        before=time.monotonic();time.sleep(delay)
        save(directory/f'attempt{attempt}_backoff.json',dict(requested_seconds=delay,actual_seconds=time.monotonic()-before))
    raise RuntimeError('budget exhausted')
PREFLIGHT=r'''
import os,json,hashlib,shutil,subprocess
from pathlib import Path
p=Path('/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds')
run=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01')
d={'RDS_exists':p.is_file(),'run_exists':run.exists(),'Rscript':shutil.which('Rscript'),'uid':os.getuid(),'hostname':os.uname().nodename}
if p.is_file():
 d['bytes']=p.stat().st_size
 for alg in ['md5','sha256']:
  h=hashlib.new(alg)
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1048576),b''):h.update(b)
  d[alg]=h.hexdigest()
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True)
d['related_jobs']=[s for s in ps.splitlines() if 'HUMAN_TPEX_CLUSTER_REVIEW_01' in s]
d['memory_available']=next((l.strip() for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')),'UNKNOWN')
print(json.dumps(d))
'''
if __name__=='__main__':
    if sys.argv[1]=='preflight':
        out=request('remote_preflight',PREFLIGHT);print(out.decode())
        d=json.loads(out);save(RUN/'logs/remote_preflight_result.json',d)
        assert d['RDS_exists'] and d['bytes']==212601105 and d['md5']=='43e1d7f3fd37b75de44a2062cea99570' and d['sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
        assert not d['run_exists'] and not d['related_jobs'] and d['Rscript']
