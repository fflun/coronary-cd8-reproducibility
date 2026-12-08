"""Single science launch into released run02 directories; never stages inputs."""
import json,subprocess,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    assert all(not (RUN/x).exists() for x in ['tables','figures','logs'])
    controls={
      'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md':'2a3b4e9d650c4824bd546b8f495157a786df25bdd9c5996d6519b654cc4f8962',
      'reports/HUMAN-CD8-BIOLOGY-01_STAGING-RECOVERY-IR1_controller_acceptance_v1.md':'7f8ce16702b353f537cf1cab960055b37525bc36560efb7303ca62d14be94459',
      'results/tables/HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-IR1_reviewed_freeze_v1.json':'51e1b752f69962aa4f374bff9a154f36d2dcac3afaed5176e4f64286feb768c3',
      'results/HUMAN_CD8_BIOLOGY_01_v1/run02/recovery_ir1/seal.json':'587e7ba6aebad8754aa5324d8cf82369982419f1f7cc68a9b883368a87bad42c'}
    for p,h in controls.items():assert sha(ROOT/p)==h,p
    logs=RUN/'logs';logs.mkdir()
    script=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run02_v1.R'
    code=script.read_text(encoding='utf-8')
    with (logs/'local_launch_controls.json').open('x',encoding='utf-8') as f:json.dump(dict(controls=controls,script_sha256=sha(script),start=datetime.now(timezone.utc).isoformat(),no_staging=True,workers=1),f,indent=2)
    remote="""import os,sys,json,socket,subprocess,hashlib
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell/atlas');run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
assert socket.gethostname()=='staru06-server'
assert all(not (run/x).exists() for x in ['tables','figures','logs'])
script=root/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run02_v1.R'
assert not script.exists()
logs=run/'logs';logs.mkdir()
with script.open('x',encoding='utf-8',newline='') as f:f.write(CODE)
with (logs/'launch_environment.json').open('x') as f:json.dump(dict(host=socket.gethostname(),script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(),workers=1,internal_threads=1,load=os.getloadavg(),science_inputs=str(run/'inputs'),no_staging=True),f,indent=2)
out=(logs/'analysis.stdout').open('xb');err=(logs/'analysis.stderr').open('xb')
p=subprocess.Popen(['/usr/bin/time','-v','Rscript',str(script)],stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
receipt=dict(pid=p.pid,script=str(script),script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(),science_started=True)
with (logs/'launch_receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
print(json.dumps(receipt))
"""
    payload='CODE='+repr(code)+'\n'+remote
    with (logs/'launch.stdout').open('xb') as out,(logs/'launch.stderr').open('xb') as err:
        p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-o','ServerAliveInterval=10','-o','ServerAliveCountMax=2','-p','8061','t130627@biotrainee.cn','python3 -'],input=payload.encode(),stdout=out,stderr=err,timeout=60)
    with (logs/'local_launch_result.json').open('x') as f:json.dump(dict(returncode=p.returncode,end=datetime.now(timezone.utc).isoformat()),f)
    print((logs/'launch.stdout').read_text(encoding='utf-8'));print((logs/'launch.stderr').read_text(encoding='utf-8'))
    if p.returncode:raise SystemExit('Uncertain launch: read-only status check required; never rerun launcher')
if __name__=='__main__':main()
