"""One receipt-owned analysis tree, four CPU affinity slots, conservative RSS ceiling."""
from pathlib import Path
import os,json,subprocess,time,hashlib,uuid,signal,csv
ROOT=Path('/home/data/t130627/coronary_Tcell/atlas')
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'
PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/retry01_control'
def save(p,x):
    with p.open('x') as f:json.dump(x,f,indent=2)
def proc(pid):
    try:
        q=Path('/proc')/str(pid);s=(q/'stat').read_text().rsplit(')',1)[1].split()
        return {'pid':int(pid),'ppid':int(s[1]),'start_ticks':s[19],'cpu_ticks':int(s[11])+int(s[12]),'rss_bytes':int(s[21])*os.sysconf('SC_PAGE_SIZE')}
    except (OSError,ValueError):return None
def main():
    assert json.loads((PRE/'preflight_pass.json').read_text())['status']=='PASS'
    lock=json.loads((PRE/'implementation_lock.json').read_text())
    for x in lock['files']:
        if x.get('location')=='local_only':continue
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
    assert not RUN.exists();RUN.mkdir();logs=RUN/'logs';logs.mkdir()
    env=dict(os.environ,**{k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']},HUMAN_BIOLOGY_REAL_RUN_AUTHORIZED='CONTROLLER_AUTHORIZED',HUMAN_BIOLOGY_AUTHORIZED_OUTPUT_ROOT=str(RUN))
    cpus=sorted(os.sched_getaffinity(0))[:4];assert len(cpus)==4
    argv=['/usr/local/bin/Rscript','-e','source("scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_summary_v1.R",encoding="UTF-8")']
    with (logs/'process.stdout').open('xb') as out,(logs/'process.stderr').open('xb') as err:
        p=subprocess.Popen(argv,cwd=ROOT,env=env,stdout=out,stderr=err,stdin=subprocess.DEVNULL,start_new_session=True,preexec_fn=lambda:os.sched_setaffinity(0,cpus))
        start=proc(p.pid);assert start
        receipt={'identity_token':str(uuid.uuid4()),'pid':p.pid,'start_ticks':start['start_ticks'],'command_sha256':hashlib.sha256(json.dumps(argv).encode()).hexdigest(),'argv':argv,'cwd':str(ROOT),'env_allowlist':{k:env[k] for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']},'cpu_affinity':cpus,'workers':1,'stage':'SUMMARY_ONLY_SERIAL_CHECKPOINT_RECOVERY','internal_threads':1,'start_epoch':time.time(),'stage':'PROCESS_LAUNCHED'}
        save(logs/'receipt.json',receipt)
        peak=0;reason=None;samples=0
        with (logs/'resource_samples.csv').open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['epoch','pid','ppid','start_ticks','cpu_ticks','rss_bytes','tree_rss_bytes']);w.writeheader()
            while p.poll() is None:
                allp=[z for q in Path('/proc').glob('[0-9]*') if (z:=proc(q.name)) is not None]
                owned={p.pid}
                for _ in range(10):
                    new=owned|{x['pid'] for x in allp if x['ppid'] in owned}
                    if new==owned:break
                    owned=new
                tree=[x for x in allp if x['pid'] in owned];rss=sum(x['rss_bytes'] for x in tree);peak=max(peak,rss);samples+=1
                for x in tree:w.writerow(dict(epoch=time.time(),**x,tree_rss_bytes=rss))
                f.flush()
                if rss>=15*1024**3:
                    now=proc(p.pid)
                    if now and now['start_ticks']==receipt['start_ticks']:os.killpg(p.pid,signal.SIGTERM)
                    reason='RESOURCE_HOLD_NEAR_16GiB';break
                time.sleep(.5)
        code=p.wait()
    save(logs/'exit.json',dict(receipt,stage='PROCESS_EXITED',exit_code=code,end_epoch=time.time(),resource_stop=reason))
    save(logs/'resource_summary.json',{'peak_tree_RSS_bytes':peak,'limit_bytes':16*1024**3,'stop_threshold_bytes':15*1024**3,'conservative_fork_shared_pages_double_counted':True,'samples':samples,'resource_stop':reason,'heavy_CPU_affinity_count':4})
if __name__=='__main__':main()
