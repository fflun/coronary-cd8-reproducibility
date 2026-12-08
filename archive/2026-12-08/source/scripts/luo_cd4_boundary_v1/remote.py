from pathlib import Path
import sys, json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'luo_author_code_v1'))
import transport
root=Path(__file__).resolve().parents[2]
transport.RUN=root/'results/LUO_CD4_BOUNDARY_v1/run01'
base='/home/data/t130627/coronary_Tcell/atlas/results'
parent=base+'/LUO_UPSTREAM_RECOMPUTE_v1/run01'
dest=base+'/LUO_CD4_BOUNDARY_v1/run01'
previous=base+'/LUO_UMAP_SEPARATION_v1/run01'
header=f"from pathlib import Path\nimport os,json,subprocess,shutil,hashlib\np=Path({parent!r}); d=Path({dest!r}); q=Path({previous!r})\n"
def call(label,code,timeout=90):
    try: raw=transport.request(label,header+code,timeout)
    except RuntimeError:
        log=transport.RUN/'logs'/label
        err=(log/'1_stderr.log').read_text(errors='replace')
        if 'debug1: Exit status 0' not in err: raise
        raw=(log/'1_stdout.log').read_bytes()
    return json.loads(raw)
if __name__=='__main__':
    print(call('preflight_launch',"""
assert (p/'pipeline.R').is_file() and (q/'gse314596_cd8_adt_clr.csv.gz').is_file()
assert os.getloadavg()[0] < (os.cpu_count() or 1)
d.mkdir(parents=True,exist_ok=False)
for f in ['resolved_config.json','pipeline.R','environment_install_current.json']: shutil.copy2(p/f,d/f)
(d/'task_library').symlink_to(p/'task_library',target_is_directory=True)
env=os.environ.copy()
env.update(RETICULATE_PYTHON=json.loads((q/'config.json').read_text())['python'],NUMBA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
job=subprocess.Popen(['/usr/local/bin/Rscript',str(d/'pipeline.R'),'preflight',str(d)],cwd=d,env=env,stdout=open(d/'preflight.log','w'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
print(json.dumps(dict(pid=job.pid,load=os.getloadavg(),cpu=os.cpu_count())))
"""))
