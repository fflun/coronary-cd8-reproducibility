from pathlib import Path
import sys,json,hashlib,base64,gzip,datetime,shutil
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_CD8_ENTRY_REFIT_v1/run01'
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'))
import transport
transport.RUN=RUN
BASE='/home/data/t130627/coronary_Tcell/atlas'
DEST=BASE+'/results/LUO_CD8_ENTRY_REFIT_v1/run01'
HEADER=f"from pathlib import Path\nimport os,json,subprocess,hashlib,shutil,base64,gzip\nb=Path({BASE!r});d=Path({DEST!r});p=b/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01';t=b/'results/LUO_TNK_PARENT_v1/run01';q=b/'results/LUO_CD4_BOUNDARY_v1/run01/attempt02'\n"
def call(label,code,timeout=120):
    return json.loads(transport.request(label,HEADER+code,timeout))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    mode=sys.argv[1]
    RUN.mkdir(parents=True,exist_ok=True)
    if mode=='inspect':
        r=call('inspect',"""
paths=[p/'pipeline.R',p/'resolved_config.json',p/'preflight.json',q/'done.json',q/'compute_exit.json',t/'context.rds',t/'extract_done.json']
print(json.dumps(dict(existing_run=d.exists(),load=os.getloadavg(),cpu=os.cpu_count(),files={str(f):dict(exists=f.exists(),size=f.stat().st_size if f.exists() else None) for f in paths},baseline=json.loads((q/'done.json').read_text()),extract=json.loads((t/'extract_done.json').read_text()),pipeline_sha=hashlib.sha256((p/'pipeline.R').read_bytes()).hexdigest())))
""")
        (RUN/'remote_inspection.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
    elif mode=='launch':
        assert not (RUN/'launch.json').exists()
        import pandas as pd
        preview=ROOT/'results/tables/LUO_CD8_ENTRY_PREVIEW_v1/C_proposed_expansion_PREVIEW_ONLY.csv'
        c=pd.read_csv(preview);old=pd.read_csv(ROOT/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv')
        assert len(c)==15687 and c.barcode.is_unique and len(old)==15681
        extra=c.loc[~c.barcode.isin(old.barcode),'barcode'].tolist();assert len(extra)==6 and set(old.barcode)<=set(c.barcode)
        ordered=c.set_index('barcode').loc[old.barcode.tolist()+extra].reset_index()
        ordered['approved_for_new_compute']=True
        ordered.to_csv(RUN/'approved_membership.csv',index=False)
        auth=dict(date='2026-11-07',user_reply='同意，运行15,687个细胞的独立对照',cells=15687,baseline=15681,added=extra,method='existing frozen H30',scope='independent comparison; no formal labels or old outputs changed',ordering='existing B15681 order, then six in preview order',preview_sha256=sha(preview),membership_sha256=sha(RUN/'approved_membership.csv'))
        (RUN/'authorization.json').write_text(json.dumps(auth,ensure_ascii=False,indent=2),encoding='utf-8')
        for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/name,RUN/('before_'+name))
        files={n:(Path(__file__).parent/n).read_bytes() for n in ['runner.R','worker.py']}
        files.update({n:(RUN/n).read_bytes() for n in ['approved_membership.csv','authorization.json']})
        files['tnk_methods.R']=(ROOT/'scripts/luo_tnk_parent_v1/pipeline.R').read_bytes()
        files['panel.json']=json.dumps(json.loads((ROOT/'results/LUO_TNK_PARENT_v1/run01/collected_final/config.json').read_text())['panel']).encode()
        payload={k:base64.b64encode(v).decode() for k,v in files.items()}
        r=call('launch',f'files={payload!r}\n'+"""
assert not d.exists()
assert json.loads((q/'done.json').read_text())['complete']
assert os.getloadavg()[0] < os.cpu_count()
d.mkdir(parents=True,exist_ok=False)
for f in ['pipeline.R','resolved_config.json','environment_install_current.json']:shutil.copy2(p/f,d/f)
(d/'task_library').symlink_to(p/'task_library',target_is_directory=True)
for n,v in files.items():(d/n).write_bytes(base64.b64decode(v))
env=os.environ.copy();env['RETICULATE_PYTHON']=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'];env['R_LIBS_USER']='/home/data/t130627/R_libs'
j=subprocess.Popen(['python3','worker.py'],cwd=d,env=env,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
(d/'launch.json').write_text(json.dumps(dict(pid=j.pid)))
print(json.dumps(dict(pid=j.pid,stage='synthetic preflight then authorized compute',directory=str(d))))
""")
        (RUN/'launch.json').write_text(json.dumps(r,indent=2));print(r)
    elif mode in ['status','review-status']:
        stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
        r=call('status_'+stamp,"""
out={}
for n in ['preflight_exit.json','preflight.json','adapter_preflight_exit.json','adapter_preflight.json','compute_exit.json','done.json','worker_finished.json','review_preflight_exit.json','assess_exit.json','assess_attempt02_exit.json','supplement_exit.json','review_done.json']:
 if (d/n).exists():out[n]=json.loads((d/n).read_text())
for n in ['worker.log','preflight.log','adapter_preflight.log','compute.log','review_worker.log','assess.log','assess_attempt02.log','supplement.log']:
 if (d/n).exists():out[n]=(d/n).read_text(errors='replace')[-3000:]
pid=json.loads((d/'launch.json').read_text())['pid'];out['pid_exists']=Path('/proc/'+str(pid)).exists()
print(json.dumps(out))
""")
        (RUN/('status_'+stamp+'.json')).write_text(json.dumps(r,indent=2))
        brief={k:(v[-600:] if k.endswith('.log') else v) for k,v in r.items() if k not in ['preflight.json','adapter_preflight.json','preflight.log','adapter_preflight.log']}
        print(json.dumps(brief,indent=2))
    elif mode=='collect':
        stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S');names=sys.argv[2:]
        r=call('collect_'+stamp,f'names={names!r}\n'+"""
out={}
for n in names:
 v=(d/n).read_bytes();out[n]=dict(sha256=hashlib.sha256(v).hexdigest(),data=base64.b64encode(gzip.compress(v,3)).decode())
print(json.dumps(out))
""",180)
        ex=RUN/'exports';ex.mkdir(exist_ok=True)
        for n,z in r.items():
            v=gzip.decompress(base64.b64decode(z['data']));assert hashlib.sha256(v).hexdigest()==z['sha256'];(ex/n).parent.mkdir(parents=True,exist_ok=True);(ex/n).write_bytes(v)
        (RUN/('collection_'+stamp+'.json')).write_text(json.dumps({n:z['sha256'] for n,z in r.items()},indent=2));print(list(r))
if __name__=='__main__':main()
