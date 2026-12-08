"""Bounded, receipted execution. Local frozen aggregation + remote exact-version QL."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys,json,csv,hashlib,shutil,base64,subprocess,tarfile,io
from pathlib import Path
from datetime import datetime,timezone
import HUMAN_GSE253903_feasibility_transport as t
ROOT=Path(__file__).resolve().parents[2];TASK='HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01'
RUN=ROOT/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'
OLD=ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01'
TAB=ROOT/'results/tables';REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'
t.RUN=RUN;t.REMOTE=REMOTE
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np,pandas as pd
from scipy import sparse
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rd(p):return pd.read_csv(p)
def old(s):return TAB/f'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_{s}_v1.csv'
def check_inputs():
    frozen=load(TAB/f'{TASK}_design_freeze_v1.json')
    rows=frozen['control_artifacts']+rd(TAB/f'{TASK}_design_inputs_v1.csv').to_dict('records')
    rows=list({r['path']:r for r in rows}.values())
    for r in rows:
        p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['path']
    return rows
def init():
    assert not RUN.exists(),'Existing run; inspect, do not relaunch'
    rows=check_inputs();RUN.mkdir(parents=True)
    put(RUN/'input_pre.json',rows)
    for n in ('PROJECT_CURRENT.md','STATUS.md','AGENTS.md'):shutil.copy2(ROOT/n,RUN/(n+'.before'))
    shutil.copy2(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md',RUN/'taskbook_snapshot.md')
    put(RUN/'authorization.json',dict(at=now(),task=TASK,user='授权按冻结任务书执行；启动前检查代码和环境，8患者主、7患者U、深度和逐患者剔除；不改候选阈值、不扩展。',design_unchanged=True))
    put(RUN/'prelaunch_logic_review.json',dict(at=now(),status='READY_FOR_SYNTHETIC_PREFLIGHT',checks=['Original official edgeR calls retained; output restricted to fixed853','Main mask reused in all branches; BH n853 with NA','Reference factor baseline; 8/7 paired patients','LOO_11 reused as same7 CU comparator','No RNA thresholds or membership recomputation','Native Windows private edgeR4.10.5/limma3.68.5 incompatible with frozen version; use prior server4.8.2/3.66.0 after live preflight'],scientific_parameters_changed=False))
    t.log('AUTHORIZED_ENV_PREPARATION',inputs=len(rows),scientific_started=False)
    # Synthetic sparse-path check before any actual expression input.
    a=sparse.csc_matrix([[1,2,0],[0,5,3]]);idx=np.array([0,2]);assert np.array_equal(np.asarray(a[:,idx].sum(axis=1)).ravel(),[1,3])
    put(RUN/'python_preflight.json',dict(status='PASS',python=sys.version,numpy=np.__version__,pandas=pd.__version__,sparse_subset_sum=True,real_expression_read=False))
    print('INIT PASS',len(rows))
def env():
    script=ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1.R'
    cfg=dict(root=REMOTE,script=script.name,data=base64.b64encode(script.read_bytes()).decode(),sha=sha(script))
    payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,base64,hashlib
from pathlib import Path
r=Path(cfg['root']);assert not r.exists(),'Remote run exists; inspect instead'
available=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
assert available>4*1024*1024,'4GiB availability required'
assert os.getloadavg()[0]<os.cpu_count()-2,'No budget for 2 workers now'
r.mkdir(parents=True);b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha'];s=r/cfg['script'];s.write_bytes(b)
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
cmd=['/usr/local/bin/Rscript','--vanilla',str(s),str(r),'M0']
p=subprocess.run(cmd,capture_output=True,env=e,timeout=40);(r/'M0.stdout').write_bytes(p.stdout);(r/'M0.stderr').write_bytes(p.stderr)
reply=dict(host=os.uname().nodename,load=os.getloadavg(),cpu=os.cpu_count(),available_KiB=available,exit=p.returncode,stdout=p.stdout.decode(errors='replace'),stderr=p.stderr.decode(errors='replace'),script_sha256=cfg['sha'],receipt=json.loads((r/'M0/receipt.json').read_text()) if (r/'M0/receipt.json').exists() else None)
(r/'environment.json').write_text(json.dumps(reply,indent=2));print(json.dumps(reply))
'''
    r=json.loads(t.request('ssh01_environment',payload));put(RUN/'environment.json',r)
    print(json.dumps(r,indent=2));assert r['exit']==0 and r['receipt']['status']=='ACTUAL_ENVIRONMENT_PASS'
def prepare():
    assert load(RUN/'environment_v1a.json')['receipt']['status']=='ACTUAL_ENVIRONMENT_PASS'
    assert not (RUN/'input').exists();d=RUN/'input';d.mkdir()
    cells=rd(old('cell_rule_sidecar'));dep=rd(old('depth_cell_eligibility'));libs=rd(old('pseudobulk_library_design'))
    ready=rd(old('patient_comparison_readiness'));counts=rd(OLD/'raw_pseudobulk_inputs.csv.gz');ids=counts.iloc[:,0].astype(str)
    assert len(ids)==33538 and ids.is_unique and cells.cell_key.is_unique and len(cells)==12818
    assert list(counts.columns[1:])==list(libs.library)
    assert np.array_equal(counts.iloc[:,1:].sum(axis=0).to_numpy(),libs.total_UMI.to_numpy())
    for pt in libs.patient_unit.unique():
        ls=libs[(libs.patient_unit==pt)&(libs.arm=='candidate')].library
        if len(ls)==2:assert counts[ls.iloc[0]].equals(counts[ls.iloc[1]])
    libs['model']=libs.contrast.map({'primary':'P8','U_sensitivity':'U7'})
    qa=[];extra=[];cols={}
    for gsm in sorted(libs.gsm.unique()):
        p=OLD/'patients'/gsm;m=rd(p/'entry_metadata.csv');features=pd.read_csv(p/'features.tsv',sep='\t',header=None)
        assert list(features[0])==list(ids);mat=sparse.load_npz(p/'entry_full_raw_counts.npz').tocsc();assert mat.shape==(33538,len(m))
        ci=cells.set_index('cell_key',drop=False).loc[m.cell_key];assert list(ci.cell_key)==list(m.cell_key)
        for contrast,model in [('primary','P8_depth'),('U_sensitivity','U7_depth')]:
            eligible=ready[(ready.gsm==gsm)&(ready.contrast==contrast)].iloc[0]
            if not eligible.eligible:continue
            depthkeys=set(dep[(dep.patient_unit==eligible.patient_unit)&(dep.contrast==contrast)&dep.within_reference_both_marginal_ranges].cell_key)
            ix=np.flatnonzero(ci.in_primary_background.to_numpy()&ci.layer.isin(['A','B']).to_numpy()&ci.cell_key.isin(depthkeys).to_numpy())
            assert len(ix)==int(eligible.candidate_after_depth) and len(ix)>=5
            summed=np.asarray(mat[:,ix].sum(axis=1)).ravel().astype(np.int64)
            # Independent COO accumulation, full vector, no model/score reexecution.
            coo=mat[:,ix].tocoo();manual=np.bincount(coo.row,weights=coo.data,minlength=33538).astype(np.int64)
            assert np.array_equal(summed,manual) and summed.sum()==int(m.iloc[ix].full_gene_UMI.sum())
            name=f'{model}__{gsm}__candidate';cols[name]=summed
            extra.append(dict(library=name,contrast=contrast,patient_unit=eligible.patient_unit,gsm=gsm,arm='candidate',n_cells=len(ix),total_UMI=int(summed.sum()),model=model))
            ref=libs[(libs.gsm==gsm)&(libs.contrast==contrast)&(libs.arm=='reference')].iloc[0].to_dict();refname=f'{model}__{gsm}__reference';cols[refname]=counts[ref['library']].to_numpy();ref.update(library=refname,model=model);extra.append(ref)
            qa.append(dict(gsm=gsm,model=model,n_cells=len(ix),full_feature_sum_equal=True,full_UMI_equal=True))
    ds=pd.concat([libs,pd.DataFrame(extra)],ignore_index=True)
    allcounts=pd.concat([counts,pd.DataFrame(cols)],axis=1);assert list(allcounts.columns[1:])==list(ds.library)
    assert allcounts.shape==(33538,61) and len(ds)==60
    allcounts.to_csv(d/'all_counts.csv.gz',index=False);ds.to_csv(d/'library_design.csv',index=False)
    pd.DataFrame(qa).to_csv(RUN/'depth_aggregation_QA.csv',index=False)
    for src,dest in [(TAB/f'{TASK}_frozen_gene_endpoints_v1.csv','endpoints.csv'),(TAB/'HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv','definition.csv')]:shutil.copy2(src,d/dest)
    for model,expect in [('P8',(1578,636)),('U7',(1550,605)),('P8_depth',(1520,636)),('U7_depth',(1471,605))]:
        q=ds[ds.model==model];assert (int(q[q.arm=='candidate'].n_cells.sum()),int(q[q.arm=='reference'].n_cells.sum()))==expect
    put(RUN/'aggregation_complete.json',dict(status='PASS',at=now(),depth_checks=len(qa),libraries=60,features=33538,scientific_rules_unchanged=True,files=[dict(path=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in d.iterdir()]))
    print('AGGREGATION PASS 60 libraries; no model yet')
def launch():
    cfg=dict(root=REMOTE,files=[dict(name=p.name,sha=sha(p),data=base64.b64encode(p.read_bytes()).decode()) for p in (RUN/'input').iterdir()])
    payload='cfg='+repr(cfg)+'\n'+r'''
from pathlib import Path
import os,json,base64,hashlib,subprocess,time
r=Path(cfg['root']);assert json.loads((r/'M0/receipt.json').read_text())['status']=='ACTUAL_ENVIRONMENT_PASS';assert not (r/'input').exists();assert not (r/'analysis').exists()
(r/'input').mkdir()
for x in cfg['files']:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha'];(r/'input'/x['name']).write_bytes(b)
cmd=['/usr/local/bin/Rscript','--vanilla',str(r/'HUMAN_GSE246315_paired_replication_v1a.R'),str(r),'analysis']
s=r/'supervisor.py';s.write_text("import subprocess,os,json,time\nfrom pathlib import Path\nr=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')\ncmd="+repr(cmd)+"\nwith (r/'analysis.stdout').open('xb') as o,(r/'analysis.stderr').open('xb') as err:\n p=subprocess.Popen(cmd,stdout=o,stderr=err,env=e,cwd=r)\n (r/'process.json').write_text(json.dumps(dict(pid=p.pid,command=cmd,start=time.time())))\n rc=p.wait()\n(r/'exit.json').write_text(json.dumps(dict(exit=rc,end=time.time())))\n")
with (r/'supervisor.stdout').open('xb') as o,(r/'supervisor.stderr').open('xb') as e:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=e,start_new_session=True)
print(json.dumps(dict(supervisor_pid=p.pid,root=str(r),staged=len(cfg['files']),command=cmd)))
'''
    r=json.loads(t.request('ssh02_stage_launch',payload));put(RUN/'launch.json',r);print(r)
def repair_env():
    script=ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1.R'
    cfg=dict(root=REMOTE,script=script.name,data=base64.b64encode(script.read_bytes()).decode(),sha=sha(script))
    payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,base64,hashlib
from pathlib import Path
r=Path(cfg['root']);assert not (r/'analysis').exists();assert not (r/'M0/receipt.json').exists();assert 'manual_filter' in (r/'M0.stderr').read_text()
archive=r/'preflight_attempt1';assert not archive.exists();archive.mkdir()
for name in ['M0.stdout','M0.stderr','environment.json',cfg['script']]: (r/name).rename(archive/name)
b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha'];s=r/cfg['script'];s.write_bytes(b)
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla',str(s),str(r),'M0'],capture_output=True,env=e,timeout=40)
(r/'M0.stdout').write_bytes(p.stdout);(r/'M0.stderr').write_bytes(p.stderr)
reply=dict(exit=p.returncode,stdout=p.stdout.decode(),stderr=p.stderr.decode(),script_sha256=cfg['sha'],repair='Strip vector names in independent filter equality check; no change to filterByExpr or any science rule',receipt=json.loads((r/'M0/receipt.json').read_text()) if (r/'M0/receipt.json').exists() else None)
(r/'environment_repaired.json').write_text(json.dumps(reply,indent=2));print(json.dumps(reply))
'''
    r=json.loads(t.request('ssh01b_preflight_repair',payload));put(RUN/'environment_repaired.json',r);print(json.dumps(r,indent=2));assert r['exit']==0
def diagnose():
    code=(ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_subset_diagnostic_v1.R').read_text(encoding='utf-8')
    payload='code='+repr(code)+'\n'+r'''
import subprocess,os,json
e=os.environ.copy();e.update(R_LIBS_USER='/home/data/t130627/R_libs',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,env=e,timeout=35)
print(json.dumps(dict(stdout=p.stdout,stderr=p.stderr,exit=p.returncode)))
'''
    r=json.loads(t.request('ssh01c_subset_diagnosis',payload));put(RUN/'subset_diagnosis.json',r);print(json.dumps(r,indent=2))
def collect(label):
    payload='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,io,tarfile
r=Path(root);result=dict(exit=json.loads((r/'exit.json').read_text()) if (r/'exit.json').exists() else None,stdout=(r/'analysis.stdout').read_text()[-3000:] if (r/'analysis.stdout').exists() else '',stderr=(r/'analysis.stderr').read_text()[-5000:] if (r/'analysis.stderr').exists() else '',complete=(r/'analysis/numeric_complete.json').exists())
if result['exit'] is not None:
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for p in r.rglob('*'):
   if p.is_file() and 'input' not in p.relative_to(r).parts:a.add(p,arcname=str(p.relative_to(r)),recursive=False)
 data=b.getvalue();result['archive_sha256']=hashlib.sha256(data).hexdigest();result['archive']=base64.b64encode(data).decode()
print(json.dumps(result))
'''
    r=json.loads(t.request(label,payload));data=r.pop('archive',None)
    if data:
        b=base64.b64decode(data);assert hashlib.sha256(b).hexdigest()==r['archive_sha256']
        (RUN/f'{label}.tar.gz').write_bytes(b)
        dest=RUN/'remote';dest.mkdir(exist_ok=True)
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as a:
            for m in a.getmembers():
                target=(dest/m.name).resolve();assert target.is_relative_to(dest.resolve()) and m.isfile();target.parent.mkdir(parents=True,exist_ok=True)
                blob=a.extractfile(m).read()
                if target.exists():assert target.read_bytes()==blob
                else:target.write_bytes(blob)
    put(RUN/f'{label}.json',r);print(json.dumps(r,ensure_ascii=False,indent=2))
if __name__=='__main__':
    op=sys.argv[1]
    if op=='collect':collect(sys.argv[2])
    else:{'init':init,'env':env,'repair_env':repair_env,'diagnose':diagnose,'prepare':prepare,'launch':launch}[op]()
