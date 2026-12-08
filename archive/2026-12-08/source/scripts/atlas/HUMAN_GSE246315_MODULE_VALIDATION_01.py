"""Frozen module-only validation. Stages: accept, environment, download, m0, module.
No original objects, annotations or candidate rules are changed.
"""
import os
for _key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_key] = '1'
import csv, gzip, hashlib, io, itertools, json, math, shutil, subprocess, sys, time, traceback, importlib
import urllib.request
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
from threading import Event

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE246315-MODULE-VALIDATION-01'
READY = 'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01'
WORK = ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01'
SRC = ROOT/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources'
TAB = ROOT/'results/tables'
BOOK = ROOT/f'reports/tasks/{TASK}_executor_task_v1.md'
BOOK_HASH = '5089f18666d19d74b8d604c6f4c61eef96e1c3e3c44bbb6f79327e72008912d3'
STOP = Event()
NAIVE = ['IL7R+ Naïve CD8 T cell','LEF1+ Naïve CD8 T cell']
EM = 'GZMK+ EM CD8 T cell'

def stamp(): return datetime.now(timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def save_json(p,obj):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def save_csv(p,rr):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        keys=list(dict.fromkeys(k for r in rr for k in r))
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rr)
def out(name):return TAB/f'{TASK}_{name}_v1.csv'
def log(msg):
    line=stamp()+' '+msg
    print(line,flush=True)
    with (WORK/'execution.log').open('a',encoding='utf-8') as f:f.write(line+'\n')
def ready(name):return TAB/f'{READY}_{name}_v1.csv'
def verify_ready():
    rr=[]
    for r in rows(ready('output_manifest')):
        p=ROOT/r['path']; actual=sha(p) if p.is_file() else 'MISSING'
        rr.append(dict(path=r['path'],expected_sha256=r['sha256'],actual_sha256=actual,
            expected_bytes=int(r['bytes']),actual_bytes=p.stat().st_size if p.exists() else 0,
            hash_pass=actual==r['sha256'],bytes_pass=p.exists() and p.stat().st_size==int(r['bytes'])))
    save_csv(out('readiness_acceptance_checks'),rr)
    assert len(rr)==91 and all(r['hash_pass'] and r['bytes_pass'] for r in rr)
    assert sha(BOOK)==BOOK_HASH
    return rr
def accept():
    rr=verify_ready()
    assert not (WORK/'authorization.json').exists(),'Already authorized: do not overwrite authorization'
    shutil.copy2(ROOT/'PROJECT_CURRENT.md',WORK/'PROJECT_CURRENT.before.md')
    protected=set(r['path'] for r in rows(ready('output_manifest')))
    protected.update(r['path'] for r in rows(ready('input_integrity')) if r['scope']=='PROTECTED_INPUT')
    protected.add('STATUS.md');protected.add(str(BOOK.relative_to(ROOT)))
    save_json(WORK/'protected_before.json',[dict(path=p,bytes=(ROOT/p).stat().st_size,sha256=sha(ROOT/p)) for p in sorted(protected)])
    save_json(WORK/'authorization.json',dict(at=stamp(),task=TASK,user_authorized=True,
        readiness='ACCEPT / PASS_FOR_MODULE_VALIDATION_ONLY',ready_artifacts_verified=len(rr),
        taskbook=str(BOOK),sha256=BOOK_HASH,gate='Full-count M0 before module',
        scope='12 new patients; fixed19; author naive versus GZMK EM; no candidate replication/DE/pathway',
        resources='local; download 2 workers; count audit <=2 workers x1 thread; total CPU2/RAM4GiB'))
    log('READINESS ACCEPTED 91/91; frozen module task authorized. M0 pending.')

def fetch(url,dest,expected_size=None,expected_sha=None):
    """First failure: wait60, retry once. Second: latch transport STOP; keep partial/log."""
    dest=Path(dest);dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        assert expected_size is None or dest.stat().st_size==expected_size
        assert expected_sha is None or sha(dest)==expected_sha
        return dest
    history=dest.with_name(dest.name+'.requests.json')
    attempts=json.loads(history.read_text(encoding='utf-8')) if history.exists() else []
    if len(attempts)>=2: STOP.set();raise RuntimeError('RETRY BUDGET EXHAUSTED: '+url)
    for number in range(len(attempts)+1,3):
        if STOP.is_set():raise RuntimeError('NETWORK STOP latch set')
        partial=dest.with_name(dest.name+f'.attempt{number}.partial')
        assert not partial.exists(),'Preserve partial; inspect previous interrupted request before resume'
        item=dict(start=stamp(),attempt=number,url=url,destination=str(dest),status='STARTED')
        attempts.append(item);save_json(history,attempts)
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'GSE246315-readiness-module-validation/1.0'})
            with urllib.request.urlopen(req,timeout=60) as response,partial.open('xb') as f:
                item['http_status']=response.status
                for b in iter(lambda:response.read(1024*1024),b''): f.write(b)
            item.update(bytes=partial.stat().st_size,sha256=sha(partial))
            if expected_size is not None and item['bytes']!=expected_size:raise RuntimeError('PUBLISHER SIZE MISMATCH')
            if expected_sha is not None and item['sha256']!=expected_sha:raise RuntimeError('PUBLISHER SHA MISMATCH')
            partial.rename(dest);item.update(end=stamp(),status='SUCCESS');save_json(history,attempts)
            return dest
        except Exception as e:
            item.update(end=stamp(),status='FAILED',error=repr(e),partial_bytes=partial.stat().st_size if partial.exists() else 0)
            save_json(history,attempts)
            # Authentication, host identity and integrity errors are not transient retries.
            if number==2 or getattr(e,'code',None) in (401,403) or 'MISMATCH' in str(e):
                STOP.set();raise
            time.sleep(60)
    raise RuntimeError('download failed')

def environment():
    lib=WORK/'private_packages';wheels=WORK/'wheel_cache';wheels.mkdir(parents=True,exist_ok=True)
    packages=[]
    for name,version,tag in [('scipy','1.16.2','cp312-cp312-win_amd64.whl'),('threadpoolctl','3.6.0','py3-none-any.whl')]:
        meta=fetch(f'https://pypi.org/pypi/{name}/{version}/json',wheels/f'{name}-{version}.pypi.json')
        data=json.loads(meta.read_text()); candidates=[x for x in data['urls'] if x['filename'].endswith(tag)]
        assert len(candidates)==1
        spec=candidates[0];p=fetch(spec['url'],wheels/spec['filename'],spec['size'],spec['digests']['sha256'])
        packages.append(dict(name=name,version=version,wheel=str(p),sha256=sha(p),source=spec['url']))
    if not (lib/'scipy').exists():
        cmd=[sys.executable,'-m','pip','install','--no-index','--no-deps','--target',str(lib)]+[r['wheel'] for r in packages]
        res=subprocess.run(cmd,capture_output=True,text=True)
        (WORK/'private_install.stdout.log').write_text(res.stdout,encoding='utf-8')
        (WORK/'private_install.stderr.log').write_text(res.stderr,encoding='utf-8')
        assert res.returncode==0,res.stderr
    sys.path.insert(0,str(lib))
    importlib.invalidate_caches()
    import numpy as np, scipy, pandas as pd
    from scipy.io import mmread
    from scipy.stats import t
    from threadpoolctl import threadpool_limits,threadpool_info
    checks=[]
    def check(k,b):checks.append(dict(check=k,PASS=bool(b)));assert b,k
    text='%%MatrixMarket matrix coordinate integer general\n3 4 6\n1 1 1\n2 1 3\n3 1 6\n1 2 5\n2 3 4\n3 4 9\n'
    with threadpool_limits(limits=1): m=mmread(io.BytesIO(text.encode()))
    check('sparse_read_shape_nnz',m.shape==(3,4) and m.nnz==6)
    libsize=np.asarray(m.sum(axis=0)).ravel();check('full_gene_library',np.array_equal(libsize,[10,5,4,9]))
    v=np.log1p(m.tocsr()[0].toarray().ravel()*10000/libsize)
    check('library_not_selected_gene_denominator',abs(v[0]-math.log1p(1000))<1e-12)
    z=(v-v.mean())/v.std(ddof=1);check('ddof1_sample_variance',abs(z.std(ddof=1)-1)<1e-12)
    check('ddof0_distinct',abs(z.std(ddof=0)-math.sqrt(.75))<1e-12)
    check('paired_median',float(np.median([1,3])-np.median([0,2]))==1.)
    check('equal_weight_arms',(np.ones((4,3)).mean(0)-np.zeros((15,3)).mean(0)==1).all())
    p,den,ext=sign_test(np.array([1.,2.,3.]));check('sign_flip_exact',p==.25 and den==8 and ext==2)
    check('t_interval_df10',abs(t.ppf(.975,10)-2.22813885196494)<1e-10)
    with threadpool_limits(limits=1):
        dup=mmread(io.BytesIO(b'%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 1\n1 1 2\n'))
    check('duplicates_detected_pre_CSR',np.unique(dup.row.astype('int64')*2+dup.col).size<dup.nnz)
    save_csv(out('environment_synthetic_checks'),checks)
    # scipy MatrixMarket thread controller exposes callbacks; store their names,
    # not executable function objects. This changes audit serialization only.
    pool_receipt=[{k:(getattr(v,'__qualname__',str(v)) if callable(v) else v) for k,v in pool.items()} for pool in threadpool_info()]
    save_json(WORK/'environment_PASS.json',dict(at=stamp(),python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,packages=packages,checks=len(checks),real_expression_read=False,thread_limit=1,threadpools=pool_receipt))
    log('ENVIRONMENT PASS: actual private packages +10 synthetic checks; no real expression read.')

def publisher_sizes():
    with (SRC/'geo246315_filelist.txt').open(encoding='utf-8') as f:
        return {r[1]:int(r[3]) for r in csv.reader(f,delimiter='\t') if r and r[0]=='File'}
def download():
    assert (WORK/'environment_PASS.json').exists()
    specs=[r for r in rows(ready('input_availability')) if r['kind']=='matrix'];assert len(specs)==12
    sizes=publisher_sizes();rr=[]
    def unit(r):
        p=fetch(r['url'],WORK/'matrices'/r['name'],sizes[r['name']])
        return dict(gsm=r['gsm'],path=str(p.relative_to(ROOT)),url=r['url'],publisher_bytes=sizes[r['name']],bytes=p.stat().st_size,sha256=sha(p))
    with ThreadPoolExecutor(max_workers=2) as ex:
        futures={ex.submit(unit,r):r for r in specs}
        for f in as_completed(futures):
            try:r=f.result()
            except Exception:
                STOP.set()
                for ff in futures:ff.cancel()
                raise
            rr.append(r);log('FULL MATRIX STAGED '+r['gsm']+' '+str(r['bytes'])+' bytes')
    save_csv(out('full_matrix_inputs'),sorted(rr,key=lambda r:r['gsm']))

def sign_test(delta):
    import numpy as np
    obs=abs(float(np.mean(delta)));n=len(delta);extreme=0
    for signs in itertools.product([-1,1],repeat=n):
        extreme+=abs(float(np.dot(delta,signs)/n))>=obs-1e-12
    return extreme/(2**n),2**n,int(extreme)

def m0_unit(r):
    import numpy as np,pandas as pd
    from scipy.io import mmread
    from threadpoolctl import threadpool_limits
    gsm=r['gsm'];unit=r['patient_unit'];d=WORK/'patients'/gsm;d.mkdir(parents=True,exist_ok=True)
    specs=[s for s in rows(ready('input_availability')) if s['gsm']==gsm]
    files={s['kind']:s['name'] for s in specs}
    with gzip.open(SRC/files['features'],'rt') as f:features=[line.strip().split('\t') for line in f]
    with gzip.open(SRC/files['barcodes'],'rt') as f:barcodes=[line.strip() for line in f]
    assert len(set(barcodes))==len(barcodes)
    ids=[x[0] for x in features];assert len(set(ids))==len(ids)
    assert all(x[2]=='Gene Expression' for x in features)
    genes=[g for g in rows(ready('gene_coverage')) if g['family']=='reported_19'];assert len(genes)==19
    geneids=[g['source_feature_id'] for g in genes];assert len(set(geneids))==19
    assert all(g['source_feature_id']==g['target_feature_ids'] for g in genes)
    index=[ids.index(g) for g in geneids]
    p=WORK/'matrices'/files['matrix'];stage=[s for s in rows(out('full_matrix_inputs')) if s['gsm']==gsm][0]
    assert sha(p)==stage['sha256'] and p.stat().st_size==int(stage['publisher_bytes'])
    with gzip.open(p,'rb') as f:
        header=f.readline().decode().strip();assert header=='%%MatrixMarket matrix coordinate integer general'
        line=f.readline()
        while line.startswith(b'%'):line=f.readline()
        declared=tuple(map(int,line.split()))
        # Read to EOF explicitly verifies gzip CRC/trailer independently of matrix parsing.
        decompressed_body_bytes=0
        for b in iter(lambda:f.read(4*1024*1024),b''):decompressed_body_bytes+=len(b)
    with threadpool_limits(limits=1),gzip.open(p,'rb') as f:coo=mmread(f)
    assert coo.shape==tuple(declared[:2])==(len(features),len(barcodes)) and coo.nnz==declared[2]
    assert np.isfinite(coo.data).all() and (coo.data>=0).all() and (coo.data==np.floor(coo.data)).all()
    keys=coo.row.astype(np.int64)*coo.shape[1]+coo.col
    keys.sort();duplicates=int(np.count_nonzero(keys[1:]==keys[:-1]));assert duplicates==0
    del keys
    full_depth=np.bincount(coo.col,weights=coo.data,minlength=len(barcodes))
    nonzero=coo.data>0;nfeature=np.bincount(coo.col[nonzero],minlength=len(barcodes))
    selected=coo.tocsr()[index,:].toarray().astype(np.float64)
    nonzero_all=(selected>0).sum(axis=1)
    del coo
    ann=pd.read_csv(SRC/'author_Annotations.csv');a=ann[ann['sample']==unit].copy()
    assert len(a)==int(r['n_author_postQC_cells']) and not a['barcode'].duplicated().any()
    lookup={b:i for i,b in enumerate(barcodes)}
    assert all(b in lookup for b in a['barcode'])
    cd=a[a['annotation_major']=='CD8 T cell'].copy();assert len(cd)==int(r['n_author_CD8'])
    ix=np.array([lookup[b] for b in cd['barcode']]);depth=full_depth[ix];nf=nfeature[ix]
    assert (depth>0).all()
    counts=selected[:,ix];logexpr=np.log1p(10000*counts/depth)
    conventional=~cd['annotation_fine'].str.contains('MAIT',regex=False).to_numpy()
    assert int(conventional.sum())==int(r['n_author_CD8_nonMAIT_proxy'])
    sd=logexpr[:,conventional].std(axis=1,ddof=1);mu=logexpr[:,conventional].mean(axis=1)
    evidence=[]
    for j,g in enumerate(genes):
        evidence.append(dict(patient_unit=unit,gsm=gsm,feature_id=geneids[j],symbol=g['source_symbol'],direction=g['frozen_effect_direction'],
          nonzero_all_matrix_cells=int(nonzero_all[j]),nonzero_author_CD8=int((counts[j]>0).sum()),nonzero_author_nonMAIT=int((counts[j,conventional]>0).sum()),
          nonMAIT_log_mean=float(mu[j]),nonMAIT_log_sd_ddof1=float(sd[j]),variance_gate=bool(np.isfinite(sd[j]) and sd[j]>0)))
    save_csv(d/'gene_M0.csv',evidence)
    cd=cd.assign(full_gene_UMI=depth,nFeature=nf,conventional_nonMAIT=conventional)
    cd.to_csv(d/'author_CD8_cells.csv',index=False,encoding='utf-8-sig')
    np.savez_compressed(d/'fixed19_technical_input.npz',counts=counts,logexpr=logexpr,depth=depth,nfeature=nf,conventional=conventional,
        feature_ids=np.array(geneids),symbols=np.array([g['source_symbol'] for g in genes]),directions=np.array([g['frozen_effect_direction'] for g in genes]))
    naive=int(cd['annotation_fine'].isin(NAIVE).sum());em=int((cd['annotation_fine']==EM).sum())
    expected=[x for x in rows(ready('module_comparison_coverage')) if x['patient_unit']==unit][0]
    assert naive==int(expected['author_naive_n']) and em==int(expected['author_GZMK_EM_n'])
    result=dict(patient_unit=unit,gsm=gsm,n_features=len(features),n_barcodes=len(barcodes),nnz=declared[2],
        matrix_sha256=stage['sha256'],gzip_CRC_PASS=True,integer_nonnegative_finite=True,duplicate_coordinates=duplicates,
        all_author_cells=len(a),author_zero_loss=True,author_CD8=len(cd),MAIT=int((~conventional).sum()),nonMAIT=int(conventional.sum()),
        naive_n=naive,GZMK_EM_n=em,primary_eligible=naive>=20 and em>=20,full_gene_library_used=True,
        genes19_variable=all(g['variance_gate'] for g in evidence),M0_PASS=all(g['variance_gate'] for g in evidence))
    save_json(d/'M0_receipt.json',result)
    return result,evidence

def m0():
    assert (WORK/'environment_PASS.json').exists()
    rr=[];gg=[]
    # Per-patient sparse reads are parallel; worker outputs are isolated by GSM.
    with ThreadPoolExecutor(max_workers=2) as ex:
        futures=[ex.submit(m0_unit,r) for r in rows(ready('patient_CD8_state_coverage'))]
        for f in as_completed(futures):
            r,g=f.result();rr.append(r);gg.extend(g);log('M0 AUDIT '+r['gsm']+' PASS='+str(r['M0_PASS']))
    rr.sort(key=lambda r:r['gsm']);gg.sort(key=lambda r:(r['gsm'],r['feature_id']))
    save_csv(out('M0_full_count_audit'),rr);save_csv(out('M0_19gene_presence_variance'),gg)
    passed=len(rr)==12 and all(r['M0_PASS'] for r in rr)
    summary=dict(at=stamp(),status='PASS' if passed else 'RETURN / INPUT CONFLICT',n_patients=len(rr),all_author_cells=sum(r['all_author_cells'] for r in rr),
        author_CD8=sum(r['author_CD8'] for r in rr),nonMAIT=sum(r['nonMAIT'] for r in rr),primary_patients=sum(r['primary_eligible'] for r in rr),
        real_complete_counts_read=True,module_analysis_started=False,zero_variance_failures=[g for g in gg if not g['variance_gate']])
    save_json(WORK/'M0_summary.json',summary)
    if not passed:raise RuntimeError('INPUT HOLD: frozen19 variance or integrity gate failed; do not score module')
    assert summary['author_CD8']==13840 and summary['nonMAIT']==12818 and summary['all_author_cells']==53026 and summary['primary_patients']==11
    log('FULL COUNT M0 PASS 12/12; 53026 author /13840 CD8/12818 nonMAIT; module authorized by frozen gate.')

def module():
    import numpy as np,pandas as pd
    from scipy.stats import t
    assert json.loads((WORK/'M0_summary.json').read_text())['status']=='PASS'
    effects=[];states=[];cells=[];corr=[]
    for r in rows(ready('patient_CD8_state_coverage')):
        d=WORK/'patients'/r['gsm'];a=pd.read_csv(d/'author_CD8_cells.csv');v=np.load(d/'fixed19_technical_input.npz')
        c=v['conventional'];x=v['logexpr'][:,c]
        z=(x-x.mean(axis=1,keepdims=True))/x.std(axis=1,ddof=1,keepdims=True)
        up=v['directions']=='UP';assert up.sum()==4 and (~up).sum()==15
        scores=np.full(len(a),np.nan);scores[c]=z[up].mean(0)-z[~up].mean(0)
        a['fixed19_module']=scores;cells.append(a)
        nai=a['annotation_fine'].isin(NAIVE).to_numpy();em=(a['annotation_fine']==EM).to_numpy()
        dn=float(np.median(scores[nai]));de=float(np.median(scores[em]));eligible=int(nai.sum())>=20 and int(em.sum())>=20
        effects.append(dict(patient_unit=r['patient_unit'],gsm=r['gsm'],naive_n=int(nai.sum()),GZMK_EM_n=int(em.sum()),eligible=eligible,
            naive_median=dn,GZMK_EM_median=de,delta_naive_minus_GZMK=dn-de,reason='MAIN' if eligible else 'NAIVE_LT20_DESCRIPTIVE_ONLY'))
        for label,group in a.groupby('annotation_fine',sort=True):
            st=dict(patient_unit=r['patient_unit'],state=label,n=len(group),role='MAIT_SEPARATE_NOT_SCORED' if 'MAIT' in label else 'AUTHOR_NONMAIT_CD8')
            for field in ['full_gene_UMI','nFeature','fixed19_module']:
                vv=group[field].dropna().to_numpy()
                for q in [0,.25,.5,.75,1]:st[field+'_q'+str(q)]=float(np.quantile(vv,q)) if len(vv) else 'NA'
            states.append(st)
        for label,mask in [('author_nonMAIT',c),('author_naive',nai),('author_GZMK_EM',em)]:
            for metric in ['full_gene_UMI','nFeature']:
                val=a.loc[mask,metric].to_numpy();s=scores[mask]
                # Rank correlation coefficient only; no cell-level hypothesis test.
                rho=float(np.corrcoef(pd.Series(val).rank().to_numpy(),pd.Series(s).rank().to_numpy())[0,1]) if len(np.unique(val))>1 and len(np.unique(s))>1 else 'NA'
                corr.append(dict(patient_unit=r['patient_unit'],scope=label,n=int(mask.sum()),metric=metric,spearman_rho=rho,p_value='NOT_TESTED_CELL_LEVEL'))
    save_csv(out('patient_effects'),effects);save_csv(out('patient_author_state_summary'),states);save_csv(out('depth_descriptive_correlations'),corr)
    pd.concat(cells,ignore_index=True).to_csv(out('cell_module_descriptive'),index=False,encoding='utf-8-sig')
    main=[r for r in effects if r['eligible']];delta=np.array([r['delta_naive_minus_GZMK'] for r in main]);n=len(delta)
    assert n==11
    p,den,ext=sign_test(delta);mean=float(delta.mean());se=float(delta.std(ddof=1)/np.sqrt(n));crit=float(t.ppf(.975,n-1))
    loo=[dict(omitted_patient=main[i]['patient_unit'],n=n-1,mean_delta=float(np.delete(delta,i).mean())) for i in range(n)]
    save_csv(out('leave_one_patient_out'),loo)
    gates=dict(direction_at_least70pct=int((delta>0).sum())/n>=.70,mean_positive=mean>0,exact_two_sided_P_le05=p<=.05,all_LOO_positive=all(r['mean_delta']>0 for r in loo))
    result=dict(at=stamp(),n_patients=n,n_positive=int((delta>0).sum()),positive_fraction=float((delta>0).mean()),mean_delta=mean,
        approximate_t95_CI=[mean-crit*se,mean+crit*se],exact_two_sided_patient_signflip_P=p,permutations=den,extreme=ext,
        loo_mean_range=[min(r['mean_delta'] for r in loo),max(r['mean_delta'] for r in loo)],gates=gates,
        status='EXTERNAL_AUTHOR_STATE_MODULE_DIRECTION_SUPPORTED' if all(gates.values()) else 'NO_CLEAR_MODULE_REPLICATION_EVIDENCE',
        level='external author-state background support only; NOT A/B paired replication or Tpex identity',cell_level_tests=False)
    save_json(WORK/'module_primary_result.json',result);log('MODULE COMPLETE '+json.dumps(result,ensure_ascii=False))

def integrity():
    rr=[]
    for r in json.loads((WORK/'protected_before.json').read_text(encoding='utf-8')):
        p=ROOT/r['path'];rr.append({**r,'post_bytes':p.stat().st_size,'post_sha256':sha(p),'unchanged':sha(p)==r['sha256'] and p.stat().st_size==r['bytes']})
    save_csv(out('protected_input_integrity'),rr);assert all(r['unchanged'] for r in rr)
    log('PROTECTED INPUTS UNCHANGED '+str(len(rr)))

def main():
    WORK.mkdir(parents=True,exist_ok=True);sys.path.insert(0,str(WORK/'private_packages'))
    stage=sys.argv[1];log('STAGE START '+stage)
    prior=WORK/f'{stage}.exit.json'
    if prior.exists():
        archive=WORK/'attempt_history'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%f')
        archive.mkdir(parents=True)
        for name in [f'{stage}.exit.json',f'{stage}.error.log']:
            if (WORK/name).exists():shutil.copy2(WORK/name,archive/name)
        shutil.copy2(Path(__file__),archive/Path(__file__).name)
        log('TECHNICAL RESUME: previous receipts preserved at '+str(archive))
    try:
        if stage in ('m0','module'):
            from scipy.io import mmread
            from threadpoolctl import threadpool_limits
            with threadpool_limits(limits=1):globals()[stage]()
        else:globals()[stage]()
        save_json(WORK/f'{stage}.exit.json',dict(at=stamp(),stage=stage,exit_code=0));log('STAGE END '+stage+' exit0')
    except Exception as e:
        trace=traceback.format_exc();(WORK/f'{stage}.error.log').write_text(trace,encoding='utf-8')
        save_json(WORK/f'{stage}.exit.json',dict(at=stamp(),stage=stage,exit_code=1,error=repr(e)))
        log('STAGE STOP '+stage+' '+repr(e));raise
if __name__=='__main__':main()
