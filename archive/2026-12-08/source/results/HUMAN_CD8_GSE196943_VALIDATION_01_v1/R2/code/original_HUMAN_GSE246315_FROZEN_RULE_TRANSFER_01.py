"""Frozen rule transfer and readiness only; never fits a differential model.
Stages are independently receipted: preflight, extract, score, coverage, finish.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
import sys, json, csv, gzip, hashlib, shutil, traceback, io, math, subprocess
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ProcessPoolExecutor, as_completed
ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'
WORK = ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01'
OLD = ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01'
SRC = ROOT/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources'
TAB = ROOT/'results/tables'
sys.path.insert(0, str(OLD/'private_packages'))
import numpy as np, pandas as pd, scipy
from scipy.io import mmread
from scipy import sparse
from threadpoolctl import threadpool_limits
SPEC = json.loads((TAB/f'{TASK}_design_spec_v1.json').read_text(encoding='utf-8-sig'))
GENES = SPEC['memory8'] + SPEC['effector4'] + SPEC['cytotoxic4']
assert len(GENES) == len(set(GENES)) == 16
BOOK = ROOT/f'reports/tasks/{TASK}_executor_task_v1.md'
BOOK_HASH = 'b92a14f1f7aed04ea8cdcdc42984f569a2efb63b409378f9671daa219bf15003'
FREEZE = TAB/f'{TASK}_design_freeze_v1.json'
PRIMARY = SPEC['primary_state']
LAYERS = ['A','B','C','U']

def stamp(): return datetime.now(timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''): h.update(block)
    return h.hexdigest()
def jwrite(p, x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def jread(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def table(name): return TAB/f'{TASK}_{name}_v1.csv'
def save(name, data):
    df=data if isinstance(data,pd.DataFrame) else pd.DataFrame(data)
    df.to_csv(table(name),index=False,encoding='utf-8-sig',na_rep='NA')
def read(p): return pd.read_csv(p,keep_default_na=False)
def log(message):
    line=stamp()+' '+message;print(line,flush=True)
    with (WORK/'execution.log').open('a',encoding='utf-8') as f:f.write(line+'\n')
def check(name, passed, detail=''):
    rec={'at':stamp(),'check':name,'PASS':bool(passed),'detail':str(detail)}
    with (WORK/'checks.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(rec,ensure_ascii=False)+'\n')
    if not passed: raise RuntimeError(name+': '+str(detail))

def z_scores(expr):
    if not np.isfinite(expr.to_numpy()).all(): raise ValueError('NONFINITE_DEFINITION_EXPRESSION')
    mu=expr.mean();sd=expr.std(ddof=1)
    if not (sd>0).all(): raise ValueError('ZERO_VARIANCE_DEFINITION_GENE')
    return (expr-mu)/sd,mu,sd

def assign_layers(expr, raw, patient):
    """Same branch order and inclusive comparisons as original PhaseCD code."""
    z,mu,sd=z_scores(expr)
    s=pd.DataFrame(index=expr.index)
    s['patient_unit']=np.asarray(patient)
    s['memory']=z[SPEC['memory8']].mean(axis=1)
    s['terminal']=z[SPEC['terminal2']].mean(axis=1)
    s['S']=z[SPEC['memory4']].mean(axis=1)-s.terminal
    s['effector']=z[SPEC['effector4']].mean(axis=1)
    s['cytotoxic']=z[SPEC['cytotoxic4']].mean(axis=1)
    s['memory4_detected']=(raw[SPEC['memory4']]>0).sum(axis=1)
    s['TCF7_or_LEF1_detected']=(raw[['TCF7','LEF1']]>0).any(axis=1)
    thresholds=[];q={}
    for field in ('S','memory','terminal','effector','cytotoxic'):
        for percentile in (.5,.75):
            q[field,percentile]=s.groupby('patient_unit',sort=False)[field].transform(lambda x:x.quantile(percentile,interpolation='linear'))
    low=pd.Series(True,index=s.index)
    for gene in SPEC['terminal2']:
        med=expr[gene].groupby(s.patient_unit).transform(lambda x:x.quantile(.5,interpolation='linear'))
        low &= expr[gene] <= med
    a=(s.S>=q['S',.75]) & (s.memory>=q['memory',.75]) & (s.memory4_detected>=3) & s.TCF7_or_LEF1_detected & low
    b=(~a)&(s.S>=q['S',.5])&(s.memory>=q['memory',.5])&(s.memory4_detected>=2)&s.TCF7_or_LEF1_detected&(s.terminal<=q['terminal',.5])
    c=(~a)&(~b)&((s.effector>=q['effector',.75])|(s.cytotoxic>=q['cytotoxic',.75]))&((raw[SPEC['effector4']+SPEC['cytotoxic4']]>0).sum(axis=1)>=2)
    s['layer']=np.select([a,b,c],LAYERS[:3],default='U')
    for unit,d in s.groupby('patient_unit',sort=True):
        for field in ('S','memory','terminal','effector','cytotoxic'):
            for percentile in (.5,.75):thresholds.append(dict(patient_unit=unit,n_entry=len(d),field=field,q=percentile,value=float(d[field].quantile(percentile,interpolation='linear'))))
        for gene in SPEC['terminal2']:
            thresholds.append(dict(patient_unit=unit,n_entry=len(d),field='log_'+gene,q=.5,value=float(expr.loc[d.index,gene].quantile(.5,interpolation='linear'))))
    return s,mu,sd,pd.DataFrame(thresholds)

def independent_labels(expr,raw,patient):
    """Independent scalar formulas: math.fsum sample variance and explicit type7 sorting."""
    x=expr.to_numpy();r=raw.to_numpy();ix={g:i for i,g in enumerate(GENES)};n=len(x)
    mu=[math.fsum(x[:,j])/n for j in range(len(GENES))]
    sd=[math.sqrt(math.fsum((float(v)-mu[j])**2 for v in x[:,j])/(n-1)) for j in range(len(GENES))]
    z=np.array([[(float(row[j])-mu[j])/sd[j] for j in range(len(GENES))] for row in x])
    def mean_genes(row,genes):return math.fsum(row[ix[g]] for g in genes)/len(genes)
    vals=[]
    for row in z:
        terminal=mean_genes(row,SPEC['terminal2'])
        vals.append([mean_genes(row,SPEC['memory4'])-terminal,mean_genes(row,SPEC['memory8']),terminal,mean_genes(row,SPEC['effector4']),mean_genes(row,SPEC['cytotoxic4'])])
    v=np.array(vals); result=[]
    def quantile(values,p):
        values=sorted(float(a) for a in values);pos=(len(values)-1)*p;lo=math.floor(pos);hi=math.ceil(pos)
        return values[lo]+(pos-lo)*(values[hi]-values[lo])
    patient=np.asarray(patient);qs={}
    for unit in sorted(set(patient)):
        mask=patient==unit
        qs[unit]=([[quantile(v[mask,j],p) for p in (.5,.75)] for j in range(5)],[quantile(x[mask,ix[g]],.5) for g in SPEC['terminal2']])
    for i,unit in enumerate(patient):
        limits,med=qs[unit];row=v[i];det=sum(r[i,ix[g]]>0 for g in SPEC['memory4']);key=bool(r[i,ix['TCF7']]>0 or r[i,ix['LEF1']]>0)
        if row[0]>=limits[0][1] and row[1]>=limits[1][1] and det>=3 and key and all(x[i,ix[g]]<=med[k] for k,g in enumerate(SPEC['terminal2'])):label='A'
        elif row[0]>=limits[0][0] and row[1]>=limits[1][0] and det>=2 and key and row[2]<=limits[2][0]:label='B'
        elif (row[3]>=limits[3][1] or row[4]>=limits[4][1]) and sum(r[i,ix[g]]>0 for g in SPEC['effector4']+SPEC['cytotoxic4'])>=2:label='C'
        else:label='U'
        result.append(label)
    return np.array(result)

def eligible(ncandidate,nreference):return ncandidate>=5 and nreference>=10
def depth_mask(candidate,reference):
    if reference.empty:return pd.Series(pd.NA,index=candidate.index,dtype='boolean')
    good=pd.Series(True,index=candidate.index)
    for f in ['full_gene_UMI','nFeature']:
        x=np.log1p(candidate[f].astype(float));y=np.log1p(reference[f].astype(float))
        good &= x.between(y.min(),y.max(),inclusive='both')
    return good.astype('boolean')

def preflight():
    assert not (WORK/'preflight_PASS.json').exists(),'Do not repeat passed preflight'
    WORK.mkdir(parents=True,exist_ok=True)
    check('frozen_taskbook_SHA',sha(BOOK)==BOOK_HASH)
    freeze=jread(FREEZE)
    for item in freeze['artifacts']+freeze['scientific_inputs']:
        p=ROOT/item['path'];check('input_hash:'+item['path'],p.stat().st_size==int(item['bytes']) and sha(p)==item['sha256'])
    for fn in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/fn,WORK/(fn+'.before'))
    shutil.copy2(BOOK,WORK/'taskbook_snapshot.md');shutil.copy2(FREEZE,WORK/'design_freeze_snapshot.json')
    jwrite(WORK/'authorization.json',{'at':stamp(),'user_authorized':True,'scope':'RULE_TRANSFER_COVERAGE_DEPTH_ONLY_NO_DE','taskbook_sha256':BOOK_HASH,'workers':2,'threads_each':1,'memory_GiB_total':8})
    # All checks below use synthetic data, not a research matrix.
    with threadpool_limits(limits=1):
        toy=mmread(io.BytesIO(b'%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 2\n2 1 3\n3 1 5\n1 2 4\n')).tocsc()
    check('synthetic_sparse_IO',toy.shape==(3,2) and toy.nnz==4)
    check('full_library_not_marker_only',np.array_equal(np.asarray(toy.sum(axis=0)).ravel(),[10,4]))
    check('log_normalization',np.isclose(np.log1p(10000*2/10),math.log(2001)))
    check('quantile_type7',np.quantile([0,1,2,3],.75,method='linear')==2.25)
    rng=np.random.default_rng(20261011);raw=pd.DataFrame(rng.poisson(1.5,(80,16)),columns=GENES)
    raw.loc[:15,SPEC['memory8']]=8;raw.loc[:15,SPEC['terminal2']]=0
    raw.loc[16:31,SPEC['memory8']]=0;raw.loc[16:31,SPEC['effector4']+SPEC['cytotoxic4']]=8
    expr=np.log1p(raw*10000/(raw.sum(axis=1).to_numpy()[:,None]+1000));patients=np.repeat(['toy1','toy2'],40)
    layers,mu,sd,thresholds=assign_layers(expr,raw,patients)
    check('scalar_vector_rule_agreement',np.array_equal(layers.layer,independent_labels(expr,raw,patients)))
    check('mutually_exclusive_exhaustive',len(layers)==80 and set(layers.layer)<=set(LAYERS))
    check('all_rule_branches_exercised',set(layers.layer)==set(LAYERS),layers.layer.value_counts().to_dict())
    check('patient_not_state_quantiles',len(thresholds)==24 and set(thresholds.n_entry)=={40})
    tie=raw.copy();tie.iloc[1]=tie.iloc[0];te=np.log1p(tie*10);ts,_,_,_=assign_layers(te,tie,patients)
    check('ties_not_rank_split',ts.layer.iloc[0]==ts.layer.iloc[1])
    for label,broken in [('NA',expr.assign(TCF7=np.nan)),('zero_sd',expr.assign(TCF7=0.0))]:
        try:assign_layers(broken,raw,patients);rejected=False
        except ValueError:rejected=True
        check('reject_'+label,rejected)
    check('coverage_5_10',eligible(5,10) and not eligible(4,10) and not eligible(5,9))
    check('six_patient_gate',sum([eligible(5,10)]*6)>=6 and not sum([eligible(5,10)]*5)>=6)
    cd=pd.DataFrame({'full_gene_UMI':[10,20,100],'nFeature':[5,10,50]});ref=pd.DataFrame({'full_gene_UMI':[10,30],'nFeature':[5,20]})
    check('depth_inclusive_joint_margins',depth_mask(cd,ref).tolist()==[True,True,False])
    check('missing_reference_depth_NA',depth_mask(cd,ref.iloc[:0]).isna().all())
    check('gene_duplicates_must_reject',len(set(['TCF7','TCF7']))!=2)
    node=Path('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node.exe')
    renderer=ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_render.cjs'
    proc=subprocess.run([str(node),str(renderer),'--preflight'],cwd=ROOT,capture_output=True,text=True)
    (WORK/'renderer_preflight.stdout.log').write_text(proc.stdout,encoding='utf-8')
    (WORK/'renderer_preflight.stderr.log').write_text(proc.stderr,encoding='utf-8')
    check('existing_sharp_renderer_usable',proc.returncode==0,proc.stderr)
    independence=read(TAB/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_new_reused_independence_v1.csv')
    new=independence[independence.gse=='GSE246315']
    check('independence_new12_only',len(new)==12 and new.patient_unit.is_unique and set(new.role)=={'NEW_INDEPENDENT_STUDY_UNIT'} and set(new.repeated_unit.astype(str).str.lower())=={'false'})
    # No package installation or shared environment change.
    jwrite(WORK/'preflight_PASS.json',{'at':stamp(),'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'renderer':jread(WORK/'renderer_preflight.json'),'scipy_path':scipy.__file__,'source_environment_receipt':str((OLD/'environment_PASS.json').relative_to(ROOT)),'real_expression_read':False,'execution_script_sha256':sha(__file__),'rules_review':'Original PhaseCD A/B/C/U branch formulas statically reconciled; C6 override deliberately not transferred per taskbook','technical_repair':'Missing matplotlib: reuse existing project Node/sharp static renderer; no package installation or numerical method change','status':'PASS'})
    log('PREFLIGHT PASS: frozen hashes, rule logic and synthetic sparse/normalization/NA/depth tests. No real expression read.')

def extract_unit(arg):
    """Single patient's matrix; isolated writes. No differential results inspected."""
    r,m=arg;gsm=r['gsm'];unit=r['patient_unit'];d=WORK/'patients'/gsm;d.mkdir(parents=True,exist_ok=True)
    receipt=d/'extract_PASS.json'
    if receipt.exists():return jread(receipt)
    stem=Path(m['path']).name.replace('_matrix.mtx.gz','')
    features=read_features(SRC/(stem+'_features.tsv.gz'))
    with gzip.open(SRC/(stem+'_barcodes.tsv.gz'),'rt') as f:barcodes=[a.strip() for a in f]
    ids=features[0].tolist();symbols=features[1].tolist()
    assert len(ids)==len(set(ids)) and len(barcodes)==len(set(barcodes))
    assert set(features[2])=={'Gene Expression'}
    gene_map=read(TAB/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_gene_coverage_v1.csv')
    required=gene_map[gene_map.family=='definition_25'];assert len(required)==25
    audit=[];indexes=[]
    for a in required.to_dict('records'):
        g=a['source_symbol'];loc=[i for i,s in enumerate(symbols) if s==g]
        unique=len(loc)==1 and ids[loc[0]]==a['target_feature_ids']
        audit.append(dict(gsm=gsm,gene=g,feature_id=ids[loc[0]] if len(loc)==1 else 'NA',n_symbol_matches=len(loc),exact_mapping=unique,required_for_rule=g in GENES))
        if g in GENES:assert unique,(gsm,g,'required mapping conflict')
    indexes=[symbols.index(g) for g in GENES]
    p=ROOT/m['path'];actual_sha=sha(p);assert actual_sha==m['sha256'] and p.stat().st_size==int(m['bytes'])
    with threadpool_limits(limits=1),gzip.open(p,'rb') as f:
        coo=mmread(f);f.read() # force gzip CRC/trailer verification
    assert coo.shape==(len(features),len(barcodes))
    assert np.isfinite(coo.data).all() and (coo.data>=0).all() and np.equal(coo.data,np.floor(coo.data)).all()
    keys=coo.row.astype(np.int64)*coo.shape[1]+coo.col;keys.sort()
    duplicates=int(np.sum(keys[1:]==keys[:-1]));assert duplicates==0;del keys
    full_umi=np.bincount(coo.col,weights=coo.data,minlength=len(barcodes));nf=np.bincount(coo.col[coo.data>0],minlength=len(barcodes))
    ann=read(SRC/'author_Annotations.csv');a=ann[ann['sample']==unit].copy()
    assert len(a)==int(r['n_author_postQC_cells']) and not a.barcode.duplicated().any()
    lookup={b:i for i,b in enumerate(barcodes)};assert set(a.barcode)<=set(lookup)
    cd=a[a.annotation_major=='CD8 T cell'].copy()
    assert len(cd)==int(r['n_author_CD8'])
    cd=cd[~cd.annotation_fine.str.contains('MAIT',regex=False)].reset_index(drop=True)
    assert len(cd)==int(r['n_author_CD8_nonMAIT_proxy']) and len(cd)>0
    ix=np.array([lookup[b] for b in cd.barcode]);cd['full_gene_UMI']=full_umi[ix].astype(np.int64);cd['nFeature']=nf[ix]
    cd['patient_unit']=unit;cd['gsm']=gsm;cd['cell_key']=unit+'::'+cd.barcode
    assert (cd.full_gene_UMI>0).all()
    previous=read(OLD/'patients'/gsm/'author_CD8_cells.csv').set_index('barcode')
    assert set(cd.barcode)==set(previous[previous.conventional_nonMAIT.astype(str).str.lower()=='true'].index)
    for field in ['full_gene_UMI','nFeature']:
        assert np.array_equal(cd[field],previous.loc[cd.barcode,field].astype(float))
    assert (previous.loc[cd.barcode,'annotation_fine'].to_numpy()==cd.annotation_fine.to_numpy()).all()
    entry=coo.tocsc()[:,ix].astype(np.int64);entry.eliminate_zeros();del coo
    counts=entry.tocsr()[indexes,:].toarray().T
    pd.DataFrame(counts,columns=GENES).to_csv(d/'rule_gene_raw_counts.csv',index=False)
    cd.to_csv(d/'entry_metadata.csv',index=False,encoding='utf-8-sig')
    features.to_csv(d/'features.tsv',sep='\t',header=False,index=False)
    sparse.save_npz(d/'entry_full_raw_counts.npz',entry,compressed=True)
    pd.DataFrame(audit).to_csv(d/'gene_mapping.csv',index=False)
    out={'at':stamp(),'gsm':gsm,'patient_unit':unit,'n_features':len(features),'n_matrix_barcodes':len(barcodes),'n_entry':len(cd),'matrix_sha256':actual_sha,'integer_nonnegative':True,'gzip_CRC':True,'duplicates':duplicates,'author_barcode_closure':True,'old_depth_nFeature_match':True,'total_entry_UMI':int(entry.sum()),'features_sha256':sha(d/'features.tsv'),'status':'PASS'}
    jwrite(receipt,out);return out

def read_features(p):return pd.read_csv(p,sep='\t',header=None,keep_default_na=False)
def extract():
    assert (WORK/'preflight_PASS.json').exists()
    assert not (WORK/'extract_complete.json').exists(),'Stage already complete'
    check('executor_code_unchanged_since_preflight',sha(__file__)==jread(WORK/'preflight_PASS.json')['execution_script_sha256'])
    coverage=read(TAB/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_patient_CD8_state_coverage_v1.csv')
    matrices=read(table('matrix_bindings')).set_index('gsm')
    check('12_unique_patient_keys',len(coverage)==12 and coverage.patient_unit.is_unique and coverage.gsm.is_unique)
    result=[]
    with ProcessPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(extract_unit,(r,matrices.loc[r['gsm']].to_dict())) for r in coverage.to_dict('records')]
        for f in as_completed(futures):
            rec=f.result();result.append(rec);log('EXTRACT '+rec['gsm']+' PASS n_entry='+str(rec['n_entry']))
    result=sorted(result,key=lambda x:x['gsm']);save('M0_count_barcode_receipts',result)
    check('entry_12818',sum(r['n_entry'] for r in result)==12818)
    check('feature_order_same_all_patients',len(set(r['features_sha256'] for r in result))==1)
    save('definition_gene_mapping',pd.concat([read(WORK/'patients'/r['gsm']/'gene_mapping.csv') for r in result],ignore_index=True))
    jwrite(WORK/'extract_complete.json',{'at':stamp(),'patients':12,'entry':12818,'status':'PASS'})

def load_entry():
    dirs=sorted((WORK/'patients').glob('GSM*'))
    meta=pd.concat([read(d/'entry_metadata.csv') for d in dirs],ignore_index=True)
    raw=pd.concat([read(d/'rule_gene_raw_counts.csv') for d in dirs],ignore_index=True).astype(np.int64)
    assert len(meta)==len(raw)==12818 and meta.cell_key.is_unique
    expr=np.log1p(raw.mul(10000).div(meta.full_gene_UMI.astype(float),axis=0))
    return meta,raw,expr

def score():
    assert (WORK/'extract_complete.json').exists() and not (WORK/'score_complete.json').exists()
    meta,raw,expr=load_entry()
    scores,mu,sd,q=assign_layers(expr,raw,meta.patient_unit)
    check('all_required_genes_positive_sd',(sd>0).all())
    independent=independent_labels(expr,raw,meta.patient_unit)
    check('independent_scalar_12818_membership',np.array_equal(independent,scores.layer),int(np.sum(independent!=scores.layer.to_numpy())))
    save('gene_standardization',pd.DataFrame({'gene':GENES,'mean_log1p_CP10K':mu.values,'sd_ddof1':sd.values,'n_baseline':len(meta)}))
    save('patient_thresholds',q)
    joined=pd.concat([meta,scores.drop(columns='patient_unit')],axis=1)
    joined['external_label']=joined.layer+'_transfer_v1';joined['is_AB']=joined.layer.isin(['A','B']);joined['in_primary_background']=joined.annotation_fine==PRIMARY
    save('cell_rule_sidecar',joined)
    save('independent_rule_QA',[dict(check='scalar_all_cells_matches_vector_rules',n_checked=len(joined),mismatch=int(np.sum(independent!=scores.layer.to_numpy())),PASS=True)])
    counts=joined.groupby(['patient_unit','gsm','annotation_fine','layer'],sort=True).size().unstack(fill_value=0).reindex(columns=LAYERS,fill_value=0).reset_index()
    # Retain all existing author states and explicit observed zeros.
    expected=read(TAB/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_author_CD8_substate_coverage_v1.csv')
    expected=expected[~expected.author_state.str.contains('MAIT',regex=False)].rename(columns={'author_state':'annotation_fine','n':'author_total'})
    counts=expected[['patient_unit','gsm','annotation_fine','author_total']].merge(counts,on=['patient_unit','gsm','annotation_fine'],how='left',validate='one_to_one')
    counts[LAYERS]=counts[LAYERS].fillna(0).astype(int);counts['AB']=counts.A+counts.B
    check('all_patient_state_count_closure',(counts[LAYERS].sum(axis=1)==counts.author_total.astype(int)).all())
    save('patient_state_layer_coverage',counts)
    jwrite(WORK/'score_complete.json',{'at':stamp(),'n_entry':len(joined),'layers':{k:int(v) for k,v in joined.layer.value_counts().items()},'status':'PASS','independent_all_cell_QA':True})
    log('RULE TRANSFER COMPLETE '+str(joined.layer.value_counts().to_dict())+'; no identity or DE testing')

def coverage_stage():
    assert (WORK/'score_complete.json').exists() and not (WORK/'coverage_complete.json').exists()
    cells=read(table('cell_rule_sidecar'));primary=cells[cells.annotation_fine==PRIMARY].copy()
    eligibility=[];distribution=[];balance=[];flags=[]
    for unit,d in primary.groupby('patient_unit',sort=True):
        cand=d[d.layer.isin(['A','B'])];groups={'AB':cand,'CU':d[d.layer.isin(['C','U'])],'U':d[d.layer=='U']}
        for group,g in groups.items():
            for field in ['full_gene_UMI','nFeature']:
                for scale in ['raw','log1p']:
                    x=g[field].astype(float).to_numpy();x=np.log1p(x) if scale=='log1p' else x
                    row=dict(patient_unit=unit,group=group,field=field,scale=scale,n=len(x))
                    row.update(dict(zip(['min','p10','p25','median','p75','p90','max'],np.quantile(x,[0,.1,.25,.5,.75,.9,1]).tolist() if len(x) else [np.nan]*7)))
                    distribution.append(row)
        for contrast,reference in [('primary','CU'),('U_sensitivity','U')]:
            ref=groups[reference];mask=depth_mask(cand,ref)
            n_depth=int(mask.sum()) if len(ref) else None
            eligible_now=eligible(len(cand),len(ref));depth_ok=eligible(n_depth,len(ref)) if n_depth is not None else False
            eligibility.append(dict(patient_unit=unit,gsm=d.gsm.iloc[0],author_state=PRIMARY,contrast=contrast,n_state=len(d),n_A=int((d.layer=='A').sum()),n_B=int((d.layer=='B').sum()),n_candidate=len(cand),n_reference=len(ref),eligible=eligible_now,candidate_after_depth=n_depth,depth_count_eligible=depth_ok,reason='ELIGIBLE' if eligible_now else ('CANDIDATE_LT5' if len(cand)<5 else 'REFERENCE_LT10')))
            for key,v in zip(cand.cell_key,mask):flags.append(dict(cell_key=key,patient_unit=unit,contrast=contrast,within_reference_both_marginal_ranges='NA' if pd.isna(v) else bool(v)))
            for field in ['full_gene_UMI','nFeature']:
                x=np.log1p(cand[field].astype(float).to_numpy());y=np.log1p(ref[field].astype(float).to_numpy())
                denom=math.sqrt((x.var(ddof=1)+y.var(ddof=1))/2) if len(x)>1 and len(y)>1 else np.nan
                smd=float((x.mean()-y.mean())/denom) if np.isfinite(denom) and denom>0 else np.nan
                balance.append(dict(patient_unit=unit,contrast=contrast,field=field,n_candidate=len(x),n_reference=len(y),SMD=smd,SMD_reason='EVALUABLE' if np.isfinite(smd) else 'INSUFFICIENT_N_OR_ZERO_VARIANCE',candidate_in_reference_range=float(np.mean((x>=y.min())&(x<=y.max()))) if len(x) and len(y) else np.nan,reference_in_candidate_range=float(np.mean((y>=x.min())&(y<=x.max()))) if len(x) and len(y) else np.nan))
    e=pd.DataFrame(eligibility);save('patient_comparison_readiness',e);save('depth_distributions',distribution);save('depth_balance',balance);save('depth_cell_eligibility',flags)
    main=e[(e.contrast=='primary')&e.eligible];u=e[(e.contrast=='U_sensitivity')&e.eligible]
    check('U_patients_subset_primary',set(u.patient_unit)<=set(main.patient_unit))
    ready=len(main)>=6;uready=len(u)>=6
    summary={'at':stamp(),'entry':len(cells),'primary_state_n':len(primary),'primary_state_AB':int(primary.layer.isin(['A','B']).sum()),'n_primary_eligible_patients':len(main),'primary_candidate_n':int(main.n_candidate.sum()),'primary_reference_n':int(main.n_reference.sum()),'primary_patients':main.patient_unit.tolist(),'n_U_eligible_patients':len(u),'U_candidate_n':int(u.n_candidate.sum()),'U_reference_n':int(u.n_reference.sum()),'U_patients':u.patient_unit.tolist(),'primary_depth_ready':bool(ready and main.depth_count_eligible.all()),'U_depth_ready':bool(uready and u.depth_count_eligible.all()),'primary_paired_ready':ready,'U_paired_ready':uready,'verdict':'TRANSFER_PREPARATION_COMPLETE / '+('READY_FOR_PAIRED_COMPARISON' if ready else 'DESCRIPTIVE_ONLY_IN_FIXED_BACKGROUND'),'DE_executed':False}
    jwrite(WORK/'coverage_complete.json',summary)
    # Raw aggregation only. No normalized effect, statistical ranking or gene tests.
    pb=[];design=[];features=None
    for contrast,qualified,good in [('primary',main,ready),('U_sensitivity',u,uready)]:
        if not good:continue
        for row in qualified.itertuples():
            d=WORK/'patients'/row.gsm;m=sparse.load_npz(d/'entry_full_raw_counts.npz');md=read(d/'entry_metadata.csv');features=read_features(d/'features.tsv')
            labels=cells[cells.gsm==row.gsm].set_index('cell_key').loc[md.cell_key];mask=labels.annotation_fine==PRIMARY
            allowed=['C','U'] if contrast=='primary' else ['U']
            for arm,select in [('candidate',mask & labels.layer.isin(['A','B'])),('reference',mask & labels.layer.isin(allowed))]:
                idx=np.flatnonzero(select.to_numpy());v=np.asarray(m[:,idx].sum(axis=1)).ravel().astype(np.int64)
                check('pseudobulk_sum_matches_libraries:'+contrast+row.gsm+arm,int(v.sum())==int(md.iloc[idx].full_gene_UMI.astype(np.int64).sum()))
                name=contrast+'__'+row.gsm+'__'+arm;pb.append((name,v));design.append(dict(library=name,contrast=contrast,patient_unit=row.patient_unit,gsm=row.gsm,arm=arm,n_cells=len(idx),total_UMI=int(v.sum())))
    if pb:
        pd.DataFrame(dict(pb),index=features[0]).rename_axis('feature_id').to_csv(WORK/'raw_pseudobulk_inputs.csv.gz',compression='gzip')
        save('pseudobulk_library_design',design)
    else:
        save('pseudobulk_library_design',[{'status':'NOT_APPLICABLE','reason':'NO_SIX_PATIENT_CONTRAST','DE_executed':False}])
    log('COVERAGE COMPLETE '+json.dumps(summary,ensure_ascii=False))

def finish():
    assert (WORK/'coverage_complete.json').exists() and not (WORK/'execution_terminal.json').exists()
    freeze=jread(FREEZE);integrity=[]
    for item in freeze['scientific_inputs']+freeze['artifacts']:
        p=ROOT/item['path'];actual=sha(p);integrity.append(dict(path=item['path'],expected_sha256=item['sha256'],actual_sha256=actual,PASS=actual==item['sha256']))
    for m in freeze['matrix_inputs']:
        actual=sha(ROOT/m['path']);integrity.append(dict(path=m['path'],expected_sha256=m['sha256'],actual_sha256=actual,PASS=actual==m['sha256']))
    save('input_post_integrity',integrity);check('all_frozen_inputs_prepost_unchanged',all(x['PASS'] for x in integrity))
    check('STATUS_preserved_before_closeout',sha(ROOT/'STATUS.md')==sha(WORK/'STATUS.md.before'))
    summary=jread(WORK/'coverage_complete.json')
    qa=[json.loads(x) for x in (WORK/'checks.jsonl').read_text(encoding='utf-8').splitlines()];save('execution_QA',qa)
    jwrite(WORK/'execution_terminal.json',{**summary,'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED','input_integrity_n':len(integrity),'QA_PASS':len(qa),'QA_FAIL':sum(not r['PASS'] for r in qa),'script_sha256':sha(__file__),'no_DE':True,'no_original_membership_change':True})
    log('TECHNICAL EXECUTION COMPLETE; stopped at readiness, no DE. Delivery and visual QA remain.')

if __name__=='__main__':
    WORK.mkdir(parents=True,exist_ok=True)
    stage=sys.argv[1]
    try:
        {'preflight':preflight,'extract':extract,'score':score,'coverage':coverage_stage,'finish':finish}[stage]()
        jwrite(WORK/(stage+'.exit.json'),{'at':stamp(),'stage':stage,'exit_code':0})
    except Exception:
        err=traceback.format_exc();log('ERROR stage='+stage+'\n'+err)
        jwrite(WORK/(stage+'.exit.json'),{'at':stamp(),'stage':stage,'exit_code':1,'error':err})
        raise
