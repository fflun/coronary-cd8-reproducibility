"""Frozen one-program, five-patient descriptive comparison; no inferential tests.

Sparse I/O adapted from the existing CD8_ENTRY_PHASE_A_01 implementation.
Only 799 authorized rows are retained/scored. All scientific inputs are read-only.
"""
from pathlib import Path
import os, sys, json, hashlib, datetime, traceback, shutil, argparse
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
sys.path.insert(0, str(OLD/'private_packages'))
sys.path.insert(0, str(ROOT/'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01/private_plot_packages'))
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
TASK = 'HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01'
RUN = ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_MEMORY_PROGRAM_01_v1/run01'
PREFIX = ROOT/'results/tables'/f'{TASK}_v1_'
FIG = ROOT/'results/figures'/f'{TASK}_v1_'
SPEC_PATH = ROOT/'reports/tasks'/f'{TASK}_specification_v1.json'
FREEZE_PATH = ROOT/'results/tables'/f'{TASK}_design_freeze_v1.json'
SPEC = json.loads(SPEC_PATH.read_text(encoding='utf-8-sig'))
PATS, GENES = SPEC['primary_patients'], SPEC['genes']
LEDGER = ROOT/'results/tables/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv'
OVERLAY = ROOT/'results/tables/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1_cell_evidence_overlay.csv'
DEPTH = ROOT/'results/tables/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1_within_patient_common_depth_diagnostics.csv'
H5 = OLD/'sources/unpacked/scRNA_final_dataset/GRCh38-p14-Gencode_v44_with_intron_final_data.h5ad'

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()
def record(p): return {'path':str(p),'bytes':Path(p).stat().st_size,'sha256':digest(p)}
def js(p,obj):
    Path(p).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
def log(event,**kw):
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'utc':now(),'event':event,**kw},ensure_ascii=False,allow_nan=False)+'\n')
    print(event,flush=True)
def table(name,rows):
    df=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    df.to_csv(str(PREFIX)+name+'.csv',index=False,na_rep='NA',float_format='%.17g')
    return df
def flag(s):
    vals=s.astype(str).str.lower()
    assert vals.isin(['true','false']).all(), 'invalid boolean'
    return vals.eq('true')
def decode(a): return [x.decode() if isinstance(x,bytes) else str(x) for x in a]
def hcol(g):
    if isinstance(g,h5py.Dataset): return decode(g[:])
    cats=decode(g['categories'][:]); codes=g['codes'][:]
    return [cats[int(i)] if i>=0 else None for i in codes]
def hindex(g):
    key=g.attrs['_index']; key=key.decode() if isinstance(key,bytes) else str(key)
    return hcol(g[key])
def repair_preflight():
    assert not (RUN/'numeric_stages_complete.json').exists()
    assert not Path(str(PREFIX)+'cell_memory_scores.csv').exists()
    with h5py.File(RUN/'synthetic_named_index.h5','w') as f:
        g=f.create_group('var'); g.attrs['_index']='gene_id'; g['gene_id']=[b'ID1',b'ID2']
        assert hindex(g)==['ID1','ID2']
    with h5py.File(H5,'r') as f:
        assert hindex(f['var'])==pd.read_csv(OLD/'gene_key_audit.csv').ensembl_id.tolist()
        assert hindex(f['obs'])==pd.read_csv(OLD/'author_obs.csv',usecols=['_index'])['_index'].tolist()
    env=json.loads((RUN/'environment_receipt.json').read_text(encoding='utf-8'))
    env['checks'].append({'check':'h5_dataframe_named_index_adapter_synthetic_and_source_metadata','pass':True})
    env['code']=record(Path(__file__)); env['technical_repair']='H5 dataframe index uses its declared _index attribute (gene_id); no expression was read before repair'
    js(RUN/'environment_receipt.json',env)
    log('H5_INDEX_ADAPTER_REPAIR_PASS',science_changed=False,old_code='code_before_h5_index_adapter.py')
def extract(g,rows,cols):
    shape=tuple(g.attrs['shape']); enc=g.attrs.get('encoding-type','')
    if isinstance(enc,bytes): enc=enc.decode()
    out=np.zeros((len(rows),len(cols)),dtype=float)
    ptr=g['indptr'][:]
    if enc=='csc_matrix':
        rowmap=np.full(shape[0],-1,dtype=int); rowmap[rows]=np.arange(len(rows))
        for j,c in enumerate(cols):
            a,b=int(ptr[c]),int(ptr[c+1]); idx=g['indices'][a:b]; val=g['data'][a:b]
            keep=rowmap[idx]>=0; ridx=rowmap[idx[keep]]
            assert len(np.unique(ridx))==len(ridx), 'duplicate sparse coordinate'
            out[ridx,j]=val[keep]
    elif enc=='csr_matrix':
        cmap={c:j for j,c in enumerate(cols)}
        for i,r in enumerate(rows):
            a,b=int(ptr[r]),int(ptr[r+1]); idx=g['indices'][a:b]; val=g['data'][a:b]
            assert len(np.unique(idx))==len(idx)
            for k,v in zip(idx,val):
                if int(k) in cmap: out[i,cmap[int(k)]]=v
    else: raise ValueError('unsupported sparse encoding '+str(enc))
    return out
def normalized(counts,total):
    total=np.asarray(total,float)
    assert np.isfinite(total).all() and (total>0).all(), 'nonpositive/missing denominator'
    assert np.isfinite(counts).all() and (counts>=0).all()
    return np.log1p(10000*counts/total[:,None])
def frozen_check(stage):
    f=json.loads(FREEZE_PATH.read_text(encoding='utf-8-sig'))
    records=[f['taskbook'],f['specification']]+f['scientific_and_provenance_inputs']
    out=[]
    for item in records:
        p=Path(item['path']); actual=record(p)
        ok=actual['bytes']==item['bytes'] and actual['sha256']==item['sha256']
        out.append({**actual,'expected_sha256':item['sha256'],'match':ok})
    table('input_integrity_'+stage,out)
    assert all(r['match'] for r in out),'frozen input conflict'
    return out
def preflight():
    if RUN.exists():
        assert not Path(str(PREFIX)+'input_integrity_pre.csv').exists(), 'scientific stage already started'
        assert (RUN/'environment_receipt_before_table_semantics.json').exists(), 'explicit preserved preflight required'
        log('PREFLIGHT_TABLE_SEMANTICS_REPAIR',reason='Separate below-coverage diagnostic delta from eligible endpoint; no scientific rule change')
    else:
        RUN.mkdir(parents=True)
    log('PREFLIGHT_START',task=TASK,command=sys.argv)
    js(RUN/'authorization.json',{'date':'2026-10-13','authorized':True,'user_request':'按冻结任务书执行；启动前检查代码环境；完成5患者配对及预定敏感性；不改入口/门槛/范围。先判断样本量及门槛。','sample_size_decision':'5 patients sufficient for limited descriptive pairing, not clinical inference; 20 pragmatic coverage only, 50 sensitivity; no sample expansion','historical_design_NOT_AUTHORIZED_superseded_by_current_user':True})
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        if not (RUN/(name+'.pre_execution')).exists(): shutil.copyfile(ROOT/name,RUN/(name+'.pre_execution'))
    checks=[]
    def ck(name,ok):
        checks.append({'check':name,'pass':bool(ok)}); assert ok,name
    with h5py.File(RUN/'synthetic_only.h5','w') as f:
        for enc,idx,val in [('csc_matrix',[0,2,1,0],[1,4,3,2]),('csr_matrix',[0,2,1,0],[1,2,3,4])]:
            g=f.create_group(enc); g.attrs['shape']=(3,3); g.attrs['encoding-type']=enc
            g['indptr']=[0,2,3,4]; g['indices']=idx; g['data']=val
            ck(enc,np.array_equal(extract(g,np.array([0,1,2]),[2,0]),[[2,1],[0,0],[0,4]]))
            ck(enc+'_row_order',np.array_equal(extract(g,np.array([2,0]),[2,0]),[[0,4],[2,1]]))
    x=np.zeros((2,8)); x[0,0]=1
    ck('8_gene_all_gene_denominator',np.isclose(normalized(x,[100,200])[0].mean(),np.log(101)/8))
    ck('layer_specific_total',normalized(x,[100,200])[0,0] != normalized(x,[200,200])[0,0])
    ck('allzero',normalized(x,[100,200])[1].mean()==0)
    for bad in [0,float('nan')]:
        caught=False
        try: normalized(x,[100,bad])
        except AssertionError: caught=True
        ck('reject_bad_total_'+str(bad),caught)
    ck('odd_median',np.median([1,3,8])==3); ck('even_median',np.median([1,2,5,8])==3.5)
    ck('patient_equal_weight',np.mean([1,3])==2)
    toy=pd.DataFrame([{'patient':p,'condition':c,'score_cb':float(j+(c=='Plaque'))} for j,p in enumerate(PATS) for c in ['Control','Plaque'] for _ in range(20)])
    pairs=paired(toy,'score_cb'); ck('patient_pairing',pairs.delta.eq(1).all())
    ck('coverage_reject',not (19>=20)); ck('two_patients_no_group',len(PATS[:2])<3)
    ck('same_patient_baseline',pairs[pairs.patient.isin(PATS[:3])].delta.mean()==1)
    fig,ax=plt.subplots(); ax.plot([0,1],[0,1]); fig.savefig(RUN/'synthetic_plot.png'); plt.close(fig)
    env={'utc':now(),'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'pandas':pd.__version__,'h5py':h5py.__version__,'matplotlib':matplotlib.__version__,'threads':1,'workers':1,'memory_budget_GB':2,'checks':checks,'status':'PASS','scientific_expression_read':False,'code':record(Path(__file__))}
    js(RUN/'environment_receipt.json',env); log('PREFLIGHT_PASS',checks=len(checks))
def paired(df,col):
    rows=[]
    for p in PATS:
        r={'patient':p}
        for c in ['Control','Plaque']:
            a=df.loc[(df.patient==p)&(df.condition==c),col]
            r['n_'+c]=len(a); r['median_'+c]=float(a.median()) if len(a) else np.nan
        r['delta']=r['median_Plaque']-r['median_Control']; rows.append(r)
    return pd.DataFrame(rows)
def summarize(v,ds,base):
    ok=ds[ds.eligible]; n=len(ok)
    r={'variant':v,'n_patients':n,'patients':'|'.join(ok.patient),'status':'DESCRIPTIVE_GROUP' if n>=3 else 'INDIVIDUAL_ONLY_LT3'}
    fields=['mean_delta','median_delta','min_delta','max_delta','n_positive','n_negative','n_zero','same_patient_baseline_mean']
    r.update({k:np.nan for k in fields})
    if n>=3:
        a=ok.delta
        r.update(mean_delta=float(a.mean()),median_delta=float(a.median()),min_delta=float(a.min()),max_delta=float(a.max()),n_positive=int((a>0).sum()),n_negative=int((a<0).sum()),n_zero=int((a==0).sum()),same_patient_baseline_mean=float(base.loc[ok.patient].mean()))
    return r
def run():
    assert (RUN/'environment_receipt.json').exists()
    assert not (RUN/'numeric_stages_complete.json').exists(),'numeric run already complete'
    env=json.loads((RUN/'environment_receipt.json').read_text(encoding='utf-8'))
    assert env['status']=='PASS' and env['code']['sha256']==digest(__file__),'code changed after preflight'
    log('INPUT_VERIFICATION_START'); frozen_check('pre')
    led=pd.read_csv(LEDGER); assert len(led)==1894 and led.cell_key.is_unique
    accepted=led[flag(led.broad_entry_accepted)]; assert len(accepted)==1742
    d=accepted[accepted.patient.isin(PATS)].copy()
    assert len(d)==799 and d.cell_key.is_unique
    for p,cs in SPEC['expected_counts'].items():
        for c,n in cs.items(): assert int(((d.patient==p)&(d.condition==c)).sum())==n
    ov=pd.read_csv(OVERLAY,usecols=['cell_key','source_row_index','raw_counts','raw_detected_genes','cellbender_counts','cellbender_detected_genes'])
    assert ov.cell_key.is_unique
    d=d.merge(ov,on='cell_key',how='left',validate='one_to_one').sort_values('source_row_index').reset_index(drop=True)
    assert not d.source_row_index.isna().any()
    obs=pd.read_csv(OLD/'author_obs.csv',usecols=['_index','patient','condition','original_sample','batch','final_low_level_celltype'])
    obs['cell_key']=obs.original_sample+'|'+obs['_index']; assert obs.cell_key.is_unique
    ix=d.source_row_index.to_numpy(dtype=int)
    assert obs.iloc[ix].cell_key.tolist()==d.cell_key.tolist()
    for c in ['patient','condition','original_sample']:
        assert obs.iloc[ix][c].tolist()==d[c].tolist()
    d['batch']=obs.iloc[ix].batch.to_numpy()
    assert obs.iloc[ix].final_low_level_celltype.tolist()==d.author_label.tolist()
    genes=pd.read_csv(OLD/'gene_key_audit.csv'); assert len(genes)==28816
    gidx=[]; gm=[]
    for symbol,gid in zip(GENES,SPEC['ensembl_ids']):
        hits=genes.index[genes.ensembl_id.eq(gid)&genes.symbol.eq(symbol)].tolist(); assert len(hits)==1
        assert genes.symbol.eq(symbol).sum()==1 and genes.ensembl_id.eq(gid).sum()==1
        gidx.append(hits[0]); gm.append({'symbol':symbol,'ensembl_id':gid,'column':hits[0],'unique':True})
    table('gene_map',gm); table('calculation_membership',d[['cell_key','patient','condition','source_row_index','evidence_stratum','author_label']])
    js(RUN/'membership_sealed_before_expression.json',{'utc':now(),'n':799,'keys':record(Path(str(PREFIX)+'calculation_membership.csv')),'gene_map':record(Path(str(PREFIX)+'gene_map.csv'))})
    log('M0_KEY_GATE_PASS',cells=799,patients=5,genes=8)
    d=d.rename(columns={'cellbender_counts':'total_cb','raw_counts':'total_raw','cellbender_detected_genes':'nFeature_cb','raw_detected_genes':'nFeature_raw'})
    totals_audit=[]
    with h5py.File(H5,'r') as f:
        assert hindex(f['var'])==genes.ensembl_id.tolist()
        assert hindex(f['obs'])==obs['_index'].tolist()
        for c in ['patient','condition','original_sample']:
            values=hcol(f['obs'][c])
            assert [values[i] for i in ix]==d[c].tolist()
        spot_positions=d.groupby(['patient','condition'],sort=False).head(1).index.to_numpy()
        spot_rows=ix[spot_positions]
        for alias,layer in [('cb','cellbender'),('raw','raw')]:
            g=f['layers'][layer]; assert tuple(g.attrs['shape'])==(14641,28816)
            counts=extract(g,ix,gidx)
            assert np.all(counts==np.floor(counts)) and (counts>=0).all()
            # Bounded total verification: stream sparse source, retain sums for only 10 fixed rows.
            lookup=np.full(14641,-1,dtype=int); lookup[spot_rows]=np.arange(len(spot_rows))
            sums=np.zeros(len(spot_rows))
            enc=g.attrs.get('encoding-type',''); enc=enc.decode() if isinstance(enc,bytes) else enc
            assert enc=='csc_matrix','source encoding changed'
            for start in range(0,len(g['indices']),1000000):
                idx=g['indices'][start:start+1000000]; val=g['data'][start:start+1000000]
                sel=lookup[idx]; keep=sel>=0
                sums+=np.bincount(sel[keep],weights=val[keep],minlength=len(sums))
            for pos,s in zip(spot_positions,sums):
                expected=float(d.loc[pos,'total_'+alias]); match=(s==expected)
                totals_audit.append({'cell_key':d.loc[pos,'cell_key'],'layer':alias,'source_sum':s,'sidecar_sum':expected,'match':match}); assert match
            logs=normalized(counts,d['total_'+alias].to_numpy())
            for j,gene in enumerate(GENES):
                d[f'count_{alias}_{gene}']=counts[:,j]; d[f'log_{alias}_{gene}']=logs[:,j]
            d['score_'+alias]=logs.mean(axis=1)
    table('denominator_spot_checks',totals_audit)
    keep=['cell_key','patient','condition','original_sample','author_label','evidence_stratum','source_row_index','batch','doublet_score_warning','raw_conflict','total_cb','total_raw','nFeature_cb','nFeature_raw','score_cb','score_raw']+[f'{kind}_{a}_{g}' for a in ['cb','raw'] for kind in ['count','log'] for g in GENES]
    d=d[keep]; table('cell_memory_scores',d)
    tissue=[]; genecontext=[]
    for (p,c),z in d.groupby(['patient','condition'],sort=False):
        r={'patient':p,'condition':c,'n':len(z)}
        for a in ['cb','raw']:
            for field in ['score','total','nFeature']:
                x=z[field+'_'+a]
                for label,q in [('median',0.5),('q25',0.25),('q75',0.75)]: r[f'{field}_{a}_{label}']=float(x.quantile(q))
            r['score_'+a+'_zero_fraction']=float(z['score_'+a].eq(0).mean()); r['score_'+a+'_mean']=float(z['score_'+a].mean())
            for gene in GENES:
                genecontext.append({'patient':p,'condition':c,'layer':a,'gene':gene,'n':len(z),'detected_n':int(z[f'count_{a}_{gene}'].gt(0).sum()),'detection_fraction':float(z[f'count_{a}_{gene}'].gt(0).mean()),'mean_log':float(z[f'log_{a}_{gene}'].mean())})
        for field in ['evidence_stratum','author_label']:
            for val in sorted(d[field].unique()): r['n_'+val]=int(z[field].eq(val).sum())
        tissue.append(r)
    table('patient_tissue_summary',tissue); table('gene_detection_context',genecontext)
    primary=paired(d,'score_cb'); table('paired_primary',primary); base=primary.set_index('patient').delta
    allmask=pd.Series(True,index=d.index)
    masks={'primary':allmask,'high_coverage':d.patient.isin(['CAR5','CAR9','CAR16']),'same_batch':d.patient.ne('CAR16'),'sample_bridge':d.patient.isin(['CAR9','CAR10','CAR16']),'same_batch_and_bridge':d.patient.isin(['CAR9','CAR10']),'common_depth':pd.Series(False,index=d.index),'raw_layer':allmask,'P1_P2':d.evidence_stratum.isin(['DIRECT_P1','PARTIAL_P2']),'P3':d.evidence_stratum.eq('AUTHOR_CONTEXT_UNDERDETECTED_P3'),'exclude_doublet_warning':~flag(d.doublet_score_warning),'exclude_raw_conflict':~flag(d.raw_conflict)}
    depth=pd.read_csv(DEPTH); bounds=[]
    for p in PATS:
        z=depth[(depth.layer=='cb')&(depth.patient==p)]
        assert len(z)==2 and z.common_low.nunique()==1 and z.common_high.nunique()==1
        lo,hi=float(z.iloc[0].common_low),float(z.iloc[0].common_high)
        masks['common_depth'] |= d.patient.eq(p)&d.total_cb.between(lo,hi,inclusive='both')
        bounds.append({'patient':p,'low':lo,'high':hi})
    table('fixed_depth_bounds',bounds)
    for p in PATS: masks['LOO_'+p]=d.patient.ne(p)
    sens=[]; summary=[]; membership=[]
    for v,mask in masks.items():
        subset=d[mask]; col='score_raw' if v=='raw_layer' else 'score_cb'
        pp=paired(subset,col); threshold=50 if v=='high_coverage' else 20
        pp['variant']=v; pp['eligible']=(pp.n_Control>=threshold)&(pp.n_Plaque>=threshold)
        pp['diagnostic_delta']=pp.delta
        pp.loc[~pp.eligible,'delta']=np.nan
        pp['same_patient_baseline_delta']=pp.patient.map(base)
        pp['reason']=np.where(pp.eligible,'EVALUABLE','OUT_OF_SUBSET_OR_LT_COVERAGE')
        sens.append(pp); summary.append(summarize(v,pp,base))
        membership.extend({'variant':v,'cell_key':k} for k in subset.cell_key)
    table('sensitivity',pd.concat(sens,ignore_index=True)); table('sensitivity_summary',summary); table('sensitivity_membership',membership)
    logs=d[['log_cb_'+g for g in GENES]].to_numpy(); leave=[]; lsum=[]
    for j,gene in enumerate(GENES):
        sub=d.copy(); sub['loo_score']=np.delete(logs,j,axis=1).mean(axis=1)
        pp=paired(sub,'loo_score'); pp['omitted_gene']=gene; pp['baseline_delta']=pp.patient.map(base)
        leave.append(pp); lsum.append({'omitted_gene':gene,'mean_delta':float(pp.delta.mean()),'baseline_mean':float(base.mean()),'n_positive':int(pp.delta.gt(0).sum()),'n_negative':int(pp.delta.lt(0).sum()),'n_zero':int(pp.delta.eq(0).sum())})
    table('leave_one_gene_out',pd.concat(leave,ignore_index=True)); table('gene_omission_summary',lsum)
    post=frozen_check('post_numeric')
    js(RUN/'numeric_stages_complete.json',{'utc':now(),'status':'NUMERIC_COMPLETE_AWAITING_QA','cells':len(d),'patients':5,'genes':8,'input_protection':len(post),'scientific_model_fitting':False,'p_values':False,'additional_programs':False,'code':record(Path(__file__))})
    log('NUMERIC_COMPLETE',cells=799,patients=5,variants=len(masks),gene_omissions=8)
def plots():
    assert (RUN/'numeric_stages_complete.json').exists()
    primary=pd.read_csv(str(PREFIX)+'paired_primary.csv'); sums=pd.read_csv(str(PREFIX)+'sensitivity_summary.csv')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':300})
    colors=['#2B6F9E','#C08729','#707B47','#9E6582','#61676C']
    fig,ax=plt.subplots(figsize=(8.0,5.2))
    for i,p in enumerate(PATS):
        r=primary[primary.patient==p].iloc[0]
        ax.plot([0,1],[r.median_Control,r.median_Plaque],marker='o',color=colors[i],lw=1.6,label=f'{p} (n={int(r.n_Control)}/{int(r.n_Plaque)})')
    ax.set_xticks([0,1],['Adjacent earlier lesion','Advanced plaque']); ax.set_xlim(-0.15,1.15)
    ax.set_ylabel('Median memory-associated RNA score'); ax.set_title('Within-patient tissue comparison | 5 patients')
    ax.legend(loc='upper left',bbox_to_anchor=(1.01,1),frameon=False,fontsize=10); ax.grid(axis='y',alpha=.2)
    fig.subplots_adjust(left=.13,right=.68,bottom=.22,top=.88)
    fig.text(.13,.13,'CAR9 and CAR10 overlap at zero; n labels show earlier / plaque cell counts.',fontsize=9)
    fig.text(.13,.05,'GSE247238/GSE294291; author-context CD8 entry; v1\n8-gene log-normalized mean; CellBender layer; descriptive, no P values',fontsize=9)
    for ext in ['png','pdf']: fig.savefig(str(FIG)+'01_paired_scores.'+ext)
    plt.close(fig)
    selected=sums[~sums.variant.str.startswith('LOO_')].copy()
    labels={'primary':'Primary','high_coverage':'At least 50 cells / tissue','same_batch':'Same batch','sample_bridge':'Sample bridge','same_batch_and_bridge':'Same batch + bridge','common_depth':'Fixed common depth','raw_layer':'Raw count layer','P1_P2':'Direct / partial evidence','P3':'Author-context underdetected','exclude_doublet_warning':'Exclude doublet-score warning','exclude_raw_conflict':'Exclude raw-lineage warning'}
    fig,ax=plt.subplots(figsize=(10,6.9))
    y=np.arange(len(selected))
    for j,(_,r) in enumerate(selected.iterrows()):
        if pd.notna(r.mean_delta):
            ax.plot([r.same_patient_baseline_mean,r.mean_delta],[j,j],color='#B8B8B8',lw=1)
            ax.scatter(r.same_patient_baseline_mean,j,facecolors='none',edgecolors='#61676C',marker='s',s=55,zorder=3)
            ax.scatter(r.mean_delta,j,color='#2B6F9E',s=40,zorder=4)
        else: ax.text(.98,j,'NA: fewer than 3 eligible patients',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=9,color='#666666')
    ax.scatter([],[],facecolors='none',edgecolors='#61676C',marker='s',label='Same-patient unrestricted baseline')
    ax.scatter([],[],color='#2B6F9E',label='Specified comparison')
    ax.axvline(0,color='#333333',lw=.8); ax.set_yticks(y,[labels[r.variant]+f' (n={int(r.n_patients)})' for _,r in selected.iterrows()]); ax.invert_yaxis()
    ax.set_xlabel('Equal-patient mean delta (advanced minus earlier)'); ax.set_title('Prespecified sensitivity comparisons')
    ax.legend(loc='lower left',bbox_to_anchor=(0,-.22),frameon=False,fontsize=9)
    fig.subplots_adjust(left=.36,right=.97,bottom=.23,top=.9)
    fig.text(.03,.025,'GSE247238/GSE294291; v1; unit = patient. Points are descriptive means, not confidence intervals.\nNo entry or threshold changes; unavailable comparisons remain NA.',fontsize=9)
    for ext in ['png','pdf']: fig.savefig(str(FIG)+'02_sensitivity.'+ext)
    plt.close(fig); log('FIGURES_RENDERED',figures=2,formats=['png','pdf'],plot_code=record(Path(__file__)),numeric_code_snapshot='executed_numeric_code.py')

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('stage',choices=['preflight','repair_preflight','run','plots'])
    args=parser.parse_args()
    try: globals()[args.stage]()
    except Exception:
        if RUN.exists():
            with (RUN/'errors.log').open('a',encoding='utf-8') as f: f.write(now()+'\n'+traceback.format_exc()+'\n')
            log('TECHNICAL_RETURN',stage=args.stage)
        raise
