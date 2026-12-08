"""Frozen local descriptive comparison. No inference tests, reclassification or RDS reads."""
import os, sys, json, hashlib, shutil, traceback, platform
from pathlib import Path
from datetime import datetime, timezone
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TASK = 'HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01'
RUN = ROOT/'results/HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01_v1/run01'
TAB = ROOT/'results/tables'
FIG = ROOT/'results/figures'
P = TASK+'_v1_'
READY = ROOT/'results/HUMAN_GSE159677_UP32_READINESS_01_v1'
RP = 'HUMAN-GSE159677-UP32-READINESS-01_v1_'
MP = 'HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_'
PAT = ['Patient_1', 'Patient_2', 'Patient_3']
STATES = ['all_CD8', 'CD8_TEM', 'CD8_TEFF']
PROGS = ['UP32_unique', 'UP32_nonoverlap', 'cytotoxic4']

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def now(): return datetime.now(timezone.utc).isoformat()
def js(obj, name): (RUN/name).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')
def log(event, **kw):
    with (RUN/'execution.jsonl').open('a', encoding='utf-8') as f:
        f.write(json.dumps(dict(time=now(), event=event, **kw), ensure_ascii=False)+'\n')
def table(name, data):
    df = data if isinstance(data, pd.DataFrame) else pd.DataFrame(data)
    dest = TAB/(P+name+'.csv')
    if dest.exists(): raise FileExistsError(dest)
    df.to_csv(dest, index=False, na_rep='NA', encoding='utf-8-sig')
    return df
def meta(p): return dict(path=p.relative_to(ROOT).as_posix(), bytes=p.stat().st_size, sha256=sha(p))
def subset(d, state): return d if state=='all_CD8' else d.loc[d.final_low_level_celltypes==state]

def main():
    if RUN.exists(): raise RuntimeError('Run exists: inspect receipts; never repeat automatically')
    RUN.mkdir(parents=True)
    log('preflight_start', real_expression_read=False)
    # Synthetic checks are independent of research counts/results.
    score = lambda a, t: np.log1p(np.asarray(a)/np.asarray(t)[:, None]*10000).mean(axis=1)
    assert np.allclose(score([[0, 0], [1, 0]], [100, 100]), [0, np.log1p(100)/2])
    assert score([[1, 0]], [100])[0] != score([[1, 0]], [1])[0]
    assert np.median([0, 1, 2, 3]) == 1.5
    assert np.mean([1, -2, 4]) == 1 and np.mean([1, -2, 4]) != np.average([1, -2, 4], weights=[1, 2, 10])
    assert len(list(dict.fromkeys(['SEMA4D', 'SEMA4D']))) == 1
    assert np.isnan(np.nan) and np.nan != 0
    assert np.array_equal((np.array([1, 2, 3, 4])>=2)&(np.array([1, 2, 3, 4])<=3), [False, True, True, False])
    assert 20>=20 and not 19>=20
    syn = pd.DataFrame({'patient':['p2','p1'], 'PA':[1,2], 'AC':[3,5]}).set_index('patient')
    assert syn.loc['p1','AC']-syn.loc['p1','PA'] == 3
    js(dict(status='PASS', time=now(), python=sys.version, executable=sys.executable,
            numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__,
            module_paths={x.__name__:x.__file__ for x in [np,pd,matplotlib]},
            synthetic_check_groups=9, workers=1, threads=1, target_memory_GB=1,
            real_expression_read=False, installation_performed=False,
            runtime_note='Actual available versions recorded, not historical preferred versions; frozen arithmetic unchanged.'), 'environment_preflight.json')
    frozen = json.loads((READY/'task_freeze_record.json').read_text(encoding='utf-8'))
    assert sha(READY/'task_freeze_record.json')=='96877550e4b8229b044436913b55fce240233e616f2bd90210aae81091f5ab3a'
    records = frozen['inputs']+[frozen['taskbook']]
    for r in records:
        p=ROOT/r['path']
        assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'], r['path']
    protected=[meta(ROOT/r['path']) for r in records]
    protected += [meta(READY/'task_freeze_record.json'), meta(ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4c.md')]
    js(protected, 'protected_inputs_pre.json')
    for n in ['PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(ROOT/n, RUN/(n+'.before'))
    js(dict(time=now(), task=TASK, user_authorization='授权执行 HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01，完成上述限定比较后停止验收。',
            historical_taskbook_retained=True, science_unchanged=True, taskbook_sha256=frozen['taskbook']['sha256'],
            script=meta(Path(__file__)), old_admin_status_not_execution_authority=True), 'authorization_and_run_freeze.json')
    log('M0_PASS', frozen_records=17, protected_records=len(protected))

    d = pd.read_csv(READY/'fixed_CD8_program_counts.csv')
    g = pd.read_csv(TAB/(RP+'program_gene_freeze.csv'))
    genes={p:g.loc[g.program==p,'gene'].tolist() for p in PROGS}
    assert [len(genes[p]) for p in PROGS]==[246,236,4]
    assert all(len(set(v))==len(v) for v in genes.values())
    assert set(genes['UP32_unique'])-set(genes['UP32_nonoverlap'])==set('CCR7 LEF1 LTB MAL SELL GZMB PRF1 CCL5 GZMK NKG7'.split())
    canonical=pd.read_csv(TAB/(RP+'UP32_canonical_gene_freeze.csv'))
    assert set(canonical.mapped_gene)==set(genes['UP32_unique'])
    assert len(d)==6450 and d.barcode.is_unique and not d.isna().any().any()
    assert set(d.patient)==set(PAT) and set(d.tissue)=={'AC','PA'}
    assert set(d.final_low_level_celltypes)=={'CD8_TEM','CD8_TEFF'}
    expected={(PAT[0],'PA'):122,(PAT[0],'AC'):1312,(PAT[1],'PA'):882,(PAT[1],'AC'):2904,(PAT[2],'PA'):188,(PAT[2],'AC'):1042}
    assert d.groupby(['patient','tissue']).size().to_dict()==expected
    metadata=['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']
    matrix_genes=[c for c in d.columns if c not in metadata]
    assert len(matrix_genes)==252
    raw=d[matrix_genes].to_numpy(float); total=d.counts_total.to_numpy(float)
    assert np.isfinite(raw).all() and (raw>=0).all() and np.equal(raw,np.floor(raw)).all()
    assert (total>0).all() and np.equal(total,np.floor(total)).all() and (raw.sum(axis=1)<=total).all()
    old=pd.read_csv(TAB/(MP+'cell_memory_scores.csv')).set_index('barcode').loc[d.barcode].reset_index()
    for c in metadata: assert np.array_equal(d[c],old[c]), c
    for c in 'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(): assert np.array_equal(d[c],old[c]), c
    log('input_closure_PASS', cells=len(d), count_features=len(matrix_genes), memory_values_reused=True)
    values=np.log1p(raw/total[:,None]*10000)
    cell=d[metadata].copy()
    for p in PROGS:
        idx=[matrix_genes.index(gene) for gene in genes[p]]
        cell[p]=values[:,idx].mean(axis=1)
        cell[p+'_detected']=(raw[:,idx]>0).sum(axis=1)
    assert int((d[genes['UP32_unique']].sum(axis=0)==0).sum())==29
    cell['memory8_reused']=old.memory_score.to_numpy()
    bounds=pd.read_csv(TAB/(MP+'depth_ranges.csv'))
    mask=np.zeros(len(d),bool)
    for patient in PAT:
        m=(d.patient==patient).to_numpy(copy=True)
        for field in ['counts_total','nFeature']:
            r=bounds[(bounds.patient==patient)&(bounds.field==field)]
            assert len(r)==1
            m &= d[field].between(float(r.iloc[0].common_lower),float(r.iloc[0].common_upper),inclusive='both').to_numpy()
        mask |= m
    cell['in_fixed_depth_overlap']=mask
    table('cell_scores',cell)
    table('depth_bounds_reused',bounds)
    table('gene_denominators', [{'program':p,'n_genes':len(genes[p]),'n_allzero_retained':int((d[genes[p]].sum()==0).sum())} for p in PROGS])

    rows=[]; tissue=[]; composition=[]
    for mode in ['unrestricted','fixed_depth_overlap']:
        data=cell if mode=='unrestricted' else cell[mask]
        for state in STATES:
            a=subset(data,state)
            for (patient,t),unit in a.groupby(['patient','tissue']):
                for prog in PROGS:
                    v=unit[prog]
                    tissue.append(dict(mode=mode,state=state,patient=patient,tissue=t,n=len(unit),program=prog,
                        median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75),mean=v.mean(),
                        zero_fraction=(v==0).mean(),median_detected_genes=unit[prog+'_detected'].median(),
                        counts_median=unit.counts_total.median(),nFeature_median=unit.nFeature.median()))
            for patient in PAT:
                pa=a[(a.patient==patient)&(a.tissue=='PA')]; ac=a[(a.patient==patient)&(a.tissue=='AC')]
                eligible=len(pa)>=20 and len(ac)>=20
                for prog in PROGS:
                    pam=pa[prog].median() if len(pa) else np.nan; acm=ac[prog].median() if len(ac) else np.nan
                    rows.append(dict(mode=mode,state=state,program=prog,patient=patient,PA_n=len(pa),AC_n=len(ac),
                        eligible=eligible,PA_median=pam,AC_median=acm,D=acm-pam if eligible else np.nan,
                        reason='evaluable' if eligible else 'at_least_one_tissue_below_20'))
        for (patient,t),unit in data.groupby(['patient','tissue']):
            for state in STATES[1:]:
                n=int((unit.final_low_level_celltypes==state).sum())
                composition.append(dict(mode=mode,patient=patient,tissue=t,state=state,n=n,total_CD8=len(unit),fraction=n/len(unit)))
    pairs=table('paired_patient', rows)
    table('tissue_scores', tissue); table('state_composition',composition)
    summary=[]
    for (mode,state,prog),a in pairs.groupby(['mode','state','program'],sort=False):
        eligible=a[a.eligible]; full=len(eligible)==3
        summary.append(dict(mode=mode,state=state,program=prog,n_eligible_patients=len(eligible),
            equal_patient_mean_D=eligible.D.mean() if full else np.nan,
            median_D=eligible.D.median() if full else np.nan,min_D=eligible.D.min() if full else np.nan,
            max_D=eligible.D.max() if full else np.nan,up=int((eligible.D>0).sum()),down=int((eligible.D<0).sum()),
            zero=int((eligible.D==0).sum()),reason='three_patients_evaluable' if full else 'group_summary_NA_fewer_than_three'))
    table('group_summary',summary)
    base=pairs[pairs['mode']=='unrestricted'].set_index(['state','program','patient'])
    depth=pairs[pairs['mode']=='fixed_depth_overlap'].copy()
    depth['same_patient_unrestricted_D']=[base.loc[(r.state,r.program,r.patient),'D'] if r.eligible else np.nan for r in depth.itertuples()]
    depth['same_patient_unrestricted_PA_n']=[base.loc[(r.state,r.program,r.patient),'PA_n'] for r in depth.itertuples()]
    depth['same_patient_unrestricted_AC_n']=[base.loc[(r.state,r.program,r.patient),'AC_n'] for r in depth.itertuples()]
    table('depth_coverage_same_patient_baseline',depth)
    main=pairs[(pairs['mode']=='unrestricted')&(pairs.state=='all_CD8')]
    fifty=main.copy(); fifty['eligible_50']=(fifty.PA_n>=50)&(fifty.AC_n>=50)
    assert fifty.eligible_50.all()
    fifty['identical_to_primary_patient_set']=True
    table('minimum50_identity_check',fifty)
    primary=main[main.program=='UP32_unique']
    table('leave_one_patient_out',[dict(omitted_patient=p,remaining_patients=';'.join(x for x in PAT if x!=p),
        n_patients=2,mean_D=primary.loc[primary.patient!=p,'D'].mean(),role='influence_diagnostic_not_independent_confirmation') for p in PAT])
    table('nonoverlap_comparison',pairs[pairs.program.isin(PROGS[:2])])
    # Existing memory summaries linked/copied, never re-scored.
    mem=pd.read_csv(TAB/(MP+'paired_primary.csv')); mem['state']='all_CD8'; mem['source_file']=MP+'paired_primary.csv'
    ms=pd.read_csv(TAB/(MP+'sensitivity_patient.csv')); ms=ms[ms.method.isin(STATES[1:])].copy()
    ms['state']=ms.method; ms['source_file']=MP+'sensitivity_patient.csv'
    mem=pd.concat([mem,ms],ignore_index=True); mem['program']='memory8_reused';mem['mode']='unrestricted'
    table('memory8_reused',mem)
    table('cytotoxic_memory_context',pd.concat([pairs[(pairs['mode']=='unrestricted')&(pairs.program=='cytotoxic4')],mem],ignore_index=True))
    ix=[matrix_genes.index(gene) for gene in genes['UP32_unique']]
    means=values[:,ix].mean(axis=0)
    contribution=pd.DataFrame(dict(gene=genes['UP32_unique'],detected_cells=(raw[:,ix]>0).sum(axis=0),
        all_cells=len(d),mean_log_expression=means,mean_score_contribution=means/246,
        share_of_pooled_mean_score=means/means.sum()))
    contribution=contribution.sort_values('share_of_pooled_mean_score',ascending=False)
    table('pooled_gene_contribution_no_disease_test',contribution)
    log('numeric_complete', paired_rows=len(pairs), no_tests=True)

    # Two frozen static research figures; patient is the displayed unit, no cell P values.
    colors=['#2166AC','#B8860B','#8C510A']; markers=['o','s','^']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,3,figsize=(11.5,4.6),sharey=True)
    for ax,state in zip(axs,STATES):
        a=pairs[(pairs['mode']=='unrestricted')&(pairs.state==state)&(pairs.program=='UP32_unique')]
        for k,p in enumerate(PAT):
            r=a[a.patient==p].iloc[0]
            ax.plot([0,1],[r.PA_median,r.AC_median],color=colors[k],marker=markers[k],label='P'+str(k+1),lw=1.4)
        ax.set_xticks([0,1],['PA: adjacent','AC: core']); ax.set_xlim(-.18,1.18)
        ax.set_title(state.replace('_',' '));ax.grid(axis='y',alpha=.15)
    axs[0].set_ylabel('UP-32 score: tissue median')
    handles,labels=axs[0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper right',bbox_to_anchor=(.97,.94),ncol=3,frameon=False)
    fig.suptitle('GSE159677 | paired UP-32 context (3 patients)',y=.99)
    fig.text(.02,.03,'246 fixed genes; mean log1p(CP10K). Author CD8 labels. PA is not healthy control. No significance testing.\nAC = calcified plaque core; PA = proximal adjacent artery. v1 | 2026-10-13',fontsize=9)
    fig.subplots_adjust(left=.08,right=.98,bottom=.23,top=.79,wspace=.18)
    for ext in ['png','pdf']: fig.savefig(FIG/(P+'01_paired_UP32.'+ext),dpi=220)
    plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(12,5),sharex=False)
    cases=[('unrestricted','UP32_unique','UP32: main'),('unrestricted','UP32_nonoverlap','UP32: 236 genes'),('fixed_depth_overlap','UP32_unique','UP32: depth range')]
    for ax,state in zip(axs,STATES):
        for j,(mode,prog,label) in enumerate(cases):
            a=pairs[(pairs['mode']==mode)&(pairs.state==state)&(pairs.program==prog)]
            for k,p in enumerate(PAT):
                r=a[a.patient==p].iloc[0]; y=j+(k-1)*.14
                if r.eligible: ax.scatter(r.D,y,color=colors[k],marker=markers[k],s=36)
                else: ax.text(.98,y,'P'+str(k+1)+' NA',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=8)
        ax.axvline(0,color='#555555',lw=.8);ax.set_title(state.replace('_',' '))
        ax.set_yticks(range(3),[c[2] for c in cases]);ax.invert_yaxis();ax.set_xlabel('AC - PA median score');ax.grid(axis='x',alpha=.15)
    # Same x-range preserves effect magnitude across states and sensitivity routes.
    displayed=pairs[(pairs.program.isin(PROGS[:2])) & ((pairs['mode']=='unrestricted')|(pairs.program=='UP32_unique'))].D.dropna()
    lo=min(0,float(displayed.min()));hi=max(0,float(displayed.max()));pad=(hi-lo)*.13
    for ax in axs:ax.set_xlim(lo-pad,hi+pad)
    fig.legend(handles,labels,loc='upper right',bbox_to_anchor=(.97,.94),ncol=3,frameon=False)
    fig.suptitle('Fixed sensitivity checks | every patient retained in the display',y=.99)
    fig.text(.02,.025,'NA: at least one tissue has <20 cells after fixed depth restriction. No group mean unless all 3 are evaluable.\nNo new genes/cutoffs, no P values. UP32 scores are overlapping diagnostics, not independent validations. v1',fontsize=9)
    fig.subplots_adjust(left=.15,right=.99,bottom=.23,top=.80,wspace=.70)
    for ext in ['png','pdf']:fig.savefig(FIG/(P+'02_fixed_sensitivity.'+ext),dpi=220)
    plt.close(fig)
    post=[]
    for r in protected:
        actual=meta(ROOT/r['path']);actual['pre_post_same']=actual==r
        assert actual['pre_post_same'],r['path'];post.append(actual)
    js(post,'protected_inputs_post.json')
    js(dict(status='NUMERIC_COMPLETE_AWAITING_ARITHMETIC_AND_VISUAL_QA',time=now(),cells=6450,patients=3,
        paired_rows=len(pairs),protected_unchanged=len(post),taskbook_sha256=frozen['taskbook']['sha256'],
        manuscript_not_modified=True,programs=PROGS,UP32_zero_genes_kept=29,
        pooled_top5_share=float(contribution.head(5).share_of_pooled_mean_score.sum())), 'numeric_receipt.json')
    log('numeric_and_figures_complete', frozen_inputs_unchanged=len(post))
    print(pd.DataFrame(summary).to_string(index=False))

if __name__=='__main__':
    try:main()
    except Exception:
        if RUN.exists():log('ERROR', traceback=traceback.format_exc())
        raise
