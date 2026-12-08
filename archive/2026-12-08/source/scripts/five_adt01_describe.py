"""CD95 summary adaptation: target column loop; frozen CLR270; descriptive only.

Source: results/HUMAN_CD8_STATE_DEPTH_01_v1/code/state_depth01_finalize.py,
patient-arm quantiles, paired median differences and background summaries.
No scientific fit, test, threshold, score, or connection in this script.
"""
from pathlib import Path
import argparse, json, hashlib, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R=Path(__file__).resolve().parents[1]
W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
FIELDS=['HLA-DR','HLA-A.B.C','CD74.1','CD38.1','CD69.1']
BACKGROUNDS=['RNA_P16','PROTEIN_TR_TCM']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def summarize(members,export,fields):
    """Preserve planned patient pairs; absent values are missing, never zero."""
    assert not members.duplicated(['background','cell_key']).any()
    assert not export.duplicated(['cell_key','ADT_feature']).any()
    identities=['cell_key','patient_unit','arm']
    expected=members.merge(pd.DataFrame({'ADT_feature':fields}),how='cross')
    m=expected.merge(export,on=identities+['ADT_feature'],how='left',validate='many_to_one')
    arms=[]
    for keys,g in m.groupby(['background','ADT_feature','patient_unit','arm'],sort=True):
        row=dict(zip(['background','ADT_feature','patient_unit','arm'],keys));row['n_cells']=len(g)
        for col in ['raw_count','CLR270']:
            v=g[col];row[col+'_n_observed']=int(v.notna().sum())
            for lab,q in [('q25',.25),('median',.5),('q75',.75)]:
                row[col+'_'+lab]=v.quantile(q) if v.notna().all() else np.nan
        arms.append(row)
    arms=pd.DataFrame(arms);keys=['background','ADT_feature','patient_unit']
    pairs=arms[arms.arm=='candidate'].drop(columns='arm').merge(arms[arms.arm=='reference'].drop(columns='arm'),on=keys,how='outer',validate='one_to_one',suffixes=('_AB','_CU'))
    for col in ['raw_count','CLR270']:
        pairs[col+'_delta_AB_minus_CU']=pairs[col+'_median_AB']-pairs[col+'_median_CU']
    pairs['valid_pair']=pairs.CLR270_delta_AB_minus_CU.notna() & pairs.raw_count_delta_AB_minus_CU.notna()
    summary=[]
    for (bg,f),g in pairs.groupby(['background','ADT_feature']):
        row=dict(background=bg,ADT_feature=f,planned_pairs=len(g),valid_pairs=int(g.valid_pair.sum()),AB_cells=g.n_cells_AB.sum(),CU_cells=g.n_cells_CU.sum())
        for col in ['raw_count','CLR270']:
            d=g.loc[g.valid_pair,col+'_delta_AB_minus_CU']
            for lab,q in [('q25',.25),('median',.5),('q75',.75)]: row[col+'_patient_delta_'+lab]=d.quantile(q) if len(d) else np.nan
            row[col+'_negative_pairs']=int((d<0).sum());row[col+'_positive_pairs']=int((d>0).sum());row[col+'_exact_zero_pairs']=int((d==0).sum())
        summary.append(row)
    return arms,pairs,pd.DataFrame(summary)

def plot(pairs,outdir,fields,synthetic=False):
    outdir.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
    for i,f in enumerate(fields,1):
        z=pairs[pairs.ADT_feature==f]
        fig,axes=plt.subplots(2,2,figsize=(12,9),gridspec_kw={'width_ratios':[1,2]})
        vals=z[['CLR270_median_AB','CLR270_median_CU']].to_numpy(float)
        hi=float(np.nanmax(vals)) if np.isfinite(vals).any() else 1
        ds=z.CLR270_delta_AB_minus_CU.to_numpy(float)
        lim=max(float(np.nanmax(abs(ds))) if np.isfinite(ds).any() else 0,.01)*1.15
        for r,bg in enumerate(BACKGROUNDS):
            g=z[z.background==bg].sort_values('patient_unit');valid=g[g.valid_pair]
            ax,dx=axes[r]
            for t in valid.itertuples(): ax.plot([0,1],[t.CLR270_median_CU,t.CLR270_median_AB],color='#74808b',alpha=.7,marker='o',lw=.9,ms=3)
            ax.set_xticks([0,1],['CU','AB']);ax.set_ylabel('Patient arm median ADT CLR270');ax.set_ylim(-.02*max(hi,.1),max(.05,hi*1.1))
            ax.set_title(f'{bg}: {len(valid)}/{len(g)} valid pairs')
            yy=np.arange(len(g));dx.axvline(0,color='#999999',lw=1)
            dx.scatter(g.CLR270_delta_AB_minus_CU,yy,color='#226b93',s=25)
            dx.set_yticks(yy,g.patient_unit);dx.set_xlim(-lim,lim);dx.set_xlabel('Patient delta: median(AB) - median(CU)');dx.invert_yaxis()
            for y,t in zip(yy,g.itertuples()):
                if not t.valid_pair:dx.text(0,y,'missing',fontsize=8)
        fig.suptitle(('SYNTHETIC INTERFACE TEST - ' if synthetic else '')+f'{f} | GSE314596 descriptive ADT',fontsize=14)
        fig.text(.05,.025,'Unit: patient. Fixed RNA labels / frozen cells; median and IQR (linear/type 7). No new test or P value.\nCLR uses all 270 non-isotype proteins; two backgrounds overlap by 48 cells (not independent validation).\nSource: fixed ADT export; script five_adt01_describe.py; versions in receipt.',fontsize=8)
        fig.tight_layout(rect=(0,.095,1,.96))
        for ext in ['png','pdf']:fig.savefig(outdir/f'{i:02d}_{f}.{ext}',dpi=160)
        plt.close(fig)

def synthetic():
    members=pd.DataFrame([dict(background=bg,patient_unit='TEST',arm=arm,cell_key=f'{arm}{i}') for bg in BACKGROUNDS for arm in ['candidate','reference'] for i in range(3)])
    export=pd.DataFrame([dict(patient_unit='TEST',arm=arm,cell_key=f'{arm}{i}',ADT_feature=f,raw_count=value,CLR270=float(value)) for f in FIELDS for arm,values in [('candidate',[0,2,4]),('reference',[1,3,5])] for i,value in enumerate(values)])
    arms,pairs,agg=summarize(members,export,FIELDS)
    assert len(arms)==20 and len(pairs)==10 and len(agg)==10
    assert (pairs.CLR270_delta_AB_minus_CU==-1).all() and (agg.CLR270_negative_pairs==1).all()
    a=arms[arms.arm=='candidate'];assert (a.CLR270_q25==1).all() and (a.CLR270_q75==3).all()
    zero=export.copy();zero[['raw_count','CLR270']]=0
    _,p,s=summarize(members,zero,FIELDS);assert (s.CLR270_exact_zero_pairs==1).all()
    missing=export.iloc[1:].copy();_,p,s=summarize(members,missing,FIELDS)
    assert (~p.valid_pair).sum()==2 and (s.valid_pairs==0).sum()==2
    dup=pd.concat([export,export.iloc[:1]])
    try:summarize(members,dup,FIELDS)
    except AssertionError:pass
    else:raise AssertionError('duplicate must fail')
    plot(pairs,W/'receipts/SYNTHETIC_FIGURES',[FIELDS[0]],True)
    receipt=dict(status='PASS_SYNTHETIC_ONLY',real_ADT_reads=0,tests=['known paired delta','type7 IQR','exact zero','missing not zero and invalid pair retained','duplicate rejection','PNG/PDF creation'],numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__,real_results_generated=False)
    (W/'receipts/SUMMARY_SYNTHETIC_TEST.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(receipt))

def real():
    cp=W/'adt/COMPLETE.json';assert cp.is_file(),'BLOCKED: no successful five-protein ADT export receipt'
    rec=json.loads(cp.read_text());cfg=json.loads((W/'inputs/RUN_CONFIG.json').read_text())
    assert rec['status']=='COMPLETE' and rec['source_sha256_before']==rec['source_sha256_after']==cfg['ADT_source_sha256']
    assert json.loads((W/'adt/exit.json').read_text())['exit']==0
    ep=W/'adt/FIVE_ADT_EXACT_UNION.csv';assert sha(ep)==rec['result_sha256']
    e=pd.read_csv(ep);t=pd.read_csv(W/'inputs/ADT_TARGET_UNION.csv');m=pd.read_csv(W/'inputs/ADT_FORMAL_MEMBERSHIPS.csv')
    assert len(e)==8485 and set(e.ADT_feature)==set(FIELDS) and rec['CLR_denominator_features']==270
    for f,g in e.groupby('ADT_feature'):
        assert len(g)==1697 and set(g.cell_key)==set(t.cell_key)
        z=t.merge(g,on='cell_key',validate='one_to_one',suffixes=('_target','_export'))
        for col in ['patient_unit','arm','source_cell_key','sampleID']: assert (z[col+'_target']==z[col+'_export']).all()
        assert np.allclose(z.CLR_denominator,z.original_fullprotein_denominator,atol=1e-10,rtol=0)
    assert np.isfinite(e[['raw_count','CLR270','original_fullprotein_denominator']]).all().all()
    assert (e.raw_count>=0).all() and (e.raw_count%1==0).all()
    assert np.allclose(e.CLR270,np.log1p(e.raw_count/e.original_fullprotein_denominator),rtol=0,atol=1e-12)
    arms,pairs,agg=summarize(m,e,FIELDS)
    assert len(arms)==240 and len(pairs)==120 and len(agg)==10 and pairs.valid_pair.all()
    for bg,n,ab,cu in [('RNA_P16',16,903,399),('PROTEIN_TR_TCM',8,98,345)]:
        g=agg[agg.background==bg];assert (g.valid_pairs==n).all() and (g.AB_cells==ab).all() and (g.CU_cells==cu).all()
    for frame,name in [(arms,'FIVE_ADT_PATIENT_ARM_DESCRIPTION.csv'),(pairs,'FIVE_ADT_PATIENT_PAIRED_DELTAS.csv'),(agg,'FIVE_ADT_BACKGROUND_DESCRIPTION.csv')]:frame.to_csv(W/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA')
    plot(pairs,W/'figures',FIELDS)
    (W/'receipts/DESCRIPTION_COMPLETE.json').write_text(json.dumps(dict(status='DESCRIPTIVE_TABLES_PLOTS_CREATED_VISUAL_QA_PENDING',new_tests=0,new_models=0,export_sha256=sha(ep),numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__),indent=2),encoding='utf-8')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['synthetic','run']);args=ap.parse_args()
    synthetic() if args.mode=='synthetic' else real()
    shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
