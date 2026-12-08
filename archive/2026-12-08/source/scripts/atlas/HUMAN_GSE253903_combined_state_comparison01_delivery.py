"""Read-back QA, wording correction and static figure delivery; no score/model rerun."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import csv,json,statistics,math,hashlib
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01'
RUN=ROOT/'results/HUMAN_GSE253903_COMBINED_STATE_COMPARISON_01_v1/run01'
TAB=ROOT/'results/tables'; FIG=ROOT/'results/figures'
CHECKS=[]
def path(s):return TAB/f'{TASK}_{s}.csv'
def rows(s):
    with path(s).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(d,s):
    p=path(s)
    if p.exists():raise FileExistsError(p)
    d.to_csv(p,index=False,na_rep='NA',float_format='%.15g')
def check(n,b):
    CHECKS.append(dict(check=n,passed=bool(b)))
    if not b:raise AssertionError(n)
def quant(x,p):
    x=sorted(x); z=(len(x)-1)*p; a=math.floor(z); b=math.ceil(z)
    return x[a]+(x[b]-x[a])*(z-a)
def num(x):return float(x) if x not in ['NA',''] else float('nan')
def close(a,b):return (math.isnan(a) and math.isnan(b)) or math.isclose(a,b,rel_tol=1e-11,abs_tol=1e-11)
cells=rows('cell_sidecar'); groups={}
for r in cells:groups.setdefault((r['patient'],r['cluster']),[]).append(r)
ret=rows('depth_overlap_retention'); keyrows=rows('depth_membership_audit'); pairs=rows('paired_differences')
fields={'memory':'score_memory_progenitor_associated','effector':'score_effector_memory','cytotoxic':'score_cytotoxic','HLAII':'score_HLAII_context','IEG':'score_IEG_context'}
for r in ret:
    if r['eligible5']!='True':continue
    pt,ref=r['patient'],r['reference']; aa=groups[pt,'3']; bb=groups[pt,ref]
    bounds={k:(max(quant([num(x[k]) for x in aa],.1),quant([num(x[k]) for x in bb],.1)),min(quant([num(x[k]) for x in aa],.9),quant([num(x[k]) for x in bb],.9))) for k in ['nCount','nFeature']}
    for k,(lo,hi) in bounds.items():check(f'bounds_{pt}_{ref}_{k}',close(lo,num(r[k+'_lower'])) and close(hi,num(r[k+'_upper'])))
    subsets=[]
    for role,arr in [('C3',aa),('reference',bb)]:
        sub=[x for x in arr if all(lo<=num(x[k])<=hi for k,(lo,hi) in bounds.items())];subsets.append(sub)
        actual={x['cell_key'] for x in keyrows if x['patient']==pt and x['reference']==ref and x['role']==role}
        check(f'depth_keys_{pt}_{ref}_{role}',actual=={x['cell_key'] for x in sub})
        check(f'depth_counts_{pt}_{ref}_{role}',len(sub)==int(num(r[role+'_retained'])))
    ok=min(map(len,subsets))>=3
    check(f'depth_eligibility_{pt}_{ref}',ok==(r['depth_status']=='EVALUABLE'))
    for p in [x for x in pairs if x['patient']==pt and x['reference']==ref]:
        metric=p['metric']
        if not ok:check(f'NA_depth_{pt}_{ref}_{metric}',math.isnan(num(p['depth_delta'])));continue
        vals=[]
        for sub in subsets:
            if metric in fields:vals.append(statistics.median(num(x[fields[metric]]) for x in sub))
            else:
                k='MEH' if metric=='MEH_fraction' else 'TCF7_EH'; vals.append(sum(x[k]=='True' for x in sub)/len(sub))
        check(f'depth_delta_{pt}_{ref}_{metric}',close(vals[0]-vals[1],num(p['depth_delta'])))
codes=pd.read_csv(path('codetection_by_patient_state')); comp=pd.read_csv(path('MEH_marker_composition'))
clusters=[]
for cl in range(7):
    d=codes[codes.cluster==cl]; n=int(d.N.sum()); total=int(d.MEH_n.sum()); narrow=int(d.TCF7_EH_n.sum())
    cc=comp[comp.cluster==cl]; ilonly=int(cc.loc[(cc.TCF7==0)&(cc.LEF1==0)&(cc.IL7R==1),'n'].sum())
    check('composition_closure_'+str(cl),int(cc.n.sum())==total)
    clusters.append(dict(cluster=cl,N=n,MEH=total,MEH_fraction=total/n,TCF7_EH=narrow,TCF7_EH_fraction=narrow/n,IL7R_only_in_M=ilonly,MEH_patients=int((d.MEH_n>0).sum()),represented_patients=int((d.N>0).sum()),patients_with_ge5_cells=int((d.N>=5).sum()),MEH_positive_patients_ge5=int(((d.MEH_n>0)&(d.N>=5)).sum())))
save(pd.DataFrame(clusters),'cluster_combination_summary')
g=pd.read_csv(path('lineage_and_marker_evidence'))
sumg=g.groupby(['cluster','scope','gene'],as_index=False)[['N','n_measured','n_detected']].sum()
sumg['fraction']=sumg.n_detected/sumg.N.replace(0,np.nan)
save(sumg,'lineage_and_marker_cluster_summary')
s=pd.read_csv(path('direction_stability')); s['raw_status']=s.status
s.loc[s.primary_median==0,'status']='NO_NONZERO_PRIMARY_DIRECTION'
s['wording_note']='raw numeric effects unchanged; zero primary median is not inadequate coverage'
save(s,'direction_stability_reviewed')
check('status_correction_only_zero',int((s.raw_status!=s.status).sum())==1)
save(pd.DataFrame(CHECKS),'delivery_numeric_checks')
# Figure 2 revision adds explicit depth N and common x scale, retaining original file.
summary=pd.read_csv(path('effect_summary')); fig,axes=plt.subplots(1,3,figsize=(15,6.1),gridspec_kw={'width_ratios':[1.3,1,1]})
pts=codes.patient.drop_duplicates().tolist();mat=codes.pivot(index='patient',columns='cluster',values='MEH_fraction').reindex(pts)
im=axes[0].imshow(mat.values*100,cmap='Blues',vmin=0,vmax=100,aspect='auto')
for i,pt in enumerate(pts):
    for cl in range(7):
        r=codes[(codes.patient==pt)&(codes.cluster==cl)].iloc[0]
        axes[0].text(cl,i,'NA' if not r.N else f'{int(r.MEH_n)}/{int(r.N)}',ha='center',va='center',fontsize=7,color='white' if r.MEH_fraction>.55 else '#222')
axes[0].set_xticks(range(7),[f'C{i}' for i in range(7)]);axes[0].set_yticks(range(len(pts)),[x.replace('carotid_','P') for x in pts]);axes[0].set_title('Same-cell combination: n / group N')
fig.colorbar(im,ax=axes[0],shrink=.65,pad=.02,label='Combination detected (%)')
names=['primary5','depth_same_patients_full','depth_subset'];colors=['#333333','#c18442','#417e9d'];marks=['o','s','D'];labels=['Memory','GZMK effector','Cytotoxic','HLA-II','Immediate-early']
for ax,ref,nd in zip(axes[1:],[1,0],[2,4]):
    for i,metric in enumerate(fields):
        for j,(scope,c,m) in enumerate(zip(names,colors,marks)):
            r=summary[(summary.reference==ref)&(summary.metric==metric)&(summary.scope==scope)].iloc[0]
            ax.scatter(r.median_delta,i+(j-1)*.16,c=c,marker=m,s=38,label=['Primary (6 patients)',f'Same patients, full ({nd})',f'Depth overlap ({nd})'][j] if i==0 else None)
    ax.axvline(0,c='#888',lw=.8);ax.set_yticks(range(5),labels);ax.invert_yaxis();ax.set_title(f'C3 - C{ref}: depth context');ax.set_xlabel('Equal-patient median difference');ax.grid(axis='x',alpha=.15);ax.set_xlim(-1.1,1.5);ax.legend(loc='best',fontsize=8)
fig.suptitle('Same-cell evidence, source concentration and depth sensitivity',fontsize=14)
fig.text(.02,.015,'M = TCF7/LEF1/IL7R detected; HLA-II = at least 2 of HLA-DRA/HLA-DRB1/CD74. Detection is not identity certification.\nC3: 200/303 cells from carotid_6; C4: 179/241 from carotid_13. C6 remains mixed-RNA unresolved. Depth overlap is not exact matching.\nC3 - C4: 4 primary / 3 depth-evaluable patients (full results in CSV); no symptom/disease tests. design_v1 / run01',fontsize=9)
fig.tight_layout(rect=[0,.14,1,.94])
for ext in ['png','pdf']:
    p=FIG/f'{TASK}_02_combination_depth_v1a.{ext}'
    if p.exists():raise FileExistsError(p)
    fig.savefig(p,dpi=180,bbox_inches='tight')
plt.close(fig)
receipt=dict(at=datetime.now(timezone.utc).isoformat(),status='DELIVERY_NUMERIC_QA_PASS',checks=len(CHECKS),changes=['zero-median status wording in separate reviewed table','figure2 depth patient N and common x scale in separate v1a; original preserved'],original_science_rerun=False,notes=['PS summary probe case-insensitive n/N key conflict corrected to detected/total; no files or calculations changed'])
(RUN/'delivery_receipt.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False),encoding='utf-8')
with (RUN/'execution.log').open('a',encoding='utf-8') as f:f.write(receipt['at']+' '+json.dumps(receipt,ensure_ascii=False)+'\n')
print(json.dumps(receipt)); print(pd.DataFrame(clusters).to_string(index=False))
