"""Descriptive member summaries, independent arithmetic QC and static figures.
No models, enrichment permutations, cross-cohort meta-analysis or added tests.
"""
from pathlib import Path
from collections import defaultdict
import csv,json,math,hashlib,shutil,datetime,statistics,html
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
W=ROOT/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    with (W/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(name,x): (W/name).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def finite(x):
    try:return math.isfinite(float(x))
    except (ValueError,TypeError):return False
qc=[]
def check(name,value):
    qc.append(dict(check=name,pass_=bool(value)))
    assert value,name
catalog=json.loads((W/'inputs/ANALYSIS_CATALOG.json').read_text('utf-8'))
cat={x['analysis_id']:x for x in catalog}
sets=json.loads((W/'inputs/PROPOSED_SENSITIVITY_SETS.json').read_text('utf-8'))
members=read(W/'inputs/IFN_MEMBER_INVENTORY.csv')
old=read(W/'inputs/EXISTING_IFN_RESULTS.csv')
new=read(W/'sensitivity/sensitivity_all_planned.csv')
patients=read(W/'tables/patient_member_long.csv')
mm={(r['analysis_id'],r['gene']):r for r in members}
check('12 planned, 10 tested, 2 NA',len(new)==12 and sum(finite(r['pval']) for r in new)==10)
ps=sorted((float(r['pval']),i) for i,r in enumerate(new) if finite(r['pval']))
qs={};running=1.
for j in range(len(ps),0,-1):
    p,i=ps[j-1];running=min(running,12*p/j);qs[i]=running
for i,r in enumerate(new):
    check('BH n=12 '+str(i),abs(float(r['q_BH_sensitivity'])-qs[i])<1e-12 if i in qs else r['q_BH_sensitivity']=='NA')

coverage=[];es_comp=[];original41=[]
for a in catalog:
    for r in read(ROOT/a['program_path']):original41.append(dict(analysis_id=a['analysis_id'],contrast=a['contrast'],rank_scope=a['rank_scope'],source=a['program_path'],original_row_json=json.dumps(r,ensure_ascii=False)))
for aid in ['GSE314596_TR_Tcm','GSE314596_TR_Tcm_depth']:
    a=cat[aid];rr=read(ROOT/a['rank_path']);rr.sort(key=lambda r:(-float(r['logFC']),r[a['symbol_column']]))
    names=[r[a['symbol_column']] for r in rr];values=np.array([float(r['logFC']) for r in rr]);rankset=set(names)
    check(aid+' rank780 unique finite',len(names)==780 and len(rankset)==780 and np.isfinite(values).all())
    for r in [x for x in new if x['analysis_id']==aid]:
        s=set(sets[r['pathway']]);hits=np.array([g in s for g in names]);n=int(hits.sum())
        check(aid+r['pathway']+' coverage',n==int(r['covered_n']))
        for g in sorted(s):coverage.append(dict(analysis_id=aid,pathway=r['pathway'],gene=g,in_rank=g in rankset,defined_n=len(s),covered_n=n,rank_scope=a['rank_scope']))
        if n<5:
            check(aid+r['pathway']+' explicit NA',r['NES']=='NA' and r['pval']=='NA');continue
        weights=np.abs(values)*hits;walk=np.cumsum(np.where(hits,weights/weights.sum(),-1/(len(values)-n)))
        es=float(walk.max() if walk.max()>-walk.min() else walk.min())
        check(aid+r['pathway']+' independent ES',abs(es-float(r['ES']))<1e-12)
        if r['pathway']=='gamma_full':
            orig=next(x for x in read(ROOT/a['program_path']) if x['pathway']=='HALLMARK_INTERFERON_GAMMA_RESPONSE')
            check(aid+' original ES unchanged',abs(es-float(orig['ES']))<1e-12)
            check(aid+' original leading edge unchanged',r['leading_edge']==orig['leading_edge'])
            es_comp.append(dict(analysis_id=aid,ES_original=orig['ES'],ES_sensitivity=r['ES'],NES_original=orig['NES'],NES_sensitivity=r['NES'],P_original=orig['pval'],P_sensitivity=r['pval'],q_original_family=orig['q_BH_all'],q_new_sensitivity12=r['q_BH_sensitivity'],original_BH_n=orig['BH_family_n'],new_BH_n=12,note='Different prespecified pathway call/null sampling and BH family; original result retained'))
write('sensitivity_coverage_all_members.csv',coverage)
write('sensitivity_all_planned.csv',new)
write('original41_all_analyses_verbatim_rows.csv',original41)
write('original_vs_sensitivity_gamma.csv',es_comp)

# Independent direct-source verification for all long rows, including NA and patient IDs.
grouped=defaultdict(list)
for r in patients:grouped[r['analysis_id']].append(r)
for aid,rows in grouped.items():
    a=cat[aid];rank=read(ROOT/a['rank_path']);delta=read(ROOT/a['delta_path'])
    dk='source_feature_id' if 'source_feature_id' in delta[0] else 'feature_id'
    if 'feature_mapping_path' in a:
        mapping=defaultdict(list)
        for r in read(ROOT/a['feature_mapping_path']):mapping[r['symbol']].append(r['feature_id'])
        lookup={r[a['symbol_column']]:mapping[r[a['symbol_column']]][0] for r in rank}
        check(aid+' unique mapping',all(len(mapping[r[a['symbol_column']]])==1 for r in rank))
    else:
        rk=dk if dk in rank[0] else 'feature_id';lookup={r[a['symbol_column']]:r[rk] for r in rank}
    dd={r[dk]:r for r in delta};ptnames=[k for k in delta[0] if k not in [dk,'symbol','gene']]
    check(aid+' patient count',len(ptnames)==a['patient_pairs'])
    check(aid+' long row cardinality',len(rows)==224*len(ptnames) and len({(r['gene'],r['patient_unit']) for r in rows})==len(rows))
    check(aid+' exact source values',all(r['existing_delta_logCPM']==dd.get(lookup.get(r['gene']),{}).get(r['patient_unit'],'') for r in rows))
    check(aid+' no depth-adjusted claim',all(r['depth_adjusted']=='False' for r in rows))

bygene=defaultdict(list)
for r in patients:bygene[(r['analysis_id'],r['gene'])].append(r)
summary=[]
for (aid,g),rows in sorted(bygene.items()):
    vals=[float(r['existing_delta_logCPM']) for r in rows if finite(r['existing_delta_logCPM'])]
    m=mm[(aid,g)]
    summary.append(dict(analysis_id=aid,contrast=cat[aid]['contrast'],rank_scope=cat[aid]['rank_scope'],gene=g,membership=m['membership'],in_gamma=m['in_gamma'],in_alpha=m['in_alpha'],logFC_existing=m['logFC_existing'],gamma_leading_edge_existing=m['gamma_leading_edge_existing'],existing41_memberships=m['existing41_memberships'],n_patients_planned=cat[aid]['patient_pairs'],n_delta_available=len(vals),n_delta_negative=sum(v<0 for v in vals),n_delta_positive=sum(v>0 for v in vals),n_delta_zero=sum(v==0 for v in vals),median_existing_delta=statistics.median(vals) if vals else 'NA',note='Unadjusted TMM logCPM prior.count=2; descriptive counts only; no new P value'))
write('member_patient_direction_summary.csv',summary)
write('existing_IFN_results_separate_comparisons.csv',old)
write('IFN_member_effects_all_comparisons.csv',members)

crossids=['GSE253903_ABref_C1','GSE246315_ABref_P8','GSE314596_ABref_P16']
cg=[]
for g in sets['gamma_full']:
    rs=[mm[(aid,g)] for aid in crossids];ok=[finite(r['logFC_existing']) for r in rs]
    row=dict(gene=g,covered_in_all_three=all(ok),negative_in_all_three=all(ok) and all(float(r['logFC_existing'])<0 for r in rs),leading_edge_all_three=all(r['gamma_leading_edge_existing']=='True' for r in rs),scope='Existing AB-reference only; GSE246315/GSE314596 restricted to discovery853; not full-background validation')
    for aid,r in zip(crossids,rs):row[aid+'_logFC']=r['logFC_existing'] or 'NA';row[aid+'_leading_edge']=r['gamma_leading_edge_existing']
    cg.append(row)
write('cross_cohort_ABref_gamma_members.csv',cg)

remote=json.loads((W/'receipts/remote_fit_inventory.json').read_text('utf-8'))
block=[]
for aid,a in zip(crossids[1:],remote['analyses']):
    block.append(dict(analysis_id=aid,action='export full nondefinition ranking from original saved QL fit',target=a['root'],status='STOPPED_REQUIRES_EXPLICIT_SAME_MODEL_REBUILD_APPROVAL',reason='No saved full QL fit found in original task tree; GSE314596 pseudobulk RDS contains counts/design only, confirmed by original saveRDS source',completed='read-only remote path inventory successful; existing restricted853 evidence retained',denied=False,new_real_model_count=0))
write('full_background_export_status.csv',block)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
footer='Source: HUMAN_CD8_IFN_FOLLOWUP_01_v1 | patients, not cells | R 4.6.1 / edgeR 4.8.2 / fgsea 1.36.2'
def save(fig,name):
    for ext in ['png','svg','pdf']:fig.savefig(W/'figures'/f'{name}.{ext}',dpi=180,bbox_inches='tight')
    plt.close(fig)
labels=['IFN-gamma (200)','IFN-alpha (97)','Shared (73)','Gamma not alpha (127)','Alpha not gamma (24)','Gamma minus Cai cytotoxic (196)']
fig,axs=plt.subplots(1,2,figsize=(13.7,5.4),sharey=True)
for ax,aid,title in zip(axs,['GSE314596_TR_Tcm','GSE314596_TR_Tcm_depth'],['Main protein gate','Same gate + UMI covariate']):
    rr=[r for r in new if r['analysis_id']==aid]
    for j,r in enumerate(rr):
        if finite(r['NES']):
            ax.plot(float(r['NES']),j,'o',color='#176b87',markersize=7)
            ax.text(-.97,j,f"{r['covered_n']}/{r['defined_n']}   P={float(r['pval']):.4f}   q={float(r['q_BH_sensitivity']):.4f}",va='center',fontsize=9)
        else:ax.text(-1.91,j,'NA: 3/24 covered; minSize=5',va='center',color='#777777')
    ax.set_xlim(-1.95,.02);ax.set_yticks(range(6),labels);ax.set_ylim(5.6,-.6);ax.set_title(title+' | 8 paired patients');ax.set_xlabel('NES (AB minus nonAB)');ax.grid(axis='x',alpha=.15)
fig.suptitle('Prespecified IFN sensitivity: 10 tested, 2 NA; no q < 0.05',fontsize=14)
fig.text(.02,.015,footer+'\nFull 780-gene ranks; 10,000 permutations; one BH family n=12 including the 2 untested items.',fontsize=8)
fig.tight_layout(rect=(0,.10,1,.94));save(fig,'01_sensitivity_all12')

aid='GSE314596_TR_Tcm';genes=[g for g in sets['gamma_full'] if finite(mm[(aid,g)]['logFC_existing'])]
genes.sort(key=lambda g:float(mm[(aid,g)]['logFC_existing']))
pts=list(dict.fromkeys(r['patient_unit'] for r in grouped[aid]));pv={(r['gene'],r['patient_unit']):float(r['existing_delta_logCPM']) for r in grouped[aid] if finite(r['existing_delta_logCPM'])}
arr=np.array([[pv.get((g,p),np.nan) for p in pts] for g in genes]);lim=max(abs(arr.min()),abs(arr.max()))
fig,ax=plt.subplots(figsize=(10,10));im=ax.imshow(arr,cmap='RdBu_r',vmin=-lim,vmax=lim,aspect='auto')
ax.set_yticks(range(len(genes)),[g+(' *' if mm[(aid,g)]['gamma_leading_edge_existing']=='True' else '') for g in genes]);ax.set_xticks(range(len(pts)),pts,rotation=45,ha='right')
ax.set_title('All 28 covered IFN-gamma members | main protein gate\nEach column is one paired patient; * = original leading edge')
fig.colorbar(im,ax=ax,label='Existing AB - nonAB TMM logCPM delta (prior.count=2)')
fig.text(.02,.01,footer+'\nUnadjusted descriptive deltas; no per-patient test, no cell-level inference; all covered members shown.',fontsize=8)
fig.tight_layout(rect=(0,.06,1,1));save(fig,'02_patient_gamma_members')

gall=sorted(g for g in sets['gamma_full'] if any(finite(mm[(aid,g)]['logFC_existing']) for aid in crossids+['GSE314596_TR_Tcm']))
plotids=crossids+['GSE314596_TR_Tcm'];arr=np.array([[float(mm[(a,g)]['logFC_existing']) if finite(mm[(a,g)]['logFC_existing']) else np.nan for a in plotids] for g in gall]);lim=np.nanmax(np.abs(arr))
fig,ax=plt.subplots(figsize=(10,12));cm=plt.get_cmap('RdBu_r').copy();cm.set_bad('#dddddd');im=ax.imshow(arr,cmap=cm,vmin=-lim,vmax=lim,aspect='auto')
ax.set_yticks(range(len(gall)),gall);ax.set_xticks(range(4),['253903 C1\nfull853','246315 P8\nrestricted853','314596 P16\nrestricted853','314596 protein\nfull780'],fontsize=9)
ax.axvline(2.5,color='black',linewidth=2);ax.set_title('Existing IFN-gamma member effects: comparisons kept separate\nLeft: RNA AB-reference | Right: protein-gate AB-nonAB')
fig.colorbar(im,ax=ax,label='Existing paired edgeR log2FC; grey = unavailable')
fig.text(.02,.01,footer+'\nNo pooled NES/P values; RNA references differ; restricted853 columns are not full-background validation.',fontsize=8)
fig.tight_layout(rect=(0,.05,1,1));save(fig,'03_existing_member_directions')

for r in read(W/'inputs/protected_manifest.csv'):check('protected '+r['path'],sha(ROOT/r['path'])==r['sha256_before'])
stats=dict(patient_rows=len(patients),patient_analyses=len(grouped),member_summary_rows=len(summary),cross_common_gamma=sum(x['covered_in_all_three'] for x in cg),cross_all_negative_gamma=sum(x['negative_in_all_three'] for x in cg),cross_common_LE=[x['gene'] for x in cg if x['leading_edge_all_three']],main_le_patients=[{k:r[k] for k in ['gene','n_delta_negative','n_delta_positive','n_delta_available','median_existing_delta']} for r in summary if r['analysis_id']=='GSE314596_TR_Tcm' and r['gamma_leading_edge_existing']=='True'],sensitivity_tested=10,sensitivity_NA=2,sensitivity_q_lt05=sum(float(r['q_BH_sensitivity'])<.05 for r in new if finite(r['q_BH_sensitivity'])),python_versions={'numpy':np.__version__,'matplotlib':matplotlib.__version__},new_DE_models=0,new_GSEA_calls=2)
put('receipts/summary.json',stats)
put('receipts/arithmetic_QC.json',dict(status='PASS',checks=qc,n_checks=len(qc),independence='Same executor, independent Python arithmetic/direct-source joins; not independent external audit',no_extra_real_GSEA=True))
write('figure_sources.csv',[dict(figure='01_sensitivity_all12',source='sensitivity/sensitivity_all_planned.csv',method='paired edgeR logFC ranked fgsea; fixed BH n12',unit='8 paired patients'),dict(figure='02_patient_gamma_members',source='tables/patient_member_long.csv',method='original TMM logCPM prior.count2 deltas; no test',unit='8 paired patients'),dict(figure='03_existing_member_directions',source='inputs/IFN_MEMBER_INVENTORY.csv',method='original paired edgeR coefficients; no pooling/test',unit='7 / 8 / 16 / 8 paired patients')])
print(json.dumps(stats,ensure_ascii=False,indent=2))
