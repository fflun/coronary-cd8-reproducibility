from protein_background01_control import *
import pandas as pd,numpy as np,html
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime,timezone
T=W/'tables';F=W/'figures';R=W/'reports';checks=[]
def ck(n,v):
 checks.append(dict(check=n,pass_=bool(v)));assert v,n
def bh(v):
 a=np.asarray(v);idx=np.argsort(a);q=np.empty(len(a));q[idx]=np.minimum(1,np.minimum.accumulate((a[idx]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]);return q
def md(df):
 return '| '+' | '.join(df.columns)+' |\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('| '+' | '.join(str(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))
s=pd.read_csv(T/'branch_summary.csv');cov=pd.read_csv(T/'patient_group_counts.csv');f=pd.read_csv(W/'inputs/cells.csv');g=pd.read_csv(T/'cell_backgrounds.csv.gz');sets=json.loads((W/'inputs/gene_sets41.json').read_text());defs=set(pd.read_csv(W/'inputs/definition.csv').feature_ids)
ck('complete_four_models',json.loads((W/'receipts/RNA_complete.json').read_text())['scientific_models']==4)
ck('frozen_full_entry_labels',len(f)==13330 and f.cell_key.is_unique and len(defs)==25 and len(sets)==41)
ck('frozen_gate_sha',sha(T/'cell_backgrounds.csv.gz')==json.loads((W/'receipts/gates_locked.json').read_text())['cells_sha256'])
for q in json.loads((W/'receipts/protected_input_manifest.json').read_text(encoding='utf8')):ck('protected_'+Path(q['path']).name,sha(Path(q['path']))==q['sha256'])
ck('counts_sha',sha(W/'inputs/raw_RNA_counts.rds')=='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f')
z=g.merge(f[['cell_key','layer']],on='cell_key',validate='one_to_one')
for _,c in cov.iterrows():
 q=z[(z.patient_unit==c.patient_unit)&z[c.branch]]
 ck(c.branch+'_'+c.patient_unit+'_ABCU',all(int((q.layer==a).sum())==c[a] for a in ['A','B','C','U']))
 ck(c.branch+'_'+c.patient_unit+'_eligible',bool(c.eligible)==bool(c.gate_resolved and min(c.AB,c.nonAB)>=5))
targets=[];allpg=[];allres=[]
for _,r in s.iterrows():
 b=r.branch;cb=b.replace('_depth','');c=cov[(cov.branch==cb)&cov.eligible];ck(b+'_patients',len(c)==r.patients);ck(b+'_selected_counts',c.AB.sum()==r.AB and c.nonAB.sum()==r.nonAB)
 if r.status!='COMPLETE':
  d=pd.DataFrame({'pathway':list(sets),'defined_size':[len(v) for v in sets.values()]});d['size']=np.nan;d['NES']=np.nan;d['pval']=np.nan;d['q_BH_all']=np.nan;d['status']=r.status;d['BH_family_n']=0;d.to_csv(T/f'{b}_all41.csv',index=False);d['branch']=b;allpg.append(d)
  targets.append(dict(branch=b,endpoint='HLA-DRB1',status=r.status,effect=np.nan,P=np.nan,q=np.nan,coverage=np.nan));targets.append(dict(branch=b,endpoint='IFNg_RESPONSE',status=r.status,effect=np.nan,P=np.nan,q=np.nan,coverage=np.nan));continue
 de=pd.read_csv(T/f'{b}_all_genes.csv');pg=pd.read_csv(T/f'{b}_all41.csv');ledger=pd.read_csv(T/f'{cb}_all33538_ledger.csv');rank=pd.read_csv(T/f'{b}_full_rank.csv');lib=pd.read_csv(T/f'{b}_library_QC.csv');design=pd.read_csv(T/f'{b}_design.csv')
 ck(b+'_full_expression_ledger',len(ledger)==33538 and set(de.feature_id)==set(ledger.loc[ledger.tested,'feature_id']))
 ck(b+'_no_definition_tests',not(set(de.feature_id)&defs))
 ck(b+'_gene_BH',np.allclose(bh(de.PValue),de.q_BH_all,rtol=1e-10,atol=1e-12))
 ck(b+'_full_rank',set(rank.feature_id)==set(de.feature_id) and np.allclose(rank.logFC,de.set_index('feature_id').loc[rank.feature_id,'logFC']))
 ck(b+'_rank_df',np.linalg.matrix_rank(design.iloc[:,1:].to_numpy())==r['rank'] and len(lib)-r['rank']==r.df and r.df>=5)
 ck(b+'_symmetric_five',lib.n_cells.min()>=5 and len(lib)==r.patients*2)
 ck(b+'_program_BH',np.allclose(bh(pg.loc[pg.eligible,'pval']),pg.loc[pg.eligible,'q_BH_all']))
 ck(b+'_all41',len(pg)==41 and set(pg.pathway)==set(sets))
 for _,pr in pg.iterrows():ck(b+'_'+pr.pathway+'_coverage',len(set(sets[pr.pathway])&set(rank.feature_id))==pr['size'])
 coverage=ledger.merge(de,on='feature_id',how='left',validate='one_to_one');coverage['status']=np.where(coverage.definition25,'EXCLUDED_DEFINITION25',np.where(coverage.filter_pass,'TESTED','LOW_EXPRESSION'));coverage.to_csv(T/f'{b}_all33538_status_effects.csv.gz',index=False)
 h=de[de.feature_id=='HLA-DRB1'];ir=pg[pg.pathway=='HALLMARK_INTERFERON_GAMMA_RESPONSE'].iloc[0]
 targets.append(dict(branch=b,endpoint='HLA-DRB1',status='TESTED' if len(h) else coverage.loc[coverage.feature_id=='HLA-DRB1','status'].iloc[0],effect=float(h.logFC.iloc[0]) if len(h) else np.nan,P=float(h.PValue.iloc[0]) if len(h) else np.nan,q=float(h.q_BH_all.iloc[0]) if len(h) else np.nan,coverage=len(de)))
 targets.append(dict(branch=b,endpoint='IFNg_RESPONSE',status='TESTED' if ir.eligible else 'LOW_COVERAGE',effect=ir.NES,P=ir.pval,q=ir.q_BH_all,coverage=ir['size']))
 de['branch']=b;allres.append(de);pg['branch']=b;allpg.append(pg)
target=pd.DataFrame(targets);target.to_csv(T/'focus_targets.csv',index=False);pd.concat(allpg).to_csv(T/'all_branches_all41.csv',index=False);pd.concat(allres).to_csv(T/'all_branches_tested_genes.csv.gz',index=False)
# Full provenance: official cached source files and current adaptations.
old=ROOT/'results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources'
for n in ['find_DGE_regressBatch.R','gsea_funcs.R','plot_GSEA_from_DGE_file.R','README_code_locations.txt']:
 dest=W/'sources'/('Cai2022_'+n)
 if not dest.exists():shutil.copy2(old/n,dest)
tree=json.loads((W/'sources/ThresholdR_tree.json').read_text());entries=tree.get('tree',[])
for p in (W/'sources').glob('ThresholdR_R_*.R'):
 path='R/'+p.name[len('ThresholdR_R_'):];expected=next(x['sha'] for x in entries if x['path']==path);blob=hashlib.sha1(b'blob '+str(p.stat().st_size).encode()+b'\0'+p.read_bytes()).hexdigest();ck('official_git_blob_'+path,blob==expected)
panel=pd.read_csv(ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/panel_presence.csv');panel.to_csv(T/'full279_panel.csv',index=False)
panel[panel.feature.isin(['CD45RA','CD45RO','CCR7.1','CD27.1','CD28.1','SELL.1'])].to_csv(T/'background_marker_inventory.csv',index=False)
# Optional cohort: panel crosswalk only. Cached RNA95 is not an eligible full-transcriptome input.
optional=[]
for p in (ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients').glob('*/ADT_panel.csv'):
 a=pd.read_csv(p)
 for m in ['CD45RA','CD45RO','CD197']:
  q=a[a.feature_id==m];optional.append(dict(patient=p.parent.name,feature_id=m,present=len(q)==1,symbol=q.symbol.iloc[0] if len(q) else '',analysis_status='NOT_RUN_cached_RNA_only95_no_frozen_AB_in_cached_cell_metadata'))
pd.DataFrame(optional).to_csv(T/'GSE253902_panel_reuse_audit.csv',index=False)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(13,5));bs=list(s.branch)
for ax,e,title in zip(axes,['HLA-DRB1','IFNg_RESPONSE'],['HLA-DRB1 | log2FC','IFN-gamma response | NES']):
 q=target[target.endpoint==e].set_index('branch').loc[bs]
 for i,(b,r) in enumerate(q.iterrows()):
  if np.isfinite(r.effect):ax.scatter(r.effect,i,s=65,facecolor='#206e85' if r.q<.05 else 'white',edgecolor='#206e85');ax.text(r.effect+.06,i+.12,f'q={r.q:.4g}',fontsize=9)
  else:ax.text(0,i,r.status,fontsize=8)
 ax.axvline(0,color='grey',ls=':');ax.set_yticks(range(len(bs)),bs);ax.invert_yaxis();ax.set_title(title);ax.set_xlabel('AB minus nonAB (negative = AB lower)');ax.set_xlim(-2.3,1.6)
fig.suptitle('GSE314596 | patient-paired edgeR 4.8.2 / frozen41 fgsea 1.36.2\nFilled symbols: within-branch BH q < 0.05; low coverage is not a null effect',fontsize=12);fig.tight_layout(rect=(0,0,1,.88));fig.savefig(F/'focus_results.png',dpi=160);fig.savefig(F/'focus_results.pdf');plt.close(fig)
fig,axes=plt.subplots(2,2,figsize=(14,9),sharex=True)
for ax,b in zip(axes.flat,['TR_Tcm','TR_naive','TR_CCR7','Vallejo_Tcm']):
 q=cov[cov.branch==b];x=np.arange(len(q));ax.bar(x-.18,q.AB,.36,color='#267c8e',label='AB');ax.bar(x+.18,q.nonAB,.36,color='#e69d46',label='nonAB');ax.axhline(5,color='black',ls=':',lw=1);ax.set_title(f'{b} | {q.eligible.sum()} eligible patient pairs');ax.set_xticks(x,q.patient_unit,rotation=90,fontsize=7);ax.set_ylabel('Protein-background cells');ax.legend()
fig.suptitle('GSE314596 | frozen labels; all 26 patients; symmetric >=5 per arm');fig.tight_layout();fig.savefig(F/'patient_coverage.png',dpi=150);plt.close(fig)
pg=pd.concat(allpg);pv=pg.pivot(index='pathway',columns='branch',values='NES').reindex(index=list(sets),columns=bs);qv=pg.pivot(index='pathway',columns='branch',values='q_BH_all').reindex_like(pv)
fig,ax=plt.subplots(figsize=(9,14));im=ax.imshow(np.ma.masked_invalid(pv.to_numpy()),cmap='RdBu_r',vmin=-2.5,vmax=2.5,aspect='auto');ax.set_yticks(range(41),[x.replace('HALLMARK_','') for x in pv.index],fontsize=8);ax.set_xticks(range(len(bs)),bs,rotation=35,ha='right');fig.colorbar(im,ax=ax,shrink=.5,label='NES: AB minus nonAB')
for i in range(41):
 for j in range(len(bs)):
  if np.isfinite(qv.iloc[i,j]) and qv.iloc[i,j]<.05:ax.text(j,i,'*',ha='center',va='center')
ax.set_title('GSE314596 | complete frozen41, no P/FC prefilter\nfgsea 1.36.2, 10,000 permutations; * within-branch BH < .05; grey/blank = unavailable',fontsize=11);fig.tight_layout();fig.savefig(F/'all41_results.png',dpi=150);plt.close(fig)
pd.DataFrame(checks).to_csv(T/'arithmetic_QC.csv',index=False);put(W/'receipts/arithmetic_QC.json',dict(status='PASS',checks=len(checks),independent_agent=False,description='Same executor, independent arithmetic path; no model reruns'))
print(target.to_string(index=False));print('QC',len(checks))
