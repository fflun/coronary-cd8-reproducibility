"""Validate and render fixed numerical outputs; no model fitting or rescoring."""
import json,hashlib,shutil,textwrap,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import hypergeom
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01';D=RUN/'remote'
T=ROOT/'results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01';F=ROOT/'results/figures/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
T.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
checks=[]
def ck(x,name):
 checks.append({'check':name,'pass':bool(x)})
 if not x: raise AssertionError(name)
def read(n):return pd.read_csv(D/n)
complete=json.loads((D/'numeric_complete.json').read_text())
ck(complete['source_pre']==complete['source_post']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','frozen_RDS_receipts')
ck(complete['target']==240 and complete['cohort_cells']==13330,'primary_cohort_counts')
manifest=json.loads((RUN/'collect01_result.json').read_text())['manifest']
ck(all((D/r['name']).stat().st_size==r['bytes'] and hashlib.sha256((D/r['name']).read_bytes()).hexdigest()==r['sha256'] for r in manifest),'remote_delivery_integrity')
freeze=json.loads((RUN/'inputs/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_freeze_v1.json').read_text(encoding='utf-8'))
pres=[]
for item in freeze['scientific_inputs']+[freeze['taskbook'],freeze['controller_acceptance']]:
 p=ROOT/item['path'];ok=p.stat().st_size==item['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==item['sha256'];pres.append(dict(path=str(p),pre=item['sha256'],post=hashlib.sha256(p.read_bytes()).hexdigest(),same=ok))
ck(all(r['same'] for r in pres),'all_frozen_scientific_inputs')
pd.DataFrame(pres).to_csv(T/'input_post_integrity.csv',index=False)
summary=[];des={}
for nm,nref in [('rest',13090),('g6',1233),('g0_3',4051),('g8',401)]:
 df=read(f'DE_10_vs_{nm}.csv');des[nm]=df
 ck(df.gene.is_unique and (df.n_target==240).all() and (df.n_reference==nref).all(),'DE denominator '+nm)
 ck(np.allclose(df.p_val_adj,np.minimum(1,df.p_val*13777),equal_nan=True),'Bonferroni '+nm)
 ck(np.array_equal(df.DE_selected,(df.p_val_adj<.05)&(df.avg_log2FC.abs()>=.25)),'DE selection '+nm)
 elig=read(f'eligibility_10_vs_{nm}.csv')
 ck(len(elig)==13777 and elig.gene.is_unique,'complete feature audit '+nm)
 ck(set(df.gene).issubset(set(elig.loc[elig.min_pct_eligible,'gene'])),'min pct '+nm)
 qa=read(f'QA_10_vs_{nm}.csv');ck(len(qa)==5 and (qa.fc_error<1e-9).all() and (qa.p_error<1e-8).all(),'independent five-gene QA '+nm)
 summary.append(dict(contrast='10_vs_'+nm,target=240,reference=nref,tested=len(df),up=int((df.DE_selected&(df.direction=='up')).sum()),down=int((df.DE_selected&(df.direction=='down')).sum()),annotation_related_selected=int((df.DE_selected&df.annotation_related).sum())))
pd.DataFrame(summary).to_csv(T/'DE_summary.csv',index=False)
ora=read('ORA_all_results.csv');families=read('ORA_family_summary.csv');ck(len(families)==8,'8 families')
for family,dd in ora.groupby('family'):
 p=dd.pvalue.to_numpy();order=np.argsort(p);bh=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);ans=np.empty(len(p));ans[order]=bh
 ck(np.allclose(ans,dd['p.adjust'],rtol=1e-9,atol=1e-12),'independent BH '+family)
 k=dd.Count.to_numpy();a=np.array([list(map(int,s.split('/'))) for s in dd.GeneRatio]);b=np.array([list(map(int,s.split('/'))) for s in dd.BgRatio]);hp=hypergeom.sf(k-1,b[:,1],b[:,0],a[:,1])
 ck(np.allclose(hp,p,rtol=1e-7,atol=1e-12),'independent ORA '+family)
 ck(((b[:,0]>=10)&(b[:,0]<=500)).all(),'term size '+family)
 ck((k==a[:,0]).all(),'hit count '+family)
hits=read('ORA_hit_genes.csv')
hits['prior_evidence_related']=hits.annotation_related|hits.previously_scored|hits.lineage_related
hitflags=hits.groupby(['family','ID']).agg(n_symbols=('gene','nunique'),n_annotation=('annotation_related','sum'),n_previously_scored=('previously_scored','sum'),n_prior_evidence=('prior_evidence_related','sum'),hit_symbols=('gene',lambda x:';'.join(sorted(set(x))))).reset_index()
annotated=ora.merge(hitflags,on=['family','ID'],how='left',validate='one_to_one')
annotated['evidence_grade']=np.where(annotated.n_prior_evidence==annotated.n_symbols,'ANNOTATION_CONSISTENCY',np.where(annotated['p.adjust']<.05,'ADDITIONAL_TRANSCRIPTIONAL_CONTEXT','NO_CLEAR_ADDITIONAL_SIGNAL'))
annotated['interpretation_limit']='RNA state association; source/depth/reference dependent; no causal or Tpex identity inference'
annotated.to_csv(T/'functional_evidence_table.csv',index=False)
unit=read('main_DE_working_unit_descriptive.csv')
ck(np.allclose(unit.delta_mean_logdata,unit.mean_logdata_target-unit.mean_logdata_reference,equal_nan=True),'unit difference arithmetic')
rows=[]
for gene,dd in unit.groupby('gene',sort=False):
 v=dd.dropna(subset=['delta_mean_logdata']);main=des['rest'].set_index('gene').loc[gene];direction=np.sign(main.avg_log2FC)
 other=v[v.sample_id!='sample37']
 rows.append(dict(gene=gene,main_log2FC=main.avg_log2FC,n_evaluable_units=len(v),n_same_direction=int((np.sign(v.delta_mean_logdata)==direction).sum()),n_other_units=len(other),n_other_same_direction=int((np.sign(other.delta_mean_logdata)==direction).sum()),sample37_delta=float(v.loc[v.sample_id=='sample37','delta_mean_logdata'].iloc[0]) if (v.sample_id=='sample37').any() else np.nan,min_target_n=int(v.n_target.min()) if len(v) else None))
pd.DataFrame(rows).to_csv(T/'working_unit_direction_summary.csv',index=False)
effects=None
for nm,df in des.items():
 z=df[['gene','avg_log2FC','p_val_adj','DE_selected']].rename(columns={c:f'{c}_{nm}' for c in ['avg_log2FC','p_val_adj','DE_selected']})
 effects=z if effects is None else effects.merge(z,on='gene',how='outer',validate='one_to_one')
effects.to_csv(T/'fixed_reference_effects.csv',index=False)
for p in D.glob('*.csv'):
 if p.name!='metadata.csv':shutil.copy2(p,T/p.name)
pd.DataFrame(checks).to_csv(T/'local_numeric_QA.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
df=des['rest'];x=df.avg_log2FC;y=-np.log10(np.maximum(df.p_val_adj.to_numpy(),1e-300));sel=df.DE_selected
fig,ax=plt.subplots(figsize=(10,7.5));ax.scatter(x[~sel],y[~sel],s=8,c='#bfc5cb',alpha=.5,rasterized=True)
for dr,col in [('up','#a25b22'),('down','#326884')]:
 ix=sel&(df.direction==dr);ax.scatter(x[ix],y[ix],s=13,c=col,alpha=.75,label=f'{dr}: {ix.sum()}',rasterized=True)
ax.axhline(-np.log10(.05),color='#777777',ls='--',lw=.8)
for val in [-.25,.25]:ax.axvline(val,color='#777777',ls=':',lw=.8)
ax.set(xlabel='Average log2 fold change (group 10 minus other CD8)',ylabel='−log10 Bonferroni-adjusted cell-level P',title='GSE314596 | group 10 vs remaining CD8 states')
ax.legend(frameon=False);fig.text(.08,.035,'240 vs 13,090 cells; sample37 retained. State-description statistics, not independent-patient inference.\nNo depth correction; both annotation-related and other genes shown. Frozen v1.',fontsize=9)
fig.tight_layout(rect=(0,.09,1,1))
for ext in ['png','pdf']:fig.savefig(F/f'01_target_vs_rest_volcano.{ext}',dpi=180)
plt.close(fig)
fig,axes=plt.subplots(3,2,figsize=(16,17));choices=[(f'{dr}_{db}',f'{dr.title()} | GO {label}') for db,label in [('BP','Biological Process'),('CC','Cellular Component'),('MF','Molecular Function')] for dr in ['up','down']]
for ax,(fam,title) in zip(axes.flat,choices):
 dd=annotated[annotated.family==fam].sort_values(['p.adjust','pvalue','ID']).head(5).iloc[::-1].copy()
 ax.set_title(title,loc='left');ax.set_xlabel('Gene ratio among mapped input DE genes')
 if dd.empty:ax.text(.5,.5,'No testable terms',ha='center',transform=ax.transAxes);continue
 ratios=dd.GeneRatio.map(lambda s:int(s.split('/')[0])/int(s.split('/')[1]))
 cols=np.where(dd['p.adjust']<.05,'#326884','#bfc5cb');ax.scatter(ratios,np.arange(len(dd)),s=dd.Count*5+25,c=cols,edgecolors='#3b4248',lw=.5)
 ax.set_yticks(np.arange(len(dd)),['\n'.join(textwrap.wrap(str(s),34)) for s in dd.Description]);ax.set_xlim(left=0)
 ax.grid(axis='x',alpha=.15)
 for i,(_,r) in enumerate(dd.iterrows()):ax.annotate(f" q={r['p.adjust']:.2g}",(ratios.iloc[i],i),xytext=(6,0),textcoords='offset points',va='center',fontsize=8)
 ax.margins(x=.35,y=.2)
fig.suptitle('Group 10 vs other CD8 | fixed GO over-representation',fontsize=15)
fig.text(.04,.025,'Top 5 terms per GO family. Blue: BH < 0.05; grey: not significant. Point area reflects hit count.\nBackground: tested mapped genes. KEGG not evaluated (two resource-download timeouts); not a negative result.\nState-description only: no depth correction, pathway activity or causal inference.',fontsize=10)
fig.tight_layout(rect=(0,.075,1,.96),w_pad=3,h_pad=3)
for ext in ['png','pdf']:fig.savefig(F/f'02_GO_context.{ext}',dpi=180)
plt.close(fig)
(RUN/'local_QA_receipt.json').write_text(json.dumps({'status':'PASS','checks':len(checks),'figure_files':4,'visual_inspection':'PENDING','new_models':0},indent=2))
print(pd.DataFrame(summary).to_string(index=False));print(families.to_string(index=False))
print('QA',len(checks),'PASS; figures awaiting visual inspection')
