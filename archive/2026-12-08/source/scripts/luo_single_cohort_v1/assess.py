from pathlib import Path
import json,hashlib,itertools,os,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.setdefault('OMP_NUM_THREADS','4')
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sklearn.metrics import adjusted_rand_score,silhouette_score
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];TASK='LUO_SINGLE_COHORT_v1';O=R/'results'/TASK/'run01';E=O/'exports';T=R/'results/tables'/TASK;F=R/'results/figures'/TASK
for p in [T,F]:p.mkdir(parents=True,exist_ok=True)
def read(p):
 z=pd.read_csv(p).set_index('barcode');assert z.index.is_unique;return z
def knn(x,k=20):
 k=min(k,len(x)-1);ix=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([v[v!=i][:k] for i,v in enumerate(ix)])
def cross(x,l):
 ix=knn(x);v=(l[ix]!=l[:,None]).mean(1)
 return float(np.mean([v[l==c].mean() for c in np.unique(l)]))
rng=np.random.default_rng(123);sx=rng.normal(size=(70,12));sl=np.repeat([0,1],35)
ds=((sx[:,None]-sx[None,:])**2).sum(2);np.fill_diagonal(ds,np.inf);ii=ds.argsort(axis=1)[:,:20]
assert abs(cross(sx,sl)-(sl[ii]!=sl[:,None]).mean())<1e-12
assert np.allclose(np.log2(1+(np.array([2,4])/10)*1e6),np.log2(1+np.array([200000,400000])))
(O/'local_diagnostic_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_knn_and_aggregate=True,real_input_read=False)))
assert json.loads((E/'worker_finished.json').read_text())['complete']
cfg=json.loads((O/'config.json').read_text());contract=pd.read_csv(O/'marker_contract.csv')
P=R/'results/LUO_TNK_PARENT_v1/run01/collected_final';C=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01/exports';A=R/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
MD={layer:read(E/(layer+'_metadata.csv')) for layer in ['TNK','CD8']};raw={layer:read(E/(layer+'_marker_counts.csv.gz')) for layer in MD}
assert len(MD['TNK'])==6981 and len(MD['CD8'])==2281 and set(MD['CD8'].index)<=set(MD['TNK'].index)
assert MD['TNK'].patient.nunique()==3 and MD['TNK'].sample_batch.nunique()==5
globalTNK=read(P/'human_embedding.csv.gz').loc[MD['TNK'].index];globalCD8=read(C/'refit.csv').loc[MD['CD8'].index]
oldA=read(A/'cell_comparison.csv').loc[MD['CD8'].index,'new_cluster'].str.replace('LUO_V1_','',regex=False)
oldlabels={'TNK':globalTNK.new_cluster.astype(str),'CD8':oldA}
u={'TNK_globalH':globalTNK.iloc[:,1:3].to_numpy(),'CD8_globalH':globalCD8.iloc[:,1:3].to_numpy()}
labs={'TNK_globalH':globalTNK.new_cluster.astype(str),'CD8_globalH':globalCD8.refit_cluster.str.replace('LUO_V1_C','',regex=False)};coords={};summ=[];comp=[];effect=[];patient=[];maps=[];bound=[];genecheck=[];qc=[]
for layer in MD:
 md=MD[layer]
 for arm in ['human','mouse']:
  key=layer+'_'+arm;b=read(E/(key+'_embedding.csv.gz')).loc[md.index];u[key]=b.iloc[:,1:3].to_numpy();labs[key]=b.new_cluster.astype(str)
  dims=30 if arm=='human' else 25
  for sp in ['pca','harmony']:coords[(key,sp)]=read(E/(key+'_'+sp+'.csv.gz')).loc[md.index].iloc[:,:dims].to_numpy()
  for unit,allrows in [('',effect),('_patient',patient)]:
   z=pd.read_csv(E/(key+unit+'_panel_markers.csv'));z['layer']=layer;z['arm']=arm;z['unit']='patient' if unit else 'sample_batch';allrows.append(z)
  for cl in sorted(labs[key].unique(),key=int):
   sub=md[labs[key]==cl];sn=sub.sample_batch.value_counts();pn=sub.patient.value_counts()
   comp.append(dict(layer=layer,arm=arm,cluster=cl,cells=len(sub),samples_ge10=int((sn>=10).sum()),patients_ge10=int((pn>=10).sum()),largest_sample_fraction=float(sn.iloc[0]/len(sub)),largest_patient_fraction=float(pn.iloc[0]/len(sub)),largest_patient=pn.index[0],median_UMI=float(sub.total_counts_shared.median()),median_genes=float(sub.genes_detected_shared.median()),median_mt=float(sub.percent_mt_shared.median())))
  kpc=knn(coords[(key,'pca')]);kh=knn(coords[(key,'harmony')]);over=np.mean([len(set(x)&set(y))/20 for x,y in zip(kpc,kh)])
  for sp in ['pca','harmony']:
   x=coords[(key,sp)];ix=kpc if sp=='pca' else kh;l=oldlabels[layer].to_numpy();sa=md.sample_batch.to_numpy();pa=md.patient.to_numpy()
   sil=silhouette_score(x,l,sample_size=min(2000,len(x)),random_state=20260827)
   summ.append(dict(layer=layer,arm=arm,space=sp,cells=len(x),clusters=labs[key].nunique(),fixed_oldlabel_neighbor_purity=float((l[ix]==l[:,None]).mean()),same_sample_neighbors=float((sa[ix]==sa[:,None]).mean()),same_patient_neighbors=float((pa[ix]==pa[:,None]).mean()),fixed_oldlabel_silhouette=float(sil),PCA_Harmony_neighbor_overlap=float(over)))
   depth=np.log1p(md.total_counts_shared.to_numpy());x0=x[:,:10]-x[:,:10].mean(0);d=depth-depth.mean();pred=d[:,None]*(d@x0)[None,:]/(d@d)
   qc.append(dict(layer=layer,arm=arm,space=sp,depth_R2_first10=float((pred**2).sum()/(x0**2).sum()),max_abs_PC_depth_rho=float(max(abs(spearmanr(x[:,j],depth).statistic) for j in range(x.shape[1])))))
  tab=pd.crosstab(oldlabels[layer],labs[key]);tab.to_csv(T/(key+'_old_crosswalk.csv'))
  for old in tab.index:
   nc=tab.loc[old].idxmax();n=int(tab.loc[old,nc]);maps.append(dict(layer=layer,arm=arm,old_cluster=old,new_cluster=nc,overlap=n,old_cells=int(tab.loc[old].sum()),new_cells=int(tab[nc].sum()),recall=n/tab.loc[old].sum(),precision=n/tab[nc].sum(),jaccard=n/(tab.loc[old].sum()+tab[nc].sum()-n)))
  hvg=set(pd.read_csv(E/(key+'_HVG.csv')).gene)
  for gene in cfg['panel']:genecheck.append(dict(layer=layer,arm=arm,gene=gene,available=gene in raw[layer].columns,in_HVG=gene in hvg))
 # Two methods are allowed to produce different numbers of clusters; ID equality has no biological meaning.
 pd.crosstab(labs[layer+'_human'],labs[layer+'_mouse']).to_csv(T/(layer+'_H_M_crosswalk.csv'))
effect=pd.concat(effect,ignore_index=True);patient=pd.concat(patient,ignore_index=True);composition=pd.DataFrame(comp)
for df,n in [(effect,'sample_marker_evidence'),(patient,'patient_marker_evidence'),(composition,'cluster_sample_patient_QC'),(pd.DataFrame(summ),'neighborhood_metrics'),(pd.DataFrame(qc),'depth_association'),(pd.DataFrame(maps),'old_new_correspondence'),(pd.DataFrame(genecheck),'marker_HVG_coverage')]:df.to_csv(T/(n+'.csv'),index=False)
# Match each H cluster to the most overlapping M cluster, report overlap and marker agreement without forced state merges.
stable=[]
for layer in MD:
 tab=pd.crosstab(labs[layer+'_human'],labs[layer+'_mouse'])
 for cl in tab.index:
  best=tab.loc[cl].idxmax();n=int(tab.loc[cl,best]);j=n/(tab.loc[cl].sum()+tab[best].sum()-n)
  h=patient[(patient.layer==layer)&(patient.arm=='human')&(patient.cluster.astype(str)==cl)].set_index('gene');m=patient[(patient.layer==layer)&(patient.arm=='mouse')&(patient.cluster.astype(str)==best)].set_index('gene')
  for g in sorted(set(h.index)&set(m.index)):
   stable.append(dict(layer=layer,H_cluster=cl,M_cluster=best,jaccard=j,gene=g,H_delta=h.loc[g,'median_delta'],M_delta=m.loc[g,'median_delta'],H_patients=h.loc[g,'matched_batches'],M_patients=m.loc[g,'matched_batches'],H_positive_fraction=h.loc[g,'positive_fraction'],M_positive_fraction=m.loc[g,'positive_fraction'],both_descriptive_positive=bool(h.loc[g,'descriptive_positive'] and m.loc[g,'descriptive_positive'])))
pd.DataFrame(stable).to_csv(T/'H_M_patient_marker_agreement.csv',index=False)
context=[]
for arm in ['human','mouse']:
 lab=labs['TNK_'+arm];md=MD['TNK']
 for cl in sorted(lab.unique(),key=int):
  sub=md[lab==cl];r=raw['TNK'].loc[sub.index]
  context.append(dict(arm=arm,cluster=cl,cells=len(sub),approved_CD8=int(sub.approved_cd8.sum()),approved_CD8_fraction=float(sub.approved_cd8.mean()),previous_T=int((sub.major_type_reviewed=='T').sum()),previous_NK=int((sub.major_type_reviewed=='NK').sum()),CD4_RNA_detected=float((r.CD4>0).mean()),CD8B_RNA_detected=float((r.CD8B>0).mean()),TCF7_RNA_detected=float((r.TCF7>0).mean()),note='RNA detection is descriptive, not a new lineage gate'))
pd.DataFrame(context).to_csv(T/'TNK_existing_CD8_context.csv',index=False)
# Trace the pre-existing CD4/CD8 subtype families, rather than defining new RNA gates.
md=MD['TNK'];typ=md.original_T_subtype.fillna('');mask=typ.str.startswith('CD4_')|typ.str.startswith('CD8_');lab=np.where(typ.str.startswith('CD4_'),'previous_CD4','previous_CD8');tnkbound=[]
for unit in ['ALL',*md.sample_batch.unique(),*md.patient.unique()]:
 ix=mask.to_numpy() if unit=='ALL' else mask.to_numpy()&((md.sample_batch.to_numpy()==unit)|(md.patient.to_numpy()==unit))
 na=int(((lab=='previous_CD4')&ix).sum());nb=int(((lab=='previous_CD8')&ix).sum())
 if min(na,nb)<10:continue
 for arm,sp in itertools.product(['human','mouse'],['pca','harmony']):tnkbound.append(dict(unit=unit,arm=arm,space=sp,previous_CD4=na,previous_CD8=nb,crossing=cross(coords[('TNK_'+arm,sp)][ix],lab[ix]),reference='pre-existing subtype labels, not independent ground truth'))
pd.DataFrame(tnkbound).to_csv(T/'TNK_fixed_CD4_CD8_boundary.csv',index=False)
# Fixed A labels for the three previously disputed boundaries; no label transfer by cluster number.
layer='CD8';md=MD[layer];la=oldA.to_numpy();space={'globalH_PCA':read(C/'pca.csv').loc[md.index].to_numpy(),'globalH_Harmony':globalCD8.iloc[:,3:].to_numpy()}
space.update({arm+'_'+sp:coords[('CD8_'+arm,sp)] for arm in ['human','mouse'] for sp in ['pca','harmony']})
for a,b in [('C1','C3'),('C2','C5'),('C7','C9')]:
 mask=np.isin(la,[a,b]);sizes={v:int((la==v).sum()) for v in [a,b]}
 if min(sizes.values())<10:
  bound.append(dict(pair=a+'/'+b,unit='ALL',version='not_evaluable',reason='fewer than 10 cells on a side',n_a=sizes[a],n_b=sizes[b]));continue
 for unit in ['ALL',*md.sample_batch.unique(),*md.patient.unique()]:
  ix=mask if unit=='ALL' else mask&((md.sample_batch.to_numpy()==unit)|(md.patient.to_numpy()==unit))
  na=int(((la==a)&ix).sum());nb=int(((la==b)&ix).sum())
  if min(na,nb)<10:continue
  for name,x in space.items():bound.append(dict(pair=a+'/'+b,unit=unit,version=name,n_a=na,n_b=nb,crossing=cross(x[ix],la[ix])))
pd.DataFrame(bound).to_csv(T/'fixed_old_boundary.csv',index=False)
flow=pd.DataFrame({'TNK':MD['TNK'].groupby(['sample_batch','patient']).size(),'fixed_CD8':MD['CD8'].groupby(['sample_batch','patient']).size()});flow['outside_fixed_CD8']=flow.TNK-flow.fixed_CD8;flow.to_csv(T/'cell_flow.csv')
# Recheck selected gene sample aggregation against the exported R implementation.
verified=0
for layer in MD:
 r=raw[layer];md=MD[layer]
 for arm in ['human','mouse']:
  lab=labs[layer+'_'+arm];batch=pd.read_csv(E/(layer+'_'+arm+'_panel_by_sample.csv.gz'))
  for row in batch[batch.gene.isin(['TCF7','CD44','CD8B','GZMK'])].itertuples():
   ai=(md.sample_batch==row.sample_batch)&(lab==str(row.cluster));bi=(md.sample_batch==row.sample_batch)&~ai
   delta=np.log2(1+r.loc[ai,row.gene].sum()/r.loc[ai,'library_size'].sum()*1e6)-np.log2(1+r.loc[bi,row.gene].sum()/r.loc[bi,'library_size'].sum()*1e6)
   assert abs(delta-row.delta)<1e-8;verified+=1
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':10})
def save(fig,n):
 fig.text(.01,-.02,'GSE198750 · 5 GSM / 3 patients · LUO_SINGLE_COHORT_v1 · 2026-11-09 · Fixed membership; H30 vs author-parameter transfer',fontsize=7,color='#555555')
 fig.savefig(F/(n+'.png'),dpi=170,bbox_inches='tight');fig.savefig(F/(n+'.pdf'),bbox_inches='tight');plt.close(fig)
def catplot(ax,xy,lab,title,prefix='',labels=True):
 val=np.asarray(lab,dtype=str);cats=sorted(np.unique(val));colors=plt.get_cmap('tab20').colors
 order=np.random.default_rng(20260827).permutation(len(val))
 cmap={c:colors[k%20] for k,c in enumerate(cats)}
 ax.scatter(xy[order,0],xy[order,1],s=3 if len(val)>3000 else 6,c=[cmap[v] for v in val[order]],alpha=.7,rasterized=True)
 for k,c in enumerate(cats):
  ix=order[val[order]==c];ax.scatter([],[],s=6,color=colors[k%20],alpha=.7,label=c)
  if labels:
   med=np.median(xy[ix],axis=0);ax.text(*med,prefix+c,fontsize=8,ha='center',bbox=dict(fc='white',alpha=.65,pad=.5,ec='none'))
 ax.set_title(title);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2');ax.set_xticks([]);ax.set_yticks([]);ax.set_aspect('equal',adjustable='datalim')
fig,axs=plt.subplots(2,3,figsize=(15,9))
for j,layer in enumerate(MD):
 for k,arm in enumerate(['globalH','human','mouse']):catplot(axs[j,k],u[layer+'_'+arm],labs[layer+'_'+arm],f'{layer} · '+{'globalH':'全队列H坐标裁切','human':'单队列H30适配','mouse':'单队列作者代码迁移'}[arm]+f'\nn={len(MD[layer])}',{'globalH':'G','human':'H','mouse':'M'}[arm])
fig.suptitle('GSE198750｜5测序样本、3患者｜簇编号与颜色仅在各版本内有效',fontsize=14);fig.tight_layout();save(fig,'01_两层三版聚类')
fig,axs=plt.subplots(1,3,figsize=(15,4.8))
for ax,arm in zip(axs,['globalH','human','mouse']):catplot(ax,u['CD8_'+arm],oldA,'同一旧A标签 · '+arm,labels=False)
axs[-1].legend(bbox_to_anchor=(1.02,1),loc='upper left',fontsize=8,markerscale=2);fig.suptitle('固定2281个CD8及同一旧标签；相同颜色可跨图追踪，旧标签不是金标准');fig.tight_layout();save(fig,'02_固定标签对照')
fig,axs=plt.subplots(2,4,figsize=(18,8))
for j,layer in enumerate(MD):
 for k,(arm,field) in enumerate(itertools.product(['human','mouse'],['sample_batch','patient'])):
  lab=MD[layer][field].str.replace('GSE198750_','',regex=False);ax=axs[j,k];catplot(ax,u[layer+'_'+arm],lab,f'{layer} '+('H30适配' if arm=='human' else '作者参数迁移')+f' · {field}',labels=False);ax.legend(fontsize=7,loc='best',markerscale=2)
fig.suptitle('同一患者可对应多个测序样本；岛是否由患者或捕获批次主导');fig.tight_layout();save(fig,'03_样本与患者')
genes=['CD3E','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','TPT1','AIF1','TRDC','KLRD1','FOXP3','LST1']
for layer,num in [('TNK','04'),('CD8','05')]:
 fig,axs=plt.subplots(1,2,figsize=(17,6.5))
 for ax,arm in zip(axs,['human','mouse']):
  q=patient[(patient.layer==layer)&(patient.arm==arm)];cs=sorted(q.cluster.astype(str).unique(),key=int)
  for y,cl in enumerate(cs):
   a=q[q.cluster.astype(str)==cl].set_index('gene')
   for x,g in enumerate(genes):
    if g in a.index:
     v=a.loc[g]
     if pd.notna(v.median_delta):sc=ax.scatter(x,y,s=100*v.pct_detected,c=[v.median_delta],vmin=-3,vmax=3,cmap='coolwarm',edgecolors='black' if v.descriptive_positive else 'none',linewidths=.7)
     else:ax.scatter(x,y,s=12,marker='x',color='#999999')
  ax.set_xticks(range(len(genes)),genes,rotation=70,ha='right');ax.set_yticks(range(len(cs)),[('H' if arm=='human' else 'M')+v for v in cs]);ax.invert_yaxis();ax.set_title(layer+' · '+('H30适配' if arm=='human' else '作者参数迁移'));ax.set_xlim(-.8,len(genes)-.2)
 fig.subplots_adjust(bottom=.25,top=.88,wspace=.22,right=.88)
 cbax=fig.add_axes([.915,.30,.012,.48]);fig.colorbar(sc,cax=cbax,label='患者内 log2(CPM+1) 差值中位数')
 fig.suptitle('点面积=检出率；黑边=既有描述标准（需3位患者支持）；×=不可评估；不是功能身份或疾病显著性');save(fig,num+'_分组marker证据')
glist=['TCF7','CCR7','CD44','GZMK','CD8B'];norm=np.log1p(raw['CD8'][glist].div(raw['CD8'].library_size,axis=0)*1e4)
fig,axs=plt.subplots(2,5,figsize=(17,7))
for j,arm in enumerate(['human','mouse']):
 for k,g in enumerate(glist):
  xy=u['CD8_'+arm];ax=axs[j,k];v=norm[g].to_numpy();order=np.argsort(v);sc=ax.scatter(xy[order,0],xy[order,1],c=v[order],s=5,cmap='viridis',vmin=0,vmax=max(v.max(),1),rasterized=True);ax.set_title(('H30' if arm=='human' else '作者参数')+' · '+g);ax.set_xticks([]);ax.set_yticks([]);ax.set_aspect('equal',adjustable='datalim');fig.colorbar(sc,ax=ax,shrink=.65,pad=.02)
fig.suptitle('同一原始RNA表达 · log1p(CP10k) · 每个基因跨版本同色标；非Harmony校正表达');fig.tight_layout();save(fig,'06_CD8核心基因空间分布')
summary=dict(task=TASK,cells={l:len(m) for l,m in MD.items()},samples=5,patients=3,clusters={k:int(v.nunique()) for k,v in labs.items()},H_M_ARI={l:adjusted_rand_score(labs[l+'_human'],labs[l+'_mouse']) for l in MD},local_R_marker_checks=verified,parent_hash_unchanged=json.loads((E/'extract_done.json').read_text())['parent_before']==json.loads((E/'extract_done.json').read_text())['parent_after'],missing_panel=json.loads((E/'missing_panel.json').read_text()),formal_changes=False)
(O/'assessment.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
