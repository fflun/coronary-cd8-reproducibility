from pathlib import Path
import json,hashlib,shutil,sys
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01'
RUN.mkdir(parents=True,exist_ok=False)
for p in ['logs','administrative_before','remote']: (RUN/p).mkdir()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
source=ROOT/'results/LUO_AUTHOR_CODE_RUN_v1/run01/remote/cell_context.csv'
d=pd.read_csv(source,keep_default_na=False);assert len(d)==16323 and d.barcode.is_unique
s=d.groupby(['dataset','sample_batch']).agg(n=('barcode','size'),median_nFeature=('nFeature_RNA','median'),median_nCount=('nCount_RNA','median')).reset_index()
s=s.merge(pd.crosstab(d.sample_batch,d.new_cluster).reset_index(),on='sample_batch',validate='one_to_one')
s['eligible']=s.n.ge(200);selected=[]
def take(q,sortby,ascending,reason):
 q=q[~q.sample_batch.isin([z['sample_batch'] for z in selected])].sort_values(sortby+['sample_batch'],ascending=ascending+[True]);row=q.iloc[0].to_dict();row['selection_reason']=reason;selected.append(row)
g=s[s.dataset.eq('GSE314596')&s.eligible];mem=g[g.LUO_V1_C7.ge(20)]
take(mem,['n'],[False],'largest eligible primary-source sample with C7>=20')
take(mem,['LUO_V1_C7'],[False],'largest remaining C7 count')
take(mem,['median_nFeature'],[True],'lowest remaining median detected genes with C7>=20')
take(mem,['median_nFeature'],[False],'highest remaining median detected genes with C7>=20')
take(g,['LUO_V1_C9'],[False],'largest remaining C9 count for memory-effector boundary coverage')
q=s[s.dataset.eq('GSE198750')&s.eligible]
take(q,['n'],[False],'largest eligible second-source sample');take(q,['n'],[False],'second largest eligible second-source sample')
take(s[s.dataset.eq('GSE184073')&s.eligible],['n'],[False],'largest eligible third-source sample')
sel=pd.DataFrame(selected);sel.insert(0,'sample_id_run',[f'S{i+1:02}' for i in range(len(sel))]);assert len(sel)==8
s['selected']=s.sample_batch.isin(sel.sample_batch);s.to_csv(RUN/'all_samples_selection.csv',index=False);sel.to_csv(RUN/'selected_samples.csv',index=False)
oldcfg=json.loads((ROOT/'results/LUO_AUTHOR_CODE_RUN_v1/run01/config.json').read_text())
cfg=dict(task='LUO_SAMPLE_UPSTREAM_v1',date='2026-10-26',parent=oldcfg['parent'],source_sha256=oldcfg['source_sha256'],python='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python',seed=20260827,minimum_sample_cells=200,hvg=2000,pcs=30,k=20,resolution=.6,umap=dict(n_neighbors=30,min_dist=.3,spread=1.,metric='cosine',n_epochs=500,learning_rate=1.,repulsion_strength=1.,negative_sample_rate=5,set_op_mix_ratio=1.,local_connectivity=1.),resources=dict(cpu_total=4,R_workers=2,UMAP_workers=2,threads_per_worker=1,memory_GiB=24),marker_panel=list(dict.fromkeys(oldcfg['marker_panel']+['DUSP1','ATF3','NR4A3','FOS','JUN','HSPA2','DDIT3'])),programs={'memory':['TCF7','LEF1','CCR7','SELL','IL7R'],'cytotoxic':['NKG7','GZMB','PRF1','CCL5','GNLY'],'stress':['FOS','JUN','DUSP1','ATF3','NR4A3','HSPA2','DDIT3'],'IFN':['IFIT1','ISG15','MX1'],'cycling':['MKI67','TOP2A']},arms=['LOCAL','GLOBAL_PCA','GLOBAL_HARMONY'],fixed_label_pairs=[['LUO_V1_C1','LUO_V1_C3'],['LUO_V1_C2','LUO_V1_C5'],['LUO_V1_C0','LUO_V1_C6'],['LUO_V1_C7','LUO_V1_C9']],pair_min_cells=10,descriptive_cluster_min_cells=20,scope='fixed existing cell membership; no new formal annotation or rescue')
(RUN/'config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/name,RUN/'administrative_before'/name)
gate=ROOT/'results/tables/atlas_CD8_gate01_cell_decisions.csv'
qc=pd.read_csv(gate,usecols=['barcode','percent_mt'],keep_default_na=False,low_memory=False)
qc=qc[qc.barcode.isin(d.loc[d.sample_batch.isin(sel.sample_batch),'barcode'])];qc.to_csv(RUN/'selected_QC.csv',index=False)
inputpaths=[source,gate,ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/parent_manifest.json']
(RUN/'local_input_manifest.json').write_text(json.dumps([dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size) for p in inputpaths],indent=2))
shutil.copy2(inputpaths[-1],RUN/'parent_manifest.json')
print(sel[['sample_id_run','sample_batch','n','median_nFeature','LUO_V1_C7','LUO_V1_C9']].to_string(index=False));print('TOTAL',sel.n.sum())
