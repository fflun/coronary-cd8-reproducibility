"""Arithmetic/data-contract checks of exported results; no DE/GSEA model refits."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,hashlib,math
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'),str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages')]
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr
RUN=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1';T=RUN/'tables'
checks=[]
def ck(n,v,detail=''):
 checks.append(dict(check=n,passed=bool(v),detail=str(detail)))
 if not v:raise AssertionError(n+': '+str(detail))
def close(n,a,b,tol=1e-9):
 a=np.asarray(a,float);b=np.asarray(b,float);err=np.nanmax(np.abs(a-b)) if a.size else 0
 ck(n,a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)) and err<tol,err)
def rd(n):return pd.read_csv(T/n)
def bh(p):
 p=np.asarray(p,float);q=np.full(len(p),np.nan);ok=np.isfinite(p);ii=np.flatnonzero(ok);order=np.argsort(p[ok],kind='stable');v=p[ok][order]
 q[ii[order]]=np.minimum.accumulate((v*len(v)/np.arange(1,len(v)+1))[::-1])[::-1].clip(0,1);return q
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def tmm(x):
 lib=x.sum(0);q75=np.quantile(x/lib,.75,axis=0)
 ref=int(np.argmax(np.sqrt(x).sum(0))) if np.median(q75)<1e-20 else int(np.argmin(np.abs(q75-q75.mean())))
 factors=[]
 for j in range(x.shape[1]):
  obs=x[:,j];r=x[:,ref];good=(obs>0)&(r>0);o=obs[good];r=r[good];nO=lib[j];nR=lib[ref]
  lr=np.log2((o/nO)/(r/nR));ae=.5*(np.log2(o/nO)+np.log2(r/nR));var=(nO-o)/nO/o+(nR-r)/nR/r
  n=len(lr);loL=math.floor(n*.3)+1;hiL=n+1-loL;loS=math.floor(n*.05)+1;hiS=n+1-loS
  m=(rankdata(lr)>=loL)&(rankdata(lr)<=hiL)&(rankdata(ae)>=loS)&(rankdata(ae)<=hiS)
  factors.append(2**(np.sum(lr[m]/var[m])/np.sum(1/var[m])))
 factors=np.array(factors);return factors/np.exp(np.mean(np.log(factors))),ref
def run():
 cfg=json.loads((RUN/'inputs/config.json').read_text(encoding='utf-8'));num=json.loads((RUN/'receipts/numeric_complete.json').read_text(encoding='utf-8'))
 ck('one_scientific_DE_one_GSEA',num['scientific_DE_fits']==1 and num['scientific_GSEA_runs']==1)
 ck('server24_execution_checks',all(num['checks'].values()) and len(num['checks'])==24)
 for x in json.loads((RUN/'receipts/source_manifest.json').read_text(encoding='utf-8')):ck('source_unchanged:'+x['path'],sha(x['source'])==x['sha256'])
 g=rd('all_tested_gene_effects.csv');pg=rd('all41_programs.csv');ledger=rd('all33538_filter_ledger.csv')
 lib=rd('library_QC.csv');counts=rd('all33538_pseudobulk_counts.csv.gz').set_index('feature_id')
 cells=pd.read_csv(RUN/'inputs/selected_cells.csv');full=pd.read_csv(RUN/'inputs/cells.csv');planned=pd.read_csv(RUN/'inputs/planned_patient_counts.csv')
 ck('all_33538_raw_gene_rows',len(counts)==33538 and counts.index.is_unique and counts.shape[1]==32)
 ck('raw_aggregate_nonnegative_integer',np.all(counts.to_numpy()>=0) and np.all(counts.to_numpy()==np.floor(counts.to_numpy())))
 ck('cell_selection886',len(cells)==886 and cells.cell_key.is_unique and cells.groupby('layer').size().to_dict()=={'A':671,'B':215})
 bg=full[full.cd8_partition_reviewed_v1==6];ct=pd.crosstab(bg.patient_unit,bg.layer).reindex(columns=['A','B','C','U'],fill_value=0)
 close('all26_counts_vs_plan',ct.loc[planned.patient_unit].to_numpy(),planned[['A','B','C','U']].to_numpy())
 pts=sorted(ct.index[(ct.A>=5)&(ct.B>=5)])
 ck('16_patient_hash',len(pts)==16 and hashlib.sha256('\n'.join(pts).encode()).hexdigest()==cfg['patients_sha256'])
 expected=bg[bg.patient_unit.isin(pts)&bg.layer.isin(['A','B'])]
 ck('exact_frozen_selected_keys',set(expected.cell_key)==set(cells.cell_key))
 ck('frozen_labels_preserved',all(cells.set_index('cell_key').layer==full.set_index('cell_key').loc[cells.cell_key].layer))
 counts=counts[lib.library];x=counts.to_numpy(float)
 close('32_full_library_UMI',x.sum(0),lib.full_gene_UMI)
 for _,r in lib.iterrows():
  subset=cells[cells.library==r.library];ck('cell_count:'+r.library,len(subset)==r.n_cells)
  close('cell_depth:'+r.library,[subset.full_gene_UMI.sum(),subset.full_gene_UMI.median(),subset.full_nFeature.median()],[r.full_gene_UMI,r.median_cell_full_gene_UMI,r.median_cell_full_nFeature])
 cutoff=10/np.median(x.sum(0))*1e6;nc=(x/x.sum(0)*1e6>=cutoff).sum(1);keep=(nc>=14.2-1e-14)&(x.sum(1)>=15-1e-14)
 close('filter_totals',x.sum(1),ledger.total_counts);close('filter_CPM_cutoff',ledger.CPM_cutoff,np.repeat(cutoff,len(ledger)))
 ck('filter_all33538_flags',np.array_equal(keep,ledger.filter_pass))
 close('filter_library_counts',nc,ledger.libraries_above_CPM)
 defs=pd.read_csv(RUN/'inputs/definition.csv').feature_ids.tolist();ck('definition25_inventory',len(defs)==25 and len(set(defs))==25)
 test=keep&~counts.index.isin(defs);ck('test_full_nondefinition_universe',set(counts.index[test])==set(g.feature_id) and len(g)==530 and g.feature_id.is_unique)
 ck('not853_restricted',sum(~g.old853)==36)
 ck('no_definition_in_tests',not(set(g.feature_id)&set(defs)))
 factors,ref=tmm(x[keep]);close('independent_TMM32_factors',factors,lib['norm.factors'],1e-8)
 close('fit_library_size',x[keep].sum(0),lib['lib.size']);close('effective_library',lib['lib.size']*lib['norm.factors'],lib.effective_library,1e-7)
 eff=lib.effective_library.to_numpy();prior=2*eff/eff.mean();lc=np.log2((x[keep]+prior)/(eff+2*prior)*1e6)
 lcframe=pd.DataFrame(lc,index=counts.index[keep],columns=lib.library)
 outlc=rd('patient_library_logCPM_all_tested.csv').set_index('feature_id')
 close('all_tested_logCPM',lcframe.loc[outlc.index,outlc.columns],outlc,1e-10)
 delta=rd('patient_deltas_all_tested.csv').set_index('feature_id')
 calc=np.column_stack([lcframe.loc[delta.index,lib.loc[(lib.patient_unit==p)&(lib.group=='A'),'library'].iloc[0]]-lcframe.loc[delta.index,lib.loc[(lib.patient_unit==p)&(lib.group=='B'),'library'].iloc[0]] for p in delta.columns])
 close('all8480_patient_deltas',calc,delta)
 d=delta.loc[g.feature_id].to_numpy();close('positive_patients',np.sum(d>0,axis=1),g.n_patients_positive);close('negative_patients',np.sum(d<0,axis=1),g.n_patients_negative)
 close('direction_counts',np.where(g.logFC>0,np.sum(d>0,axis=1),np.sum(d<0,axis=1)),g.n_patients_model_direction)
 close('median_patient_delta',np.median(d,axis=1),g.median_patient_delta_logCPM)
 close('gene_BH_all530',bh(g.PValue),g.q_BH_all,1e-12)
 ck('gene_counts75_35_40',sum(g.q_BH_all<.05)==75 and sum((g.q_BH_all<.05)&(g.logFC>0))==35 and sum((g.q_BH_all<.05)&(g.logFC<0))==40)
 anno=rd('old853_annotation_only.csv');ck('annotation853_rows',len(anno)==853 and sum(anno.fixed19)==19)
 for _,r in anno[anno.current_status=='EVALUABLE'].iterrows():
  a=g.set_index('feature_id').loc[r.target_feature_ids];close('annotation_fullBH:'+r.source_symbol,[r.current_logFC,r.current_PValue,r.current_q_BH_all],[a.logFC,a.PValue,a.q_BH_all])
 rank=rd('GSEA_full_rank.csv');ck('rank_all530_no_cut',len(rank)==len(g) and set(rank.feature_id)==set(g.feature_id))
 close('rank_logFC',g.set_index('feature_id').loc[rank.feature_id].logFC,rank.logFC)
 ck('rank_descending',np.all(np.diff(rank.logFC)<=0));sets=json.loads((RUN/'inputs/gene_sets41.json').read_text(encoding='utf-8'))
 ck('all41_retained',len(pg)==41 and set(pg.pathway)==set(sets))
 rank_ids=rank.feature_id.tolist();vals=rank.logFC.to_numpy();N=len(vals)
 for _,r in pg.iterrows():
  hit=np.array([gene in sets[r.pathway] for gene in rank_ids]);size=int(hit.sum());ck('program_size:'+r.pathway,size==r['size'])
  eligible=5<=size<=500;ck('program_eligible:'+r.pathway,eligible==r.eligible)
  if eligible:
   inc=np.where(hit,np.abs(vals)/np.sum(np.abs(vals[hit])),-1/(N-size));running=np.cumsum(inc);es=running.max() if running.max()>-running.min() else running.min()
   close('program_ES:'+r.pathway,[es],[r.ES],1e-10)
   ck('leading_edge_subset:'+r.pathway,set(str(r.leading_edge).split(';'))<=set(np.array(rank_ids)[hit]))
   denom=(r.nMoreExtreme+1)/r.pval-1;ck('permutation_count_sanity:'+r.pathway,abs(denom-round(denom))<1e-6 and 0<=denom<=10000)
  else:ck('program_NA_preserved:'+r.pathway,pd.isna(r.NES) and pd.isna(r.pval) and pd.isna(r.q_BH_all))
 close('program_BH_all32',bh(pg.pval),pg.q_BH_all,1e-12)
 ck('GSEA_32eligible_6BH',sum(pg.eligible)==32 and sum(pg.q_BH_all<.05)==6)
 le=rd('all41_leading_edge_long.csv');ck('no_definition_leading_edge',not(set(le.feature_id)&set(defs)))
 depth=rd('patient_depth_diagnostics.csv');diag=rd('gene_depth_descriptive_correlations.csv').set_index('feature_id')
 for _,r in depth.iterrows():
  a=lib[(lib.patient_unit==r.patient_unit)&(lib.group=='A')].iloc[0];b=lib[(lib.patient_unit==r.patient_unit)&(lib.group=='B')].iloc[0]
  for k,col in [('cells','n_cells'),('total_UMI','full_gene_UMI'),('median_cell_UMI','median_cell_full_gene_UMI'),('median_cell_features','median_cell_full_nFeature'),('effective_library','effective_library')]:close('depth_'+k+':'+r.patient_unit,[np.log2(a[col]/b[col])],[r['log2_A_B_'+k]])
 for k in ['log2_A_B_cells','log2_A_B_total_UMI','log2_A_B_median_cell_UMI','log2_A_B_median_cell_features']:
  corr=[spearmanr(delta.loc[gene,depth.patient_unit],depth[k]).statistic for gene in diag.index]
  close('depth_rho_all530:'+k,corr,diag['rho_delta_vs_'+k])
 pd.DataFrame(checks).to_csv(RUN/'receipts/arithmetic_checks.csv',index=False,encoding='utf-8-sig')
 rec=dict(status='PASS',checks=len(checks),failed=0,reviewer='same executor, independent Python arithmetic path; not external audit',no_model_refits=True,verified=['cell selection','aggregate library totals','all expression filters','TMM factors from independent formula','logCPM and patient deltas','full-background BH','annotation joins','GSEA membership and ES','permutation count sanity','program BH','depth arithmetic and descriptive correlations','original source hashes'],limitations=['No independent edgeR model refit or permutation rerun; model P/NES retained from frozen version execution'],TMM_reference_library=lib.library.iloc[ref])
 (RUN/'receipts/arithmetic_QC.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(rec,ensure_ascii=False))
if __name__=='__main__':run()
