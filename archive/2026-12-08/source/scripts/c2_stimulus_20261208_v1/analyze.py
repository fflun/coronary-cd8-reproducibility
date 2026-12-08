from method import *
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
assert (RUN/'pseudobulk_done.json').exists() and not (RUN/'analysis_done.json').exists()
plan=json.loads((RUN/'plan.json').read_text());sets=json.loads((RUN/'inputs/gene_sets_frozen.json').read_text())
assert sha(RUN/'inputs/gene_sets_frozen.json')==plan['gene_sets_sha256']
univ=pd.read_csv(TAB/'T03_expressed_gene_universe.csv');expressed=set(univ.loc[univ.kept_for_model,'gene']);allgenes=set(univ.gene)
coverage=[];valid={}
for k,gs in sets.items():
 available=set(gs)&allgenes;used=set(gs)&expressed
 row=dict(zip(['reference_celltype','cytokine','direction','version'],k.split('|')))
 row.update(term=k,n_reference=len(gs),n_in_frozen_gene_space=len(available),n_expressed=len(used),eligible=10<=len(used)<=1000)
 coverage.append(row)
 if row['eligible']:valid[k]=sorted(used)
cov=pd.DataFrame(coverage);cov.to_csv(TAB/'T09_signature_gene_coverage.csv',index=False,encoding='utf-8-sig')
primary={k:v for k,v in valid.items() if k.startswith('CD8_T_cell|') and k.endswith('|upregulated|clean')}
assert len(primary)==5
gseas=[]
for contrast in ['HF_vs_Donor','CD127_continuous','CD127_HF_adjusted']:
 r=pd.read_csv(TAB/f'T07_edgeR_{contrast}.csv')
 g=prerank(r,primary);g['contrast']=contrast;g['analysis']='primary_reference'
 g['BH5_nominal_P']=multipletests(g['NOM p-val'].astype(float),method='fdr_bh')[1]
 gseas.append(g);print('GSEA',contrast,flush=True)
hf_rank=pd.read_csv(TAB/'T07_edgeR_HF_vs_Donor.csv')
supp=prerank(hf_rank,valid);supp['contrast']='HF_vs_Donor';supp['analysis']='reference_sensitivity'
supp['BH_all_nominal_P']=multipletests(supp['NOM p-val'].astype(float),method='fdr_bh')[1]
supp.to_csv(TAB/'T11_GSEA_reference_subtype_full_down_supplement.csv',index=False,encoding='utf-8-sig')
gsea=pd.concat(gseas,ignore_index=True);gsea.to_csv(TAB/'T10_GSEA_patient_rank_primary.csv',index=False,encoding='utf-8-sig')
x=pd.read_csv(TAB/'T04_TMM_logCPM_primary25.csv').set_index('gene');m=pd.read_csv(TAB/'T05_patient_design_primary25.csv')
assert list(x.columns)==m.sample_batch.to_list()
ss=sample_scores(x,primary);ss.to_csv(TAB/'T12_ssGSEA_raw_primary25.csv',index=False,encoding='utf-8-sig')
piv=ss.pivot(index='Name',columns='Term',values='ES').astype(float).reindex(m.sample_batch)
piv.columns=[s.split('|')[1] for s in piv.columns];piv.index.name='sample_batch'
pat=m.set_index('sample_batch').join(piv.add_prefix('ss_'))
for cy in piv.columns:pat['z_'+cy]=(piv[cy]-piv[cy].mean())/piv[cy].std(ddof=1)
pat.to_csv(TAB/'T13_patient_scores_and_protein.csv',encoding='utf-8-sig')
rng=np.random.default_rng(20261208);hf=pat.HF.to_numpy();idx=np.concatenate([rng.choice(np.where(hf==g)[0],(10000,sum(hf==g)),replace=True) for g in [0,1]],axis=1)
def boot_rho(a,b):
 ar=stats.rankdata(a[idx],axis=1);br=stats.rankdata(b[idx],axis=1)
 ar-=ar.mean(axis=1,keepdims=True);br-=br.mean(axis=1,keepdims=True)
 den=np.sqrt((ar**2).sum(1)*(br**2).sum(1));res=np.sum(ar*br,axis=1)/np.where(den==0,np.nan,den)
 return np.nanquantile(res,[.025,.975])
associations=[];groups=[];loo=[];models=[]
for cy in piv.columns:
 y=pat['z_'+cy].to_numpy();don=y[hf==0];dis=y[hf==1]
 test=stats.ttest_ind(dis,don,equal_var=False);ci=test.confidence_interval()
 groups.append(dict(cytokine=cy,n_donor=len(don),n_HF=len(dis),donor_mean=don.mean(),HF_mean=dis.mean(),delta_SD=dis.mean()-don.mean(),ci_low=ci.low,ci_high=ci.high,p=test.pvalue))
 for predictor in ['C2_CD127_mean','D_mean']:
  a=pat[predictor].to_numpy();r,p=stats.spearmanr(a,y);low,high=boot_rho(a,y)
  associations.append(dict(cytokine=cy,predictor=predictor,n=25,rho=r,p=p,ci_low=low,ci_high=high))
  for i,name in enumerate(pat.index):
   mask=np.arange(25)!=i;rr,pp=stats.spearmanr(a[mask],y[mask]);loo.append(dict(type='protein_correlation',cytokine=cy,predictor=predictor,removed=name,effect=rr,p=pp))
 for i,name in enumerate(pat.index):
  sel=np.arange(25)!=i;g0=y[sel&(hf==0)];g1=y[sel&(hf==1)];t=stats.ttest_ind(g1,g0,equal_var=False)
  loo.append(dict(type='HF_score',cytokine=cy,predictor='HF',removed=name,effect=g1.mean()-g0.mean(),p=t.pvalue))
 a=pat.C2_CD127_mean.to_numpy();a=(a-a.mean())/a.std(ddof=1)
 design=sm.add_constant(pd.DataFrame({'CD127_z':a,'HF':hf}));fit=sm.OLS(y,design).fit(cov_type='HC3',use_t=True)
 ci=fit.conf_int().loc['CD127_z'];models.append(dict(cytokine=cy,model='ssGSEA_z~CD127_z+HF',beta=fit.params['CD127_z'],ci_low=ci.iloc[0],ci_high=ci.iloc[1],p=fit.pvalues['CD127_z']))
assoc=pd.DataFrame(associations);assoc['q_BH5']=assoc.groupby('predictor').p.transform(lambda a:multipletests(a,method='fdr_bh')[1]);assoc.to_csv(TAB/'T14_patient_CD127_stimulus_associations.csv',index=False,encoding='utf-8-sig')
groups=pd.DataFrame(groups);groups['q_BH5']=multipletests(groups.p,method='fdr_bh')[1];groups.to_csv(TAB/'T15_patient_HF_score_comparison.csv',index=False,encoding='utf-8-sig')
models=pd.DataFrame(models);models['q_BH5']=multipletests(models.p,method='fdr_bh')[1];models.to_csv(TAB/'T16_protein_HF_adjusted_explanatory.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(loo).to_csv(TAB/'T17_leave_one_patient_score_and_protein.csv',index=False,encoding='utf-8-sig')
# Native GSEApy ES only, permutation_num=0 verified on synthetic data (NES has no meaning here).
lr=pd.read_csv(TAB/'T08_HF_leave_one_out_gene_ranks.csv.gz');term='CD8_T_cell|IL-7|upregulated|clean';es=[]
for patient in lr.columns[1:]:
 rr=pd.DataFrame({'gene':lr.gene,'rank':lr[patient]});z=prerank(rr,{term:primary[term]},0)
 es.append({'removed':patient,'cytokine':'IL-7','HF_rank_ES':float(z.ES.iloc[0]),'inference':'direction only; no LOO enrichment P'})
pd.DataFrame(es).to_csv(TAB/'T18_IL7_HF_GSEA_leave_one_patient_ES.csv',index=False,encoding='utf-8-sig')
# Quantify shared genes and score collinearity; do not remove overlaps post hoc.
over=[]
for ka,ga in primary.items():
 for kb,gb in primary.items():
  sa=set(ga);sb=set(gb);ca=ka.split('|')[1];cb=kb.split('|')[1]
  over.append({'a':ca,'b':cb,'shared':len(sa&sb),'a_size':len(sa),'b_size':len(sb),'jaccard':len(sa&sb)/len(sa|sb),'patient_score_spearman':stats.spearmanr(piv[ca],piv[cb]).statistic})
pd.DataFrame(over).to_csv(TAB/'T19_signature_overlap_and_score_correlation.csv',index=False,encoding='utf-8-sig')
tech=[]
for cy in piv.columns:
 for v in ['aggregated_C2_cells','C2_pseudobulk_library','TMM_norm_factor','C2b_fraction','C2_QC_percent.mt','C2_log10_ADT_UMI']:
  a=pd.to_numeric(pat[v]);r,p=stats.spearmanr(a,pat['z_'+cy]);tech.append({'cytokine':cy,'variable':v,'rho':r,'p':p,'role':'descriptive background, not primary screening'})
pd.DataFrame(tech).to_csv(TAB/'T20_depth_composition_diagnostics.csv',index=False,encoding='utf-8-sig')
pd.crosstab(m.source_proxy,m.HF).to_csv(TAB/'T21_source_by_HF_design.csv',encoding='utf-8-sig')
# Preserve measured per-gene directions for key-gene interpretation, not independent validation.
rf=pd.read_csv(RUN/'inputs/reference_CD8_five_cytokines.csv');sel=rf[(rf.celltype=='CD8_T_cell')&(rf.cytokine=='IL-7')&(rf.gene.isin(primary[term]))]
detail=sel[['gene','log_fc','adj_p_value','num_donors']].rename(columns={'log_fc':'reference_IL7_logFC','adj_p_value':'reference_IL7_FDR','num_donors':'reference_n_donors'}).merge(hf_rank,on='gene')
detail.to_csv(TAB/'T22_IL7_reference_and_patient_gene_directions.csv',index=False,encoding='utf-8-sig')
dump(RUN/'analysis_done.json',{'status':'PASS','primary_signature_sizes':{k:len(v) for k,v in primary.items()},'n_patients':25,'primary_GSEA_models':3,'reference_sensitivity_sets':len(valid),'IL7_HF_GSEA_LOO_negative':sum(v['HF_rank_ES']<0 for v in es),'IL7_HF_GSEA_LOO_positive':sum(v['HF_rank_ES']>0 for v in es),'gene_sets_unchanged':sha(RUN/'inputs/gene_sets_frozen.json')==plan['gene_sets_sha256']})
print('PATIENT ASSOCIATIONS\n',assoc.to_string(index=False));print('HF SCORE\n',groups.to_string(index=False));print('PRIMARY GSEA\n',gsea[['contrast','Term','ES','NES','NOM p-val','FDR q-val']].to_string(index=False))
