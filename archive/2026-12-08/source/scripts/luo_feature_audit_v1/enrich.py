"""Supplement frozen-label diagnostics with sample coverage, QC, and provenance."""
from pathlib import Path
import sys,json,hashlib
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np,pandas as pd
R=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01';E=R/'collected_final'
T=ROOT/'results/tables/LUO_FEATURE_SPACE_AUDIT_v1'
m=pd.read_csv(E/'fixed_cell_context.csv.gz').set_index('barcode')
cfg=json.loads((R/'config.json').read_text())
rows=[];qc=[]
for a,b in cfg['fixed_pairs']:
 for sample,z in m.groupby('sample_batch'):
  aa=z[z.old_cluster==a];bb=z[z.old_cluster==b];ok=min(len(aa),len(bb))>=10
  rows.append(dict(pair=a+'__'+b,sample_batch=sample,n_a=len(aa),n_b=len(bb),eligible=ok,reason='both >=10' if ok else 'one or both sides <10; excluded from paired diagnostic, cells retained'))
  if not ok:continue
  for col in ['total_UMI_full','nFeature_full','percent_mt_full','lost_UMI_fraction','scrublet_score']:
   ma=float(aa[col].median());mb=float(bb[col].median())
   qc.append(dict(pair=a+'__'+b,sample_batch=sample,metric=col,median_a=ma,median_b=mb,delta=ma-mb,log2_ratio=np.log2(ma/mb) if min(ma,mb)>0 else np.nan))
pd.DataFrame(rows).to_csv(T/'sample_boundary_eligibility.csv',index=False)
pd.DataFrame(qc).to_csv(T/'sample_boundary_QC.csv',index=False)
cs=[]
for arm in ['COMMON','FULL']:
 u=pd.read_csv(E/(arm+'_umap.csv.gz')).set_index('barcode').loc[m.index]
 c=pd.crosstab(u.new_cluster,m.sample_batch);c.to_csv(T/(arm+'_cluster_by_sample.csv'))
 for cl,z in c.iterrows():
  p=z/z.sum();cs.append(dict(arm=arm,new_cluster=cl,cells=int(z.sum()),samples_with_cells=int((z>0).sum()),samples_at_least10=int((z>=10).sum()),largest_sample=z.idxmax(),largest_sample_fraction=float(p.max()),effective_samples=float(1/(p*p).sum())))
pd.DataFrame(cs).to_csv(T/'new_cluster_sample_support.csv',index=False)
g=pd.read_csv(E/'gene_retention.csv').set_index('gene');pres=pd.read_csv(E/'upstream_feature_presence.csv').set_index('gene')
refs=[('RACK1','GNB2L1','https://www.ncbi.nlm.nih.gov/protein/5174447','NCBI RefSeq NP_006089.1 lists GNB2L1 as a RACK1 alias'),('FYB1','FYB','https://www.ncbi.nlm.nih.gov/gene/2533','NCBI Gene 2533 lists FYB as a FYB1 alias'),('ATP5F1E','ATP5E','https://www.uniprot.org/entry/Q53XU6','UniProt reviewed P56381 lists ATP5E as an ATP5F1E synonym')]
ar=[]
for current,alias,url,evidence in refs:
 assert pres.loc[current,'GSE314596'] and not pres.loc[current,'GSE131778']
 assert pres.loc[alias,'GSE131778'] and not pres.loc[alias,'GSE314596']
 assert not g.loc[current,'in_common']
 ar.append(dict(source_symbol=current,other_source_symbol=alias,source_dataset='GSE314596',other_dataset='GSE131778',total_UMI=int(g.loc[current,'total_UMI']),detected_cells=int(g.loc[current,'detected_cells']),in_common=False,official_url=url,verified_date='2026-11-14',evidence=evidence,limitation='symbol synonym examples only; not genome-annotation/Ensembl equivalence certification or a remapping'))
pd.DataFrame(ar).to_csv(T/'verified_symbol_alias_examples.csv',index=False)
contract=ROOT/'results/tables/LUO_SINGLE_COHORT_v1/marker_contract.csv'
mc=pd.read_csv(contract);cov=pd.read_csv(T/'paper_panel_HVG_coverage.csv')
mc.merge(cov,how='left',on='gene',validate='many_to_one').to_csv(T/'marker_source_and_coverage.csv',index=False)
genestage=pres.loc[g.index].copy();genestage['stage1_retained']=genestage[['GSE314596','GSE131778','GSE198750','GSE317680']].all(axis=1);genestage['stage2_retained']=genestage['stage1_retained']&genestage.GSE184073
assert np.array_equal(genestage.stage2_retained.to_numpy(),g.in_common.to_numpy())
genestage.join(g).to_csv(T/'gene_loss_stage_and_expression.csv.gz',compression='gzip')
out=dict(status='SUPPLEMENT_COMPLETE',source_mt_max_abs_error=float(abs(m['source_percent.mt']-m.percent_mt_full).max()),source_mt_median=float(m.percent_mt_full.median()),source_mt_max=float(m.percent_mt_full.max()),panel_contract_sha256=hashlib.sha256(contract.read_bytes()).hexdigest(),TRAV1_2_detected=int(g.loc['TRAV1-2','detected_cells']),sample_count=len(m.sample_batch.unique()),fixed_cells=len(m),alias_examples=ar,new_cluster_support=cs,QC_summary=pd.DataFrame(qc).groupby(['pair','metric'])[['delta','log2_ratio']].median().reset_index().to_dict('records'))
(R/'supplement_complete.json').write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
print('Supplement complete: sample eligibility, QC, new-cluster sample support, 3 verified alias examples; no renaming.')
