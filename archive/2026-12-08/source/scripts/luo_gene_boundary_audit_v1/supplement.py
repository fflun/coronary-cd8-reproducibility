from pathlib import Path
import sys,json,hashlib
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
R=ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01';T=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1'
x=pd.read_csv(T/'all55719_RNA_ADT_boundary_evidence.csv.gz',low_memory=False).set_index('barcode');a=pd.read_csv(R/'remote/additional_ADT_evidence.csv.gz').set_index('barcode')
assert len(a)==45820 and a.index.is_unique and (a.sample_batch==x.loc[a.index,'sample_batch']).all()
for c in ['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','CLR_CD45RA']:assert np.allclose(a[c],x.loc[a.index,c],atol=1e-10)
new=[c for c in a if c not in x];x=x.join(a[new],validate='one_to_one')
x['RNA_CD4_CD8_detection_pattern']=np.select([x.RNA_CD4_hits.gt(0)&x.RNA_CD8_hits.gt(0),x.RNA_CD4_hits.gt(0),x.RNA_CD8_hits.gt(0)],['CD4_and_CD8_detected','CD4_only_detected','CD8_only_detected'],default='both_undetected')
x.groupby(['dataset','sample_batch','old_entry','RNA_CD4_CD8_detection_pattern'],dropna=False).size().rename('cells').reset_index().to_csv(T/'RNA_CD4_CD8_codetection_by_sample.csv',index=False)
x[['dataset','sample_batch','old_entry','H30','human_cluster','mouse_cluster','RNA_CD4_CD8_detection_pattern']+new].to_csv(T/'additional_TCR_memory_protein_cell_evidence.csv.gz',compression='gzip')
profiles=[]
prots=['CD44.1','CD45RA','CD45RO','TCR.alpha.beta','TCR.gamma.delta','TCRvgamma9','TCRvdelta2']
masks={'old_KEEP':x.old_entry.eq('KEEP'),'existing642':x.previous_642,'existing6':x.proposed_add_priority,'old_H30_C7':x.old_entry.eq('KEEP')&x.H30.eq(7),'old_H30_C9':x.old_entry.eq('KEEP')&x.H30.eq(9),'parent_H3_all':x.human_cluster.eq(3),'parent_M5_all':x.mouse_cluster.eq(5)}
for group,mask in masks.items():
 z=x[mask&x.has_ADT]
 for f in prots:profiles.append(dict(group=group,protein=f,n=len(z),median_CLR=z['CLR_'+f].median(),q25_CLR=z['CLR_'+f].quantile(.25),q75_CLR=z['CLR_'+f].quantile(.75),raw_count_nonzero=int(z['counts_'+f].gt(0).sum()),nonzero_not_positivity=True))
pd.DataFrame(profiles).to_csv(T/'additional_protein_key_group_profiles.csv',index=False)
paired=[]
for s,q in x[x.has_ADT&x.old_entry.eq('KEEP')&x.H30.isin([7,9])].groupby('sample_batch'):
 u=q[q.H30==7];v=q[q.H30==9]
 if min(len(u),len(v))<10:continue
 for f in ['CD4.1','CD8A.1','CD44.1','CD45RA','CD45RO','CCR7.1','SELL.1','TCR.alpha.beta','TCR.gamma.delta']:
  paired.append(dict(sample_batch=s,protein=f,n_C7=len(u),n_C9=len(v),median_C7=u['CLR_'+f].median(),median_C9=v['CLR_'+f].median(),delta=u['CLR_'+f].median()-v['CLR_'+f].median()))
pb=pd.DataFrame(paired);pb.to_csv(T/'C7_C9_protein_paired_samples.csv',index=False)
summary=pb.groupby('protein').agg(samples=('delta','size'),median_delta=('delta','median'),C7_higher=('delta',lambda v:int((v>0).sum())),C9_higher=('delta',lambda v:int((v<0).sum())),ties=('delta',lambda v:int((v==0).sum()))).reset_index();summary.to_csv(T/'C7_C9_protein_sample_support.csv',index=False)
co=x[x.RNA_CD4_CD8_detection_pattern=='CD4_and_CD8_detected'];co.groupby(['human_cluster','old_entry']).size().rename('n').reset_index().to_csv(T/'RNA_codetection_parent_cluster_distribution.csv',index=False)
report=dict(status='ADDITIONAL_EVIDENCE_COMPLETE',additional_protein_cells=len(a),new_protein_thresholds=False,RNA_CD4_CD8_codetected_cells=len(co),codetected_old_status=co.old_entry.value_counts().to_dict(),codetected_is_not_DP_or_doublet_certification=True,paired_C7_C9=summary.to_dict('records'),source_sha=hashlib.sha256((R/'remote/additional_ADT_evidence.csv.gz').read_bytes()).hexdigest())
(R/'supplement_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(report,ensure_ascii=False,indent=2))
