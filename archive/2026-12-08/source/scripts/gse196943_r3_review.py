"""Manual layered review and bounded evidence export; no scoring or classifier."""
from pathlib import Path
import json,hashlib,datetime
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3';P=D/'remote/cd8'
def table(x,n):x.to_csv(D/'tables'/n,index=False,encoding='utf-8-sig')
def save(n,x):(D/'receipts'/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
m=pd.read_csv(P/'cell_metadata.csv.gz');raw=pd.read_csv(P/'marker_counts.csv.gz').set_index('cell_key').loc[m.cell_key];raw.index=m.index
canon=pd.read_csv(P/'canonical_by_cluster.csv');dep=pd.read_csv(P/'cluster_depth_lineage_flags.csv')
retained=[0,1,2,3,4,5,6,7,9];strong=[0,2,4,5,6,7,9]
# Labels are manual multi-panel decisions. Counts/flags below describe, never select cells.
review={
0:('T_CD8_SUPPORTED','HIGHER','GZMK_IL7R_MIXED_EFFECTOR_MEMORY','CD3D92.4/CD3E87.4/TRAC83.8/CD8A57.9/CD8B51.2%; GZMK63.1/IL7R60.8 with GZMB44.9 and low LEF1/CCR7; no coherent naive/Tcm group'),
1:('T_CD8_SUPPORTED','LOWER_CD8_DEPTH_CONTEXT','GZMK_IL7R_MEMORY_EFFECTOR','CD3D86.7/CD3E76.5/TRAC91.7; CD8A29.2/CD8B23.2 vs CD4 11.1; author CD8 support; 820 median genes. Retained with lower CD8 confidence, not rejected for A dominance'),
2:('T_CD8_SUPPORTED','HIGHER','GZMK_IL7R_MEMORY_EFFECTOR','CD3D74.4/CD3E68.8/CD8A61.5/CD8B44.0 vs CD4 1.9; GZMK74.4/IL7R68.3; LEF1 3.4/CCR7 5.6; sparse TRDC joint signal explicitly flagged'),
3:('T_CD8_SUPPORTED','LOWER_CD8_DEPTH_CONTEXT','GZMK_MIXED_EFFECTOR','CD3D73.1/CD3E61.3/TRAC59.4/CD8A20.9/CD8B35.7 vs CD4 2.2; author CD8 support; 564 median genes. Retained with lower confidence, not rejected for B dominance'),
4:('T_CD8_SUPPORTED','HIGHER','CYTOTOXIC_IL7R_MIXED','CD3D74.1/CD3E72.4/CD8A50.3/CD8B35.9; GNLY65.2/GZMB59.9/FGFBP2 43.7. Myeloid flags preserved; group not reclassified from one NK marker'),
5:('T_CD8_SUPPORTED','HIGHER','MEMORY_GZMK_HETEROGENEOUS_D','CD3D91.9/CD3E98.7/CD8A74.9/CD8B71.3; LEF1 24.1/CCR7 18.8/SELL24.7/MAL16.2 with GZMK71.1. D-only does not invalidate identity; 14 MAIT-context joint flags and heterogeneous memory state prevent wholesale naive/Tcm reference acceptance'),
6:('T_CD8_SUPPORTED','HIGHER','CYTOTOXIC','CD3D74.9/CD3E70.3/CD8A51.5/CD8B34.1; GZMB58.7/FGFBP2 52.5; T lineage retained despite NK-like program'),
7:('T_CD8_SUPPORTED','HIGHER','CYTOTOXIC_KLRB1','CD3D95.7/CD3E84.9/TRAC89.6/CD8A57.8/CD8B52.2; GZMB66.7/FGFBP2 67.1. KLRB1 75.5 alone is not MAIT; SLC4A10 absent and ZBTB16 sparse'),
8:('UNRESOLVED_LOW_LINEAGE','UNRESOLVED','MEMORY_SIGNAL_LOW_LINEAGE','CD3D24.9/CD3E32.6/TRAC33.0/CD8A18.0/CD8B8.9; TCF7 39.2/LEF1 21.2/CCR7 28.0/IL7R79.9; mt median20.33%. Neither inferred non-T nor accepted pure CD8 reference; no mt cutoff'),
9:('T_CD8_SUPPORTED','HIGHER','CYTOTOXIC_NK_LIKE_D','CD3D97.9/CD3E99.3/CD8A97.2/CD8B84.4; GNLY97.9/GZMB89.4/FGFBP2 86.5, FCER1G0.7. Retained T/CD8 despite NK-like effectors; SELL alone does not imply naive memory'),
10:('UNRESOLVED_MIXED_LINEAGE','UNRESOLVED','T_MYELOID_MIXED','CD3D75.4/CD3E73.9/CD8B46.4 with LYZ46.4/TYROBP62.3/FCER1G46.4/S100A9 50.7 and C1QA/C1QB/CST3 in descriptive markers; not a proven doublet'),
11:('UNRESOLVED_MIXED_LINEAGE','UNRESOLVED','T_B_MIXED','CD3D83.6/CD3E74.5 plus MS4A1 58.2/CD79A80.0/CD79B32.7; not accepted pure CD8 or memory reference'),
12:('UNRESOLVED_MIXED_LINEAGE','UNRESOLVED','T_B_MIXED_MEMORY','CD3D80/CD3E86.7 plus MS4A1 86.7/CD79A80/CD79B66.7; memory genes do not resolve mixed identity')}
rows=[]
for k,(lin,conf,state,reason) in review.items():
 row=dep[dep.cluster==k].iloc[0].to_dict();row.update(lineage_decision=lin,CD8_confidence=conf,state_description=state,lineage_retained=k in retained,evidence=reason,reference_decision='NOT_FROZEN',nonclassical_decision='NO_ENRICHED_MAIT_GAMMA_CLUSTER_ESTABLISHED; individual flags separate' if k in retained else 'UNRESOLVED_LINEAGE');rows.append(row)
table(pd.DataFrame(rows),'layered_cluster_review.csv')
m['lineage_accepted']=m.cluster.isin(retained);m['CD8_confidence']=m.cluster.map({k:v[1] for k,v in review.items()});m['state_description']=m.cluster.map({k:v[2] for k,v in review.items()})
m['TRDC_with_TRGC_flag']=raw.TRDC.gt(0)&raw[['TRGC1','TRGC2']].gt(0).any(axis=1)
m['SLC4A10_with_MAIT_context_flag']=raw.SLC4A10.gt(0)&raw[['KLRB1','ZBTB16']].gt(0).any(axis=1)
m['TRAV1_2_with_MAIT_context_flag']=raw['TRAV1-2'].gt(0)&raw[['SLC4A10','ZBTB16']].gt(0).any(axis=1)
m['T_B_codetection_flag']=raw[['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2']].gt(0).sum(axis=1).ge(2)&raw.MS4A1.gt(0)&raw.CD79A.gt(0)
m['reference_status']='NOT_FROZEN';m['entry_status']=np.where(m.lineage_accepted,'CD8_LINEAGE_RETAINED_STRICT_CONVENTIONAL_ENTRY_NOT_FROZEN','LOCAL_LINEAGE_UNRESOLVED')
table(m,'annotation_members.csv')
assert m.lineage_accepted.sum()==8759 and m.cluster.isin(strong).sum()==6029 and m.cluster.isin([1,3]).sum()==2730
counts={c:int(m.loc[m.lineage_accepted,c].sum()) for c in ['TRDC_with_TRGC_flag','SLC4A10_with_MAIT_context_flag','TRAV1_2_with_MAIT_context_flag']}
counts['any_nonclassical_joint_flag']=int(m.loc[m.lineage_accepted,list(counts)].any(axis=1).sum())
save('ANNOTATION_LOCK.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),lineage_review_locked=True,lineage_retained=8759,higher_confidence_CD8=6029,lower_confidence_CD8=2730,local_unresolved=621,entry_resolved=False,reference_resolved=False,AB_previously_started=False,membership_sha256=hashlib.sha256((D/'tables/annotation_members.csv').read_bytes()).hexdigest(),reason='Lineage-supported set and local unresolved identities are explicit; residual nonclassical flags not automatically purified; comparable naive/Tcm reference membership not established. No whole-cohort identity rejection.',nonclassical_flags=counts,flags_are_exclusion_rules=False))
table(m.groupby(['cluster','patient'],as_index=False).agg(n=('cell_key','size'),TRDC_TRGC=('TRDC_with_TRGC_flag','sum'),MAIT_context=('SLC4A10_with_MAIT_context_flag','sum'),MAIT_TCR_context=('TRAV1_2_with_MAIT_context_flag','sum'),T_B_codetection=('T_B_codetection_flag','sum')),'nonclassical_mixed_flags_patient_cluster.csv')
# Detailed reference evidence by patient and fixed sensitivity partition, without new gates.
gs=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2','GZMK','GZMB','FGFBP2','MS4A1','CD79A','LYZ','TRDC','SLC4A10','ZBTB16']
for label,groups in [('patient_cluster',m.groupby(['patient','cluster']).groups),('resolution02',m.groupby('cluster_res0.2').groups),('resolution06',m.groupby('cluster_res0.6').groups)]:
 rr=[]
 for key,ii in groups.items():
  z=m.loc[ii];q=raw.loc[ii];row=dict(unit=str(key),n=len(ii),n_patients=z.patient.nunique(),patient_counts=json.dumps(z.patient.value_counts().to_dict()),main_clusters=json.dumps(z.cluster.value_counts().to_dict()))
  row.update({g+'_pct':float(100*q[g].gt(0).mean()) for g in gs});rr.append(row)
 table(pd.DataFrame(rr),'reference_evidence_'+label+'.csv')
patients=[]
for p in list('ABCDEFGHIJKL'):
 z=m[m.patient==p];ret=z[z.lineage_accepted]
 patients.append(dict(patient=p,broad_CD8=len(z),lineage_retained=len(ret),higher_CD8_confidence=z.cluster.isin(strong).sum(),lower_CD8_confidence=z.cluster.isin([1,3]).sum(),low_lineage_memory_signal=z.cluster.eq(8).sum(),T_myeloid_mixed=z.cluster.eq(10).sum(),T_B_mixed=z.cluster.isin([11,12]).sum(),GZMK_IL7R_memory_effector=z.cluster.isin([0,1,2,3]).sum(),D_memory_GZMK_heterogeneous=z.cluster.eq(5).sum(),TRDC_TRGC_flags=int(ret.TRDC_with_TRGC_flag.sum()),MAIT_context_flags=int(ret.SLC4A10_with_MAIT_context_flag.sum()),final_AB_entry='NA_NOT_FROZEN',reference_background='NA_NOT_FROZEN',A='NA_NOT_RUN',B='NA_NOT_RUN',C='NA_NOT_RUN',U='NA_NOT_RUN',eligible_pair='NA_NOT_EVALUABLE',reason='NO_SOURCE_ANNOTATION_NOT_BIOLOGICAL_EXCLUSION' if len(z)==0 else 'LOCAL_LINEAGE_AND_REFERENCE_EVIDENCE_IN_TABLES_NOT_A_CELL_COUNT_GATE_FAILURE'))
table(pd.DataFrame(patients),'patient_pair_readiness.csv')
ledger=pd.read_csv(B/'R2/tables/final_all_original_cells_ledger.csv',keep_default_na=False)
sub=m[['original_column_1based','cluster','lineage_accepted','CD8_confidence','state_description','entry_status','TRDC_with_TRGC_flag','SLC4A10_with_MAIT_context_flag','TRAV1_2_with_MAIT_context_flag']].rename(columns={'cluster':'R3_cluster'})
ledger=ledger.merge(sub,on='original_column_1based',how='left',validate='one_to_one');assert len(ledger)==26352;table(ledger,'all_original_cells_R3_ledger.csv')
# Focused identity/contamination figure including panels absent from the broad plot.
plotgenes=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TRDC','TRGC1','SLC4A10','ZBTB16','MS4A1','CD79A','LYZ','TYROBP','TCF7','LEF1','CCR7','SELL','IL7R','MAL','GZMK','GZMB','FGFBP2']
pv=canon.pivot(index='cluster',columns='gene',values='pct_detected')[plotgenes]
fig,ax=plt.subplots(figsize=(12.5,6));im=ax.imshow(pv,aspect='auto',vmin=0,vmax=100,cmap='viridis');ax.set_xticks(range(len(plotgenes)),plotgenes,rotation=60,ha='right');ax.set_yticks(range(len(pv)),[str(k)+' (n='+str(int(dep.set_index('cluster').loc[k,'n']))+')' for k in pv.index]);ax.set_ylabel('R3 main cluster');ax.set_title('GSE196943: layered lineage / contamination / memory evidence');fig.colorbar(im,ax=ax,label='Count > 0 cells (%)')
fig.text(.02,.015,'9,380 published broad-CD8 members; Seurat 5.5.1 fixed res0.4. Descriptive detection, no identity cutoff.\nSource: original counts after five approved same-HGNC row sums; no IFN-defined annotation.',fontsize=8);fig.tight_layout(rect=[0,.09,1,1]);fig.savefig(D/'figures/layered_marker_evidence.png',dpi=180);fig.savefig(D/'figures/layered_marker_evidence.pdf');plt.close(fig)
print(json.dumps(dict(lineage_retained=8759,higher_confidence=6029,lower_confidence=2730,unresolved=621,flags=counts,reference='NOT_FROZEN',AB_runs=0)))
