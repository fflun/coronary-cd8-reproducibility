"""Frozen qualitative evidence decisions; no scores/IFN and no new classifier."""
from pathlib import Path
import json,hashlib,datetime
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';P=B/'R3';D=B/'R4'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def table(x,n):x.to_csv(D/'tables'/n,index=False,encoding='utf-8-sig')
def save(n,x):(D/'receipts'/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (D/'receipts/ENTRY_FREEZE.json').exists()
m=pd.read_csv(P/'tables/annotation_members.csv');raw=pd.read_csv(P/'remote/cd8/marker_counts.csv.gz').set_index('cell_key').loc[m.cell_key];raw.index=m.index
oldflags=['TRDC_with_TRGC_flag','SLC4A10_with_MAIT_context_flag','TRAV1_2_with_MAIT_context_flag'];nc=m.lineage_accepted&m[oldflags].any(axis=1);mixed=m.cluster.isin([10,11,12]);low=m.cluster.eq(8)
assert nc.sum()==188 and mixed.sum()==139 and low.sum()==482
# Decisions after actual receptor/lineage counts reviewed, not automatic identity claims from flags.
m['identity_decision']='INCLUDE';m['identity_reason']='I1_AUTHOR_CD8_AND_MULTIMARKER_CLUSTER_CONTEXT_CONVENTIONAL_RNA_COMPATIBLE'
m.loc[nc,['identity_decision','identity_reason']]=['PENDING','I2_NONCLASSICAL_AND_ALPHA_BETA_RECEPTOR_EVIDENCE_UNRESOLVED']
m.loc[mixed,['identity_decision','identity_reason']]=['EXCLUDE','I3_PERSISTENT_T_B_OR_T_MYELOID_MIXED_PROGRAM_NOT_PURE_ENTRY_THIS_ROUND']
m.loc[low,['identity_decision','identity_reason']]=['PENDING','I4_LOW_T_CD8_WITH_MEMORY_SIGNAL_LINEAGE_EVIDENCE_MISSING']
m['identity_evidence_grade']=np.where(m.CD8_confidence=='LOWER_CD8_DEPTH_CONTEXT','RNA_CONTEXT_LOWER_CONFIDENCE','RNA_CONTEXT_HIGHER_CONFIDENCE')
m.loc[m.identity_decision!='INCLUDE','identity_evidence_grade']='NOT_RESOLVED_AS_PURE_CD8'
# Whole-panel zero is documented as missing evidence, NOT a new purity/QC gate.
m['T_CD8_panel_not_detected']=raw[['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B']].sum(axis=1).eq(0)
m['reference_decision']='EXCLUDE';m['reference_reason']='R1_LOCAL_EFFECTOR_OR_CYTOTOXIC_STATE_NOT_COMPARABLE_NAIVE_TCM_BACKGROUND'
pending={('A',3):'R2_LOCAL_EARLY_MEMORY_SIGNALS_HETEROGENEOUS_WITH_T_CD8_SUPPORT_VARIATION',('B',1):'R2_LOCAL_HOMING_OR_MEMORY_FRAGMENTS_NOT_COHERENT_MEMBER_SET',('C',1):'R2_TCF7_SELL_WITH_EFFECTOR_MIX_NO_LEF1_CCR7_COHERENCE',('C',3):'R2_LOCAL_HETEROGENEOUS_MEMORY_EFFECTOR_SUPPORT',('D',5):'R2_EARLY_MEMORY_AND_GZMK_HETEROGENEITY_NO_MEMBER_BOUNDARY_WITHOUT_NEW_GATE',('E',2):'R2_TCF7_CCR7_SUBSIGNALS_WITH_GZMK_MIX_MEMBER_BOUNDARY_UNRESOLVED',('F',0):'R2_EARLY_MEMORY_AND_EFFECTOR_MIX_MEMBER_BOUNDARY_UNRESOLVED',('F',4):'R2_MEMORY_TRANSCRIPTS_WITH_LOCAL_CD8_SUPPORT_UNCERTAINTY',('K',3):'R2_NO_ASSESSED_T_MEMORY_PROGRAM_IN_LOCAL_MEMBER',('L',0):'R2_TCF7_HOMING_SUBSIGNAL_WITH_DOMINANT_GZMK_MEMBER_BOUNDARY_UNRESOLVED',('L',2):'R2_GZMK_MEMORY_MIX_SPARSE_HOMING_MEMBER_BOUNDARY_UNRESOLVED'}
for (p,k),reason in pending.items():
 ii=m.patient.eq(p)&m.cluster.eq(k)&m.identity_decision.eq('INCLUDE');m.loc[ii,['reference_decision','reference_reason']]=['PENDING',reason]
m.loc[m.identity_decision=='PENDING',['reference_decision','reference_reason']]=['PENDING','R3_IDENTITY_PENDING_CANNOT_ACCEPT_PURE_CD8_REFERENCE']
m.loc[m.identity_decision=='EXCLUDE',['reference_decision','reference_reason']]=['EXCLUDE','R4_MIXED_LINEAGE_OUTSIDE_PURE_CD8_REFERENCE']
m['entry_included']=m.identity_decision.eq('INCLUDE');m['reference_included']=m.reference_decision.eq('INCLUDE')
assert m.entry_included.sum()==8571 and m.identity_decision.eq('EXCLUDE').sum()==139 and m.identity_decision.eq('PENDING').sum()==670
table(m,'cell_adjudication.csv')
# Actual counts, not scores, attached to each evidence decision and original questionable cell.
evidence=m[['cell_key','patient','cluster','identity_decision','identity_reason','reference_decision','reference_reason']].copy()
for g in raw:evidence[g]=raw[g].to_numpy()
evidence.to_csv(D/'tables/all_cells_marker_evidence.csv.gz',index=False)
evidence.loc[nc|mixed|low].to_csv(D/'tables/809_prior_questioned_cells_evidence.csv',index=False,encoding='utf-8-sig')
table(evidence.loc[m.entry_included&m.T_B_codetection_flag],'retained_sparse_B_codetection_review.csv')
table(evidence.loc[m.entry_included&m.T_CD8_panel_not_detected],'retained_missing_panel_context_labels.csv')
genes=['CD3D','CD3E','TRAC','TRBC1','TRBC2','CD8A','CD8B','CD4','TRDC','TRGC1','TRGC2','TRAV1-2','SLC4A10','KLRB1','ZBTB16','MS4A1','CD79A','CD79B','LYZ','LST1','TYROBP','FCER1G','TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2','GZMK','CCL5','NKG7','GZMB','FGFBP2','GNLY','PRF1']
rows=[]
for (p,k,decision),ii in m.groupby(['patient','cluster','identity_decision']).groups.items():
 z=m.loc[ii];c=raw.loc[ii];row=dict(patient=p,cluster=k,identity_decision=decision,n=len(ii),reference_decisions=';'.join(sorted(z.reference_decision.unique())),reference_reason=';'.join(sorted(z.reference_reason.unique())),median_UMI=float(z.nCount_RNA.median()),median_features=float(z.nFeature_RNA.median()))
 for g in genes:row[g+'_pct']=float(100*c[g].gt(0).mean());row[g+'_mean_counts']=float(c[g].mean())
 rows.append(row)
summary=pd.DataFrame(rows);table(summary,'patient_state_evidence.csv')
audit=[]
for name,ii in [('188_nonclassical',nc),('482_low_lineage',low),('69_T_myeloid',m.cluster.eq(10)),('70_T_B',m.cluster.isin([11,12])),('8571_included',m.entry_included)]:
 for g in genes:
  x=raw.loc[ii,g];audit.append(dict(review_unit=name,n=int(ii.sum()),gene=g,pct_detected=float(x.gt(0).mean()*100),median_count=float(x.median()),p90=float(x.quantile(.9)),max_count=int(x.max())))
table(pd.DataFrame(audit),'questioned_group_actual_marker_review.csv')
counts=m.groupby('patient').agg(broad_CD8=('cell_key','size'),entry_included=('entry_included','sum'),reference_included=('reference_included','sum')).reset_index()
for kind in ['INCLUDE','EXCLUDE','PENDING']:
 counts['identity_'+kind]=counts.patient.map(m[m.identity_decision==kind].groupby('patient').size()).fillna(0).astype(int)
 counts['reference_'+kind]=counts.patient.map(m[m.reference_decision==kind].groupby('patient').size()).fillna(0).astype(int)
table(counts,'pre_AB_patient_decisions.csv')
# Patient panels preserve local state, not a common cluster requirement.
display=['TCF7','LEF1','CCR7','SELL','IL7R','MAL','GZMK','GZMB','FGFBP2','CD8B']
fig,axs=plt.subplots(2,5,figsize=(15,7),layout='constrained')
for ax,(p,z) in zip(axs.flat,summary[summary.identity_decision=='INCLUDE'].groupby('patient',sort=True)):
 arr=z[[g+'_pct' for g in display]].to_numpy();im=ax.imshow(arr,aspect='auto',vmin=0,vmax=100,cmap='viridis');ax.set_title('Patient '+p);ax.set_xticks(range(len(display)),display,rotation=90,fontsize=7);ax.set_yticks(range(len(z)),['C'+str(k)+' n='+str(n) for k,n in zip(z.cluster,z.n)],fontsize=7)
fig.suptitle('GSE196943 R4: patient-local memory / effector evidence (before A/B)',fontsize=14);fig.colorbar(im,ax=list(axs.flat),label='Count > 0 (%)',shrink=.6)
fig.supxlabel('Existing R3 states only; counts after five approved name merges; descriptive detection; no new marker cutoff.\nPython/pandas summaries of Seurat 5.5.1 results; one row = patient-state unit.',fontsize=9)
fig.savefig(D/'figures/patient_memory_evidence.png',dpi=160);fig.savefig(D/'figures/patient_memory_evidence.pdf');plt.close(fig)
text='''# R4实际判读说明（真实AB前）

常规CD8身份：本轮纳入8571个作者宽CD8、既有群体T/CD8/TCRαβ背景支持的RNA相容成员，139个持续T/B或T/髓系混合程序成员明确不适合本轮纯入口，670待决（188非经典受体联合疑点+482低谱系记忆信号）。纳入是有边界的RNA操作性注释，不是每细胞TCR或蛋白已证实。

188疑点的实际分布已检查：TRDC检出81.9%，同时TRAC55.3%、TRBC2 68.1%；TRDC中位1、90分位5、最大14，且部分有MAIT受体/转录背景。因实际受体证据混合，不能统一断为γδ或MAIT，也不能当作普通无疑点CD8，故待决。未把单marker阳性/阴性解释为确定身份。

139混合程序在群层有多个B或髓系marker及T标记并存，故本轮入口明确不适用；这不等于证明双细胞。482的T/CD8证据相对薄弱而记忆信号明显，不能因mt或单基因零值判非T，故待决。原8759中6个稀疏B共检出另复核：T/TCR/CD8群体背景占主，缺独立B群体程序，保留并列证据，不把2个B基因检出机械作门。48个整套T/CD8 panel本次未检出的成员保留原作者/群体背景标签并记录缺项，不增“至少一个marker检出”的新纯化阈值；其细胞级标签置信有限，不能写成独立直接验证。

参照：每个患者×现成群单独复核。明确效应/细胞毒或GZMK记忆-效应背景不作为本轮naive/Tcm参照，不能把IL7R/GZMK或孤立SELL当作充分条件。A-C少数异群成员、D群5、E群2、F群0/4、K群3、L群0/2存在局部早期记忆/混合或身份证据缺口，具体成员待决；没有凭同cluster或患者集中作自动否决。当前没有可明确纳入的完整参照状态，INCLUDE真实为0；这表示没有验收成员，不表示生物学记忆细胞为0，也不把正式配对数填0。

身份INCLUDE全集8571在AB前固定，EXCLUDE/PENDING不参与标准化；本轮科学范围是这个明确纳入的有界RNA入口，未声称覆盖所有潜在CD8。将按原函数仅一次评分，最终参照仍未建立时配对覆盖为NA。停止该队列作为当前这项特定验证主队列，不将“进一步审阅”当无限自动续行任务。\n'''
(D/'reports/ADJUDICATION.md').write_text(text,encoding='utf-8')
save('ENTRY_FREEZE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),entry_resolved_for_bounded_RNA_scope=True,entry_n=8571,identity_exclude=139,identity_pending=670,reference_include=int(m.reference_included.sum()),reference_exclude=int(m.reference_decision.eq('EXCLUDE').sum()),reference_pending=int(m.reference_decision.eq('PENDING').sum()),reference_resolved=False,membership_sha256=sha(D/'tables/cell_adjudication.csv'),criteria_sha256=sha(D/'reports/ANNOTATION_CRITERIA.md'),adjudication_sha256=sha(D/'reports/ADJUDICATION.md'),AB_previously_started=False,IFN_results_read=False,baseline='ALL8571_FINAL_INCLUDE_CELL_WEIGHTED_DDOF1',patient_quantiles='ALL_FINAL_INCLUDE_WITHIN_PATIENT_TYPE7_NOT_REFERENCE',thresholds=dict(candidate=5,reference=10,pairs=6,df=5)))
print(json.dumps(dict(entry=8571,identity_exclude=139,identity_pending=670,reference_counts=m.reference_decision.value_counts().to_dict()),ensure_ascii=False))
