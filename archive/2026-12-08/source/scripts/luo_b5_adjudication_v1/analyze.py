"""B5 adjudication evidence. Frozen memberships, prior gates, sample-wise description."""
from pathlib import Path
import sys, os, json, hashlib, platform, shutil
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', MKL_NUM_THREADS='2')
import pandas as pd
import numpy as np
R=ROOT/'results/LUO_B5_ADJUDICATION_v1/run01'
T=ROOT/'results/tables/LUO_B5_ADJUDICATION_v1'
P=ROOT/'reports/B5_CD8身份与naive边界审定_20261115_v1'
for p in [R,T,P]: p.mkdir(parents=True,exist_ok=True)
assert not (R/'analysis_complete.json').exists()
def dump(p,x): p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
# Local synthetic workflow test before reading biological exports.
sx=pd.DataFrame({'barcode':['x','y','z'],'sample':['s','s','t'],'gene':[1,0,2]}).set_index('barcode')
sy=pd.DataFrame({'barcode':['z','x'],'ADT':[3.,4.]}).set_index('barcode')
sj=sx.join(sy,validate='one_to_one')
assert sj.loc['x','ADT']==4 and pd.isna(sj.loc['y','ADT'])
assert sj.groupby('sample').gene.mean().to_dict()=={'s':.5,'t':2.}
assert sx.gene.gt(0).sum()==2
dump(R/'preflight.json',{'status':'PASS','synthetic_only':True,'python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'script_sha':sha(Path(__file__)),'cpu_threads':2,'memory_budget_GiB':4,'server_connections':0,'operations':['exact barcode joins','missingness retention','within-sample summaries','detection counts']})
files={
 'crosswalk':'results/tables/PROJECT_CD8_STABILITY_v1/fixed12688_all_partition_crosswalk.csv.gz',
 'counts':'results/PROJECT_CD8_STABILITY_v1/run01/remote/fixed_panel_counts.csv.gz',
 'log':'results/PROJECT_CD8_STABILITY_v1/run01/remote/fixed_panel_log.csv.gz',
 'parent':'results/tables/LUO_MAPPING_FIXED_v1/parent55719_cell_review_decisions.csv.gz',
 'protein':'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1/additional_TCR_memory_protein_cell_evidence.csv.gz',
 'gate':'results/tables/atlas_CD8_gate01_cell_decisions.csv',
 'reference':'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/ADT_sample_reference_quantiles.csv',
 'score_context':'results/LUO_AUTHOR_CODE_RUN_v1/run01/remote/cell_context.csv',
 'score_source':'results/tables/atlas_CD8_only_provisional_v1_metadata.csv',
 'score_sidecar':'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/score_sidecar.csv',
 'existing_programs':'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/full_cd8/cell_values_scores.csv.gz',
 'program_config':'results/HUMAN_GSE314596_ADT_RNA_01_v1/config.json',
 'paper':'references/403007220014_罗仁飞_学位论文.pdf',
 'paper_extract':'reports/罗论文Stemlike发现逻辑与B5核查_20261114_v1/本次原PDF直接提取.txt',
}
manifest={k:{'path':v,'bytes':(ROOT/v).stat().st_size,'sha256':sha(ROOT/v)} for k,v in files.items()}
dump(R/'input_manifest.json',manifest)
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
 (R/'administrative_before').mkdir(exist_ok=True)
 shutil.copy2(ROOT/n,R/'administrative_before'/n)
dump(R/'design.json',{'date':'2026-11-15','authorization':'User authorized completion of CD8 identity and naive boundary adjudication; name cells meeting corresponding Luo definition. Independent annotation overlay; preserve prior objects and labels.',
 'source_population':'BASE B5 from fixed 12688 comparison, not Luo original cluster 5',
 'identity_evidence':'replay legacy multigene entry and existing sample-reference ADT screen; inspect sparse RNA and discrepant source label; retain unresolved cases',
 'state_logic':'human Fig3.11 cluster-level TCF7/CCR7/SELL/CD44 combination; mouse naive differentiation and protein evidence separate; no invented all-marker-positive cell gate',
 'comparators':['current B6 adjacent boundary','all other current BASE CD8-context cells'],
 'sample_min_each':10,'sample_min_source':'previous fixed-sample comparisons; descriptive inclusion, not cell identity cutoff',
 'QC':'restore prior score by exact key from original metadata and verify existing >0.2 audit flag; not author formal doublet call',
 'selection':'no new clusters, no UMAP fits, no disease testing, no purity/function claim',
 'parallel':'single local process, 2 threads, 4GiB; small exports and sequential joins, no useful independent fits',
 'naming_decision':'separate evidence analysis then explicit interpretation; no automatic positive result from score'})
def read(k,idx='barcode',usecols=None):
 d=pd.read_csv(ROOT/files[k],low_memory=False,usecols=usecols).set_index(idx)
 assert d.index.is_unique,k
 return d
c=read('crosswalk'); assert len(c)==12688
raw=read('counts').loc[c.index]; log=read('log').loc[c.index]
a=read('parent'); p=read('protein'); gate=read('gate').loc[c.index]
b=c.index[c.BASE_cluster.eq('LUO_V1_C5')]; assert len(b)==829
assert set(c.index)<=set(a.index)&set(p.index)
a=a.loc[c.index]
assert (a.sample_batch==c.sample_batch).all()
extra=[k for k in p if k.startswith(('counts_','CLR_'))]
x=a.join(p.loc[c.index,extra],validate='one_to_one').copy()
x['BASE_cluster']=c.BASE_cluster
for col in ['T_lineage_hits','CD8_hits','gammadelta_hits','MAIT_like_hits','myeloid_contamination_hits','candidate_exclude','cross_lineage_coexpression_flag','support_markers','conflict_markers']:
 x['legacy_'+col]=gate[col]
assert (gate.CD8_hits==raw[['CD8A','CD8B']].gt(0).sum(axis=1)).all()
assert (gate.T_lineage_hits==raw[['CD3D','CD3E','TRAC']].gt(0).sum(axis=1)).all()
for gene in ['CD3D','CD3E','TRAC','CD8A','CD8B','TCF7','CCR7','SELL','CD44','LEF1','IL7R','NKG7','GZMK','GZMB']:
 assert np.array_equal(raw[gene],x['RNAcounts_'+gene]),gene
orig=read('score_source',usecols=['barcode','dataset','sample_batch','scrublet_score'])
side=read('score_sidecar'); old=read('score_context')
assert orig.loc[c.index,'scrublet_score'].notna().all()
assert np.allclose(orig.loc[c.index,'scrublet_score'],side.loc[c.index,'repaired_score'])
assert (orig.loc[c.index,'sample_batch']==c.sample_batch).all()
x['recovered_scrublet_score']=orig.loc[c.index,'scrublet_score']
x['existing_scrublet_audit_high']=x.recovered_scrublet_score.gt(.2)
assert np.array_equal(x.existing_scrublet_audit_high,old.loc[c.index,'scrublet_high_gt_0_2'])
dump(R/'score_recovery_receipt.json',{'source_sha':manifest['score_source']['sha256'],'exact_source_sidecar_equal':True,'flag_unchanged':True,
 'B5_parent_export_finite':int(a.loc[b,'QC_scrublet_score'].notna().sum()),'B5_old_context_finite':int(old.loc[b,'scrublet_score'].notna().sum()),
 'B5_source_finite':int(x.loc[b,'recovered_scrublet_score'].notna().sum()),'B5_audit_high':int(x.loc[b,'existing_scrublet_audit_high'].sum()),
 'threshold':.2,'interpretation':'existing audit sensitivity, not a formal doublet call; no algorithm rerun'})
v=read('existing_programs','cell_key').loc[c.index]
assert ('GSE314596_'+v.sampleID==c.sample_batch).all()
progcols=['N_naive_homing','M_memory_maintenance','G_GZMK_memory_effector','A_recent_activation','P_progenitor_related','E_terminal_cytotoxic','D_Tpex','D_central_memory']
auxcols=['ADT_CLR_CD95','ADT_raw_CD95','RNA_raw_CD95','RNA_log_CD95']+progcols
x=x.join(v[auxcols],validate='one_to_one').copy()
refs=read('reference','sample_batch').reindex(c.sample_batch).set_axis(c.index)
replay=refs.reference_evaluable&refs.reference_direction_ok&x['CLR_CD8A.1'].ge(refs['CD8_CD8A.1_q50'])&x['CLR_CD4.1'].le(refs['CD8_CD4.1_q75'])&x['CLR_CD3D.1'].ge(refs['CD8_CD3D.1_q25'])
assert np.array_equal(replay,x.relative_CD8_protein_review)
for f in ['CD3D.1','CD8A.1','CD4.1']:
 for typ in ['CD8','CD4']:
  for q in ['q25','q50','q75']: x[f'{typ}_{f}_{q}']=refs[f'{typ}_{f}_{q}']
x['CD8_RNA_support']=raw[['CD8A','CD8B']].gt(0).any(axis=1)
x['identity_evidence_supported']=x.CD8_RNA_support|x.relative_CD8_protein_review
x['prior_identity_hold']=x.review_disposition.eq('HOLD_RNA_UNDETECTED_OTHER_ADT')
x['source_label_discrepant']=x.author_cell_type.ne('TCells')
assert x.loc[b,'prior_identity_hold'].sum()==12
assert not x.loc[b,'legacy_candidate_exclude'].any()
assert not x.loc[b,'legacy_cross_lineage_coexpression_flag'].any()
assert x.loc[b,'legacy_gammadelta_hits'].lt(2).all() and x.loc[b,'legacy_MAIT_like_hits'].lt(2).all() and x.loc[b,'legacy_myeloid_contamination_hits'].lt(2).all()
# Descriptive sample comparisons. No p-values, scores/positive gates created.
gene_panel=['CD3D','CD3E','CD8A','CD8B','TCF7','CCR7','SELL','CD44','LEF1','IL7R','NKG7','GZMK','GZMB','CCL5','XCL1','CD69','PDCD1','TOX']
prot_panel=['CLR_CD3D.1','CLR_CD8A.1','CLR_CD4.1','CLR_CD44.1','CLR_CD45RA','CLR_CD45RO','CLR_CCR7.1','CLR_SELL.1','CLR_TCR.alpha.beta','CLR_TCR.gamma.delta','ADT_CLR_CD95']
ids={
 'B5_all':b,
 'B5_identity_supported':b[x.loc[b,'identity_evidence_supported']],
 'B5_identity_supported_no_QC_flag':b[x.loc[b,'identity_evidence_supported']&~x.loc[b,'existing_scrublet_audit_high']],
 'B6_boundary':c.index[c.BASE_cluster.eq('LUO_V1_C6')],
 'other_BASE':c.index[~c.index.isin(b)],
}
summary=[]; units=[]
for name,idx in ids.items():
 z=x.loc[idx]
 for g in gene_panel:
  summary.append({'group':name,'feature':g,'type':'RNA','cells':len(idx),'detected_pct':float(raw.loc[idx,g].gt(0).mean()*100),'mean_log':float(log.loc[idx,g].mean())})
 for sample,ss in z.groupby('sample_batch'):
  si=ss.index
  for g in gene_panel:
   units.append({'group':name,'sample_batch':sample,'cells':len(si),'type':'RNA','feature':g,'value':float(log.loc[si,g].mean()),'detection_pct':float(raw.loc[si,g].gt(0).mean()*100)})
  for f in prot_panel+progcols:
   units.append({'group':name,'sample_batch':sample,'cells':len(si),'type':'protein' if f in prot_panel else 'existing_project_program','feature':f,'value':float(ss[f].median()),'detection_pct':None})
pd.DataFrame(summary).to_csv(T/'state_marker_summary.csv',index=False)
u=pd.DataFrame(units);u.to_csv(T/'state_sample_evidence.csv',index=False)
pairs=[]
for target in ['B5_all','B5_identity_supported_no_QC_flag']:
 for comparator in ['B6_boundary','other_BASE']:
  left=u[(u.group==target)&u.cells.ge(10)];right=u[(u.group==comparator)&u.cells.ge(10)]
  y=left.merge(right,on=['sample_batch','type','feature'],suffixes=('_B5','_reference'),validate='one_to_one')
  y['delta']=y.value_B5-y.value_reference;y['target']=target;y['reference']=comparator;pairs.append(y)
paired=pd.concat(pairs,ignore_index=True);paired.to_csv(T/'sample_paired_evidence.csv',index=False)
ps=paired.groupby(['target','reference','type','feature']).agg(samples=('delta','size'),median_delta=('delta','median'),B5_higher=('delta',lambda s:int((s>1e-12).sum())),B5_lower=('delta',lambda s:int((s< -1e-12).sum())),ties=('delta',lambda s:int((s.abs()<=1e-12).sum())))
ps.to_csv(T/'sample_paired_summary.csv')
x.loc[b].to_csv(T/'B5_all_evidence.csv.gz',compression='gzip')
special=x.loc[b][x.loc[b,'prior_identity_hold']|x.loc[b,'source_label_discrepant']|x.loc[b,'legacy_T_lineage_hits'].lt(2)|x.loc[b,'existing_scrublet_audit_high']]
special.to_csv(T/'B5_specific_review_cases.csv',encoding='utf-8-sig')
flow=x.loc[b].groupby(['prior_identity_hold','existing_scrublet_audit_high']).size().rename('cells').reset_index();flow.to_csv(T/'identity_QC_overlap.csv',index=False)
summary={'status':'EVIDENCE_ANALYSIS_COMPLETE','B5_cells':829,'identity_supported':int(x.loc[b,'identity_evidence_supported'].sum()),
 'identity_holds':int(x.loc[b,'prior_identity_hold'].sum()),'existing_scrublet_audit_flags':int(x.loc[b,'existing_scrublet_audit_high'].sum()),
 'identity_QC_overlap':flow.to_dict('records'),'state_group_sizes':{k:len(v) for k,v in ids.items()},
 'formal_annotation_changed':False,'no_new_threshold':True,'specific_review_cases':len(special),
 'protein_transform_note':'not compared across transforms; same-antibody within-sample contrasts only',
 'no_certified_pure_naive_reference':True,'sample_comparisons_descriptive_only':True}
assert all(sha(ROOT/files[k])==v['sha256'] for k,v in manifest.items())
dump(R/'analysis_complete.json',summary)
print(json.dumps(summary,ensure_ascii=False,indent=2))
print(ps.loc[('B5_identity_supported_no_QC_flag','B6_boundary')].to_string())
