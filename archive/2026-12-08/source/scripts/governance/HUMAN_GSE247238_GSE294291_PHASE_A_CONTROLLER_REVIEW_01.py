"""Read-only acceptance checks of existing Phase A tables; no expression/model run."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
TABLE=ROOT/'results/tables'
P=TASK+'_PhaseA_v1_'
OLD=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01'
OUT=RUN.parent/'controller_review01'
OUT.mkdir(exist_ok=True)
def digest(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write(name,df):df.to_csv(OUT/(name+'.csv'),index=False,encoding='utf-8-sig',na_rep='NA')
checks=[]
def ck(name,passed,detail):checks.append(dict(check=name,pass_=bool(passed),detail=str(detail)))
manifest=TABLE/(P+'output_manifest.csv')
receipt=json.loads((RUN/'completion_receipt.json').read_text(encoding='utf-8'))
ck('manifest bound to completion',digest(manifest)==receipt['manifest_sha256'],digest(manifest))
integrity=[]
for _,r in pd.read_csv(manifest).iterrows():
    p=Path(r.path); h=digest(p)
    n=len(pd.read_csv(p)) if p.suffix=='.csv' else None
    ok=h==r.sha256 and p.stat().st_size==r.bytes and (pd.isna(r.rows) or n==int(r.rows))
    integrity.append(dict(path=str(p),sha256=h,bytes=p.stat().st_size,rows=n,match=ok))
write('executor_artifact_integrity',pd.DataFrame(integrity))
ck('all executor artifacts',all(x['match'] for x in integrity),len(integrity))
protected=json.loads((RUN/'input_baseline.json').read_text(encoding='utf-8'))
pres=[]
for r in protected:
    h=digest(r['path']); pres.append(dict(path=r['path'],sha256=h,match=h==r['actual_pre_sha256']))
write('frozen_inputs_live_check',pd.DataFrame(pres)); ck('frozen inputs unchanged',all(x['match'] for x in pres),len(pres))
e=pd.concat([pd.read_csv(TABLE/(P+'all_author_T_cell_evidence.csv')),pd.read_csv(TABLE/(P+'outside_lineage_scan.csv'))],ignore_index=True)
ck('cell key closure',len(e)==14641 and e.cell_key.is_unique and set(e.source_row_index)==set(range(14641)),len(e))
def detect(g):return e['cellbender_'+g].ge(1)
def anyof(gs):return pd.concat([detect(g) for g in gs],axis=1).any(axis=1)
def howmany(gs):return pd.concat([detect(g) for g in gs],axis=1).sum(axis=1)
t=anyof(['CD3D','CD3E','CD3G'])&anyof(['TRAC','TRBC1','TRBC2'])
gdg=[c[len('cellbender_'):] for c in e if c.startswith(('cellbender_TRDV','cellbender_TRGV'))]
gd=anyof(['TRDC','TRGC1','TRGC2']) & (howmany(['TRDC','TRGC1','TRGC2']+gdg)>=2)
nk=detect('TYROBP')&detect('FCER1G')&anyof(['KLRD1','GNLY','FCGR3A'])
cd4=detect('CD4')&anyof(['IL6R','CD40LG','FOXP3'])
other=pd.Series(False,index=e.index)
for gs in [['LST1','LYZ','CTSS'],['MS4A1','CD79A','CD79B'],['ACTA2','TAGLN','MYH11'],['PECAM1','VWF','KDR']]:other|=howmany(gs)>=2
conflict=gd|nk|cd4|other
core=e.author_T&t&detect('CD8B')&~conflict
add=e.author_CD8&t&detect('CD8A')&~detect('CD8B')&~conflict
outside=~e.author_T&t&detect('CD8B')
for name,actual,stored in [('T_support',t,e.T_support),('gamma_delta',gd,e.gamma_delta_flag),('NK',nk,e.NK_flag),
    ('any_conflict',conflict,e.any_lineage_conflict),('core',core,e.core_proposal),('extended_add',add,e.extended_addition_proposal),('outside',outside,e.outside_rescue_review)]:
    ck('independent '+name,np.array_equal(actual,stored),int(actual.sum()))
for name,mask in [('core',core),('extended',core|add),('boundary',(e.author_T&~(core|add))|outside)]:
    frozen=pd.read_csv(TABLE/(P+name+'_proposal.csv'))
    ck(name+' membership keys',set(frozen.cell_key)==set(e.loc[mask,'cell_key']),len(frozen))
cov=e.assign(check_core=core,check_ext=core|add).groupby(['patient','condition'])[['check_core','check_ext']].sum()
pair=pd.read_csv(TABLE/(P+'patient_paired_coverage.csv'))
for _,r in pair.iterrows():
    for condition,side in [('Control','early'),('Plaque','plaque')]:
        if (r.patient,condition) not in cov.index:
            ck(r.patient+' '+side+' missing',pd.isna(r[side+'_n_core_proposal']),'Absent tissue remains NA')
        else:
            for field,column in [('check_core','n_core_proposal'),('check_ext','n_extended_proposal')]:
                ck(r.patient+' '+side+' '+field,int(cov.loc[(r.patient,condition),field])==int(r[side+'_'+column]),int(r[side+'_'+column]))
ck('zero qualified core pairs',((pair.early_n_core_proposal>=20)&(pair.plaque_n_core_proposal>=20)).sum()==0,'both tissues >=20; fixed gate')
ck('one extended pair',pair.loc[(pair.early_n_extended_proposal>=20)&(pair.plaque_n_extended_proposal>=20),'patient'].tolist()==['CAR16'],'CAR16 only; no promotion to primary')

# Use existing full-depth metadata only; no new expression extraction.
depth=OLD/'coverage_cell_index.csv'
expected='e96f191a6411f7abca0a4411f169cec0f9fa0d74b7c3af774f60c52dbdd7e542'
ck('inherited depth sidecar',digest(depth)==expected,'prior feasibility manifest source; existing counts summaries')
d=pd.read_csv(depth,usecols=['_index','original_sample','raw_counts','raw_detected_genes','cellbender_counts','cellbender_detected_genes'])
d['cell_key']=d.original_sample+'|'+d['_index']
assert d.cell_key.is_unique
e=e.merge(d[['cell_key','raw_counts','raw_detected_genes','cellbender_counts','cellbender_detected_genes']],on='cell_key',validate='one_to_one')
ck('depth join full coverage',e.cellbender_counts.notna().all(),'14641 one-to-one')
dep=e[e.author_CD8].groupby('routing').agg(n=('cell_key','size'),median_cb_UMI=('cellbender_counts','median'),
    median_cb_genes=('cellbender_detected_genes','median'),median_raw_UMI=('raw_counts','median'),median_raw_genes=('raw_detected_genes','median')).reset_index()
write('author_CD8_existing_depth_by_route',dep)

dis=e[e.core_proposal&~e.author_CD8].copy()
rows=[]
for label,x in dis.groupby('final_low_level_celltype'):
    rows.append(dict(author_label=label,n=len(x),patients=x.patient.nunique(),CD8A_detected=int(x.CD8A_detected.sum()),
        CD8B_count_min=int(x.cellbender_CD8B.min()),CD8B_count_median=float(x.cellbender_CD8B.median()),CD8B_count_max=int(x.cellbender_CD8B.max()),
        CD8B_count_exactly_one=int(x.cellbender_CD8B.eq(1).sum()),raw_core_support=int(x.raw_core_proposal.sum()),
        CD4_detected=int(x.cellbender_CD4.gt(0).sum()),score_flag=int(x.doublet_score_gt_0_5.sum())))
write('author_label_discrepancy_summary',pd.DataFrame(rows))
cols=['cell_key','patient','condition','final_low_level_celltype','CD3_n','alpha_beta_support_n','cellbender_CD8A','cellbender_CD8B',
      'cellbender_CD4','cellbender_IL6R','cellbender_CD40LG','cellbender_FOXP3','cellbender_TYROBP','cellbender_FCER1G',
      'cellbender_KLRD1','cellbender_GNLY','cellbender_FCGR3A','cellbender_NKG7','raw_core_proposal','doublet_score_gt_0_5']
write('55_label_discrepant_core_evidence',dis[cols])
write('checks',pd.DataFrame(checks)); assert all(c['pass_'] for c in checks)
summary=dict(utc=datetime.now(timezone.utc).isoformat(),scope='CONTROLLER_ACCEPTANCE_OF_EXISTING_PHASE_A_ONLY',
    checks=len(checks),failed=0,artifacts_verified=len(integrity),protected_inputs=len(pres),
    original_files_modified=False,expression_values_read=False,new_models_or_scores=False,
    core=int(core.sum()),extended=int((core|add).sum()),boundary=int(e.boundary_proposal.sum()),
    discrepant_55_summary=rows,depth_description=dep.to_dict('records'),
    both_core20=0,both_extended20=1,Phase_B=False,Phase_C=False)
(OUT/'review_calculation_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
