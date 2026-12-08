"""Read-only package audit, without loading RDS or recomputing expression scores."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/MA_S1_v1/run01'
checks={}
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(1024*1024),b''): h.update(x)
    return h.hexdigest()
def ck(k,v): checks[k]=bool(v)
def rd(n): return pd.read_csv(BASE/'tables'/f'{n}.csv')
manifest=pd.read_csv(BASE/'output_manifest.csv')
ck('delivery_manifest_hash',sha(BASE/'output_manifest.csv')=='d9c678d3fefb98d5d0293e087082d52b6aa7b865cfe782beef926276fc22e400')
ck('89_artifacts_hash_bytes',len(manifest)==89 and all((BASE/r.relative_path).stat().st_size==r.bytes and sha(BASE/r.relative_path)==r.sha256 for r in manifest.itertuples()))
ck('taskbook_hash',sha(ROOT/'reports/tasks/MA-S1_executor_task_v1.md')=='84677e2d15f49fee4c17a56a85b97c239a57c8bfb04c880914835c9559643d58')
inp=rd('input_pre_post')
ck('31_executor_pre_post',len(inp)==31 and (inp.pre_sha256==inp.post_sha256).all() and (inp.pre_sha256==inp.expected_sha256).all() and (inp.pre_bytes==inp.post_bytes).all())
local=rd('local_source_post_hash'); stable=local[~local.path.str.endswith('STATUS.md')]
ck('current_local_frozen_sources',all(sha(Path(r.path))==r.expected_sha256==r.post_sha256 for r in stable.itertuples()))
# STATUS is a ledger, not an immutable expression input: test its execution-time snapshot only.
status=local[local.path.str.endswith('STATUS.md')]
ck('STATUS_executor_snapshot',len(status)==1 and (status.expected_sha256==status.post_sha256).all())
s=rd('cell_program_scores').set_index('cell_key'); f=rd('thresholds_and_working_flags').set_index('cell_key').reindex(s.index)
mem=pd.read_csv(ROOT/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv').set_index('cell_key')
keep=mem[mem.CD8_status=='KEEP']
ck('1757_exact_unique',len(s)==1757 and s.index.is_unique and set(s.index)==set(keep.index) and f.index.is_unique)
ck('partition_unit_cohort_preserved',s.cluster.nunique()==8 and set(s.cluster)==set(range(8)) and (s.cohort==keep.loc[s.index,'dataset']).all() and (s.registered_unit==keep.loc[s.index,'biological_unit']).all())
for n,expected,include in [('targeted_70_keys',70,True),('targeted_9_keys',9,False)]:
    k=pd.read_csv(ROOT/f'results/A1_TR1_IR2_v2_run03/tables/{n}.csv').cell_key
    ck(n,len(k)==expected and (k.isin(s.index).all() if include else not k.isin(s.index).any()))
units=pd.read_csv(ROOT/'results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv').set_index('unit_id')
ck('29_unit_denominators',(s.groupby('registered_unit').size().reindex(units.index)==units.n_CD8_KEEP).all())
panels=pd.read_csv(ROOT/'results/tables/MA-S1_mouse_programs_v1.tsv',sep='\t').set_index('program')
cov=rd('panel_interpretability'); fc=rd('native_feature_program_coverage')
ck('18_panels_90_rows',len(panels)==18 and len(cov)==90 and not cov.duplicated(['cohort','program']).any())
ck('coverage_rules',all(r.interpretable==(r.n_present>=int(panels.loc[r.program,'min_features'])) and r.N_frozen==len(panels.loc[r.program,'genes'].split(';')) for r in cov.itertuples()))
ck('coverage_from_gene_rows',all(int(fc[(fc.cohort==r.cohort)&(fc.program==r.program)].feature_present.sum())==r.n_present for r in cov.itertuples()))
ck('only_gdT_non_evaluable',cov.interpretable.sum()==85 and set(cov.loc[~cov.interpretable,'program'])=={'gdT_boundary'} and s.gdT_boundary_score.isna().all() and f.gdT_boundary_high.isna().all())
raw=rd('cell_marker_evidence').pivot(index='cell_key',columns='gene',values='raw_count').reindex(s.index)
allhigh={}
for q,label in [(.75,'Q75'),(.67,'Q67'),(.8,'Q80')]:
    hi=pd.DataFrame(index=s.index)
    for p,row in panels.iterrows():
        score=s[p+'_score']; det=(raw[row.genes.split(';')]>0).sum(axis=1)
        ck('detect_'+p,(det==s[p+'_detect_n']).all())
        threshold=score.groupby(s.cohort).transform(lambda x:x.quantile(q,interpolation='linear'))
        hi[p]=((score>0)&(score>=threshold)&(det>=2)).astype('boolean').mask(threshold.isna())
    anchor=(raw[['Tcf7','Lef1']]>0).any(axis=1)&(raw[['Slamf6','Id3','Bcl6','Myb']]>0).any(axis=1)
    context=(raw[['Pdcd1','Tox']]>0).any(axis=1)
    joint=hi.memory_preservation&hi.checkpoint_context&~hi.terminal_exhaustion&~hi.cytotoxic&anchor&context
    ck(label+'_joint_n',int(joint.sum())=={'Q75':13,'Q67':24,'Q80':11}[label])
    if label=='Q75':
        ck('Q75_route_matches',np.array_equal(joint.to_numpy(dtype=bool),f.joint_flag.to_numpy(dtype=bool)))
        ck('Q75_high_matches',all(hi[p].equals(f[p+'_high'].astype('boolean').rename(p)) for p in panels.index))
        boundary=['NK_boundary','myeloid_boundary','gdT_boundary','innate_like_boundary','CD4_Treg_boundary','IFN_response','IEG_stress','cycling']
        bh=hi[boundary].any(axis=1).astype('boolean')
        bh=bh.mask(~bh & hi[boundary].isna().any(axis=1))|f.original_mixed|f.Wang70
        expected=np.where(~joint,'NO_JOINT_WORKING_FLAG',np.where(bh.fillna(False),'joint_evidence_with_boundary',np.where(bh.isna(),'UNRESOLVED','cleaner_joint_evidence')))
        ck('Q75_boundary_class_matches',np.array_equal(expected,f.joint_class))
    allhigh[label]=joint
j=f[f.joint_flag]
ck('13_disposition',len(j)==13 and j.joint_class.value_counts().to_dict()=={'UNRESOLVED':10,'joint_evidence_with_boundary':3})
ck('joint_cohorts',j.cohort.value_counts().to_dict()=={'Wang2023':8,'Winkels2018':3,'Slenders2022':2})
ck('Wang_ATLO_only',(j[j.cohort=='Wang2023'].tissue=='ATLO').all())
ck('joint_units',j.registered_unit.nunique()==7 and int((j.registered_unit.value_counts()>=3).sum())==3)
ck('no_70_joint',not j.Wang70.any())
ck('Winkels_single_pool',j[j.cohort=='Winkels2018'].registered_unit.nunique()==1)
rep=rd('pattern_representation')
ck('no_cohort_full_representation',not rep[(rep.cohort!='ALL')&(rep.pattern=='joint')].status.str.startswith('DESCRIPTIVELY').any())
qc=rd('qc_checks'); ck('executor_technical_qc',qc.passed.all())
summary={'checks':checks,'all_pass':all(checks.values()),'n_checks':len(checks),
         'audit_scope':'local artifact and rule recomputation only; native scores/RDS not rerun',
         'joint':len(j),'unresolved':10,'known_boundary':3,'cleaner':0,
         'remote_pre_post':'executor provenance evidence; original RDS separately live hash verified',
         'verdict_scope':'supports limited descriptive acceptance, not target identity'}
out=ROOT/'results/tables/MA-S1_controller_checks_v1.json'
if out.exists(): raise RuntimeError('Do not overwrite Controller check record')
out.write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False))
