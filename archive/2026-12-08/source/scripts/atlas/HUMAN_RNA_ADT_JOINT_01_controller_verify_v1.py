"""Independent read-only arithmetic/closure review; no source/output mutation."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_RNA_ADT_JOINT_01_v1/run01'
OLD=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01'
checks=[]
def check(name, ok, n=None):
    checks.append(dict(check=name,passed=bool(ok),n=n))
def read(p): return pd.read_csv(p,float_precision='round_trip')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def compare(actual, expected, keys, columns, label):
    check(label+'_keys_unique',not actual.duplicated(keys).any() and not expected.duplicated(keys).any())
    a=actual.set_index(keys).sort_index(); e=expected.set_index(keys).sort_index()
    check(label+'_keysets',a.index.equals(e.index),len(e))
    assert a.index.equals(e.index),label
    for c in columns:
        check(label+'_'+c,np.allclose(pd.to_numeric(a[c]),pd.to_numeric(e[c]),equal_nan=True,rtol=1e-11,atol=1e-12),len(e))
def desc(x):
    z=x.dropna()
    return dict(requested_n=len(x),valid_n=len(z),positive_n=int((z>0).sum()),negative_n=int((z<0).sum()),zero_n=int((z==0).sum()),NA_n=int(x.isna().sum()),median=z.median(),q25=z.quantile(.25),q75=z.quantile(.75),minimum=z.min(),maximum=z.max())

freeze=json.loads((ROOT/'results/tables/HUMAN-RNA-ADT-JOINT-01_task_freeze_v1.json').read_text())
for r in freeze['bindings']:
    p=ROOT/r['path']; check('frozen_'+r['path'],p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
role=read(ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv').set_index('barcode')
state=read(ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv').set_index('barcode')
axis=read(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv').set_index('barcode')
check('16323_and_127_473',len(role)==16323 and role.candidate_full127.sum()==127 and role.supporting473.sum()==473 and not (role.candidate_full127 & role.supporting473).any())
full=read(OLD/'tables/full101_distribution_membership.csv'); p99=read(OLD/'tables/P99_membership.csv')
cell=read(RUN/'tables/cell_RNA_evidence.csv')
check('full101_exact',len(cell)==101 and set(cell.barcode)==set(full.barcode) and not cell.barcode.duplicated().any())
f1=[c for c in state if c.startswith('score_')]
f2=[c for c in axis if c not in ['dataset','unit_id','primary','candidate_full127','supporting473']]
rna=state[f1].join(axis[f2],how='left')
compare(cell[['barcode']+f1+f2],rna.loc[full.barcode].reset_index(),['barcode'],f1+f2,'preserved_RNA_values')
protein=read(OLD/'tables/same_cell_combination_values.csv')
protein=protein[protein.barcode.isin(full.barcode)]
compare(read(RUN/'tables/cell_ADT_evidence.csv'),protein,['barcode','source_feature','layer_kind'],['value'],'preserved_ADT_values')
effect=read(OLD/'tables/candidate_marker_effects.csv')
compare(read(RUN/'tables/cell_ADT_effect_evidence.csv'),effect,['view','comparison','barcode','marker'],['candidate_CLR','reference_CLR_median','d','reference_finite_n'],'preserved_ADT_effects')
copied=read(RUN/'tables/cell_ADT_effect_evidence.csv')
ek=['view','comparison','barcode','marker']
a=copied.set_index(ek).sort_index(); e=effect.set_index(ek).sort_index()
check('reference_ID_lists_unchanged',a.reference_ids.fillna('').equals(e.reference_ids.fillna('')))
missing=a.reference_ids.isna()
check('empty_reference_semantics',a.loc[missing,'reference_requested_n'].eq(0).all() and a.loc[missing,'reference_finite_n'].eq(0).all() and a.loc[missing,'d'].isna().all())
for keys,name in [(['view','comparison','marker'],'protein_direction_distribution'),(['view','comparison','dataset','unit_id','marker'],'unit_distribution')]:
    expected=pd.DataFrame([dict(zip(keys,key),**desc(g.d)) for key,g in effect.groupby(keys)])
    compare(read(RUN/f'tables/{name}.csv'),expected,keys,list(desc(pd.Series([1.,0.,np.nan]))),name)

trace=read(OLD/'tables/reference_trace.csv')
observed=read(RUN/'tables/RNA_existing_score_contrasts.csv')
rows=[]
for comp in ['P','N','M','A']:
    groups={b:g.reference_barcode.to_list() for b,g in trace[trace.comparison==comp].groupby('barcode')}
    for b in p99.barcode:
        ids=groups.get(b,[]); values=rna.loc[ids]; med=values.median()
        for f in f1+f2:
            rows.append(dict(comparison=comp,barcode=b,dataset=role.at[b,'dataset'],unit_id=role.at[b,'unit_id'],feature=f,candidate_existing_value=rna.at[b,f],reference_existing_median=med[f],d=rna.at[b,f]-med[f],reference_requested_n=len(ids),reference_finite_n=values[f].count()))
expected=pd.DataFrame(rows)
compare(observed,expected,['comparison','barcode','feature'],['candidate_existing_value','reference_existing_median','d','reference_requested_n','reference_finite_n'],'RNA_trace_differences')
unit=pd.DataFrame([dict(zip(['comparison','dataset','unit_id','feature'],key),**desc(g.d)) for key,g in expected.groupby(['comparison','dataset','unit_id','feature'])])
compare(read(RUN/'tables/RNA_unit_contrasts.csv'),unit,['comparison','dataset','unit_id','feature'],list(desc(pd.Series([1.,0.,np.nan]))),'RNA_unit')
summary=pd.DataFrame([dict(zip(['comparison','feature'],key),**desc(g['median'])) for key,g in unit.groupby(['comparison','feature'])])
compare(read(RUN/'tables/RNA_cohort_contrasts.csv'),summary,['comparison','feature'],list(desc(pd.Series([1.,0.,np.nan]))),'RNA_cohort')
cross=read(RUN/'tables/cross_modal_evidence_interpretation.csv')
for i,r in cross.iterrows():
    rd=expected[(expected.comparison==r.comparison)&(expected.feature==r.RNA_feature)].set_index('barcode').d
    ad=effect[(effect.view=='main')&(effect.comparison==r.comparison)&(effect.marker==r.marker)].set_index('barcode').d
    j=pd.DataFrame({'r':rd,'a':ad}); z=j.dropna()
    expect=[len(j),len(z),((z.r>0)&(z.a>0)).sum(),((z.r>0)&(z.a<0)).sum(),((z.r<0)&(z.a>0)).sum(),((z.r<0)&(z.a<0)).sum(),((z.r==0)|(z.a==0)).sum(),len(j)-len(z)]
    cols=['paired_requested_n','paired_evaluable_n','RNA_positive_ADT_positive_n','RNA_positive_ADT_negative_n','RNA_negative_ADT_positive_n','RNA_negative_ADT_negative_n','either_zero_n','NA_n']
    check('cross_tab_'+str(i),all(int(r[c])==int(v) for c,v in zip(cols,expect)))
check('raw_RNA_ADT_explicit_NA',cross.same_gene_raw_RNA_ADT.eq('NOT_EVALUABLE').all())
check('no_independent_sources_claimed',(~cross.independent_source_evidence).all())

manifest_path=RUN/'manifest.json'
if manifest_path.exists():
    artifacts=json.loads(manifest_path.read_text())['artifacts']
    for r in artifacts:
        p=ROOT/r['path'];check('artifact_'+r['path'],p.exists() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
    listed={str((ROOT/r['path']).resolve()) for r in artifacts}
    current={str(p.resolve()) for p in RUN.rglob('*') if p.is_file() and p!=manifest_path}
    check('no_unlisted_run_files',current<=listed)
    check('no_duplicate_manifest_paths',len(listed)==len(artifacts))
else: check('final_manifest_present',False)
prepost=RUN/'tables/input_hashes_pre_post.csv'
if prepost.exists():
    data=read(prepost)
    for _,r in data.iterrows():
        p=ROOT/r.path
        check('input_post_'+r.path,sha(p)==r.pre_sha256==r.post_sha256 and p.stat().st_size==r.pre_bytes==r.post_bytes)
else:check('input_prepost_present',False)
print(json.dumps(dict(task='HUMAN-RNA-ADT-JOINT-01',review='Controller read-only independent reconstruction',checks=len(checks),passed=sum(c['passed'] for c in checks),failed=[c for c in checks if not c['passed']],details=checks),ensure_ascii=False,indent=2))
