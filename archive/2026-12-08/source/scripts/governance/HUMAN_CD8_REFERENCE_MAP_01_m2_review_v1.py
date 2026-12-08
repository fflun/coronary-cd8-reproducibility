"""Independent Controller checks of delivered summaries, not a scientific rerun."""
from pathlib import Path
import datetime
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
OUT = ROOT / 'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v1.json'
assert not OUT.exists(), 'Preserve previous review.'
checks = []
def check(name, ok, detail=None):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))
def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)
def close(a, b):
    return np.allclose(np.asarray(a, dtype=float), np.asarray(b, dtype=float), rtol=0, atol=1e-10, equal_nan=True)
def num(x):
    return pd.to_numeric(x, errors='coerce')
def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''): h.update(chunk)
    return h.hexdigest()

cells = read(RUN / 'tables/cell_reference_predictions.csv')
pred = read(RUN / 'mapping/author_predictions.csv')
anchor_path = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/tables/descriptive_anchor.csv'
member_path = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/tables/legacy_membership_crosswalk.csv'
anchor = read(anchor_path).set_index('barcode').loc[cells.barcode].reset_index()
member = read(member_path).set_index('barcode').loc[cells.barcode].reset_index()
check('cell_order_and_universe', len(cells)==16323 and cells.barcode.is_unique and cells.barcode.tolist()==pred.barcode.tolist())
check('all_original_anchor_fields_preserved', cells[list(anchor.columns)].equals(anchor))
check('all_frozen_membership_preserved', cells.legacy_membership.equals(member.legacy_membership) and cells.legacy_membership.value_counts().to_dict()=={'neither':15723,'supporting473':473,'candidate127':127})
float_cols=['author_confidence','top1_support','top2_support','margin','reference_distance_min','reference_distance_mean','reference_distance_median']
exact_cols=[c for c in pred.columns if c not in float_cols and c!='top_tie']
check('same_author_prediction_fields', cells[exact_cols].equals(pred[exact_cols]) and all(close(num(cells[c]),num(pred[c])) for c in float_cols) and cells.top_tie.str.lower().equals(pred.top_tie.str.lower()))
known = ~anchor.working_unit_id.isin(['','NA','UNKNOWN','UNRESOLVED'])
expected_units=anchor.dataset+'::'+anchor.working_unit_id.where(known,'UNKNOWN_AGGREGATE_NOT_SAMPLE')
check('unknown_units_not_invented', cells.descriptive_unit_key.equals(expected_units) and cells.unit_known.str.lower().eq('true').equals(known) and (~known).sum()==2611)
labels=json.loads((RUN/'mapping/support_semantics.json').read_text())['label_order']+['NA']
groups={'cluster':'cluster','cohort':'dataset','working_unit':'descriptive_unit_key','legacy_membership':'legacy_membership'}
tables=pd.concat([read(RUN/'tables'/f) for f in ['cluster_label_summary.csv','cohort_unit_label_summary.csv','legacy_membership_mapping.csv']],ignore_index=True)
summary_errors=[]
expected_keys=[]
for scope,col in groups.items():
    for key,g in cells.groupby(col):
        for label in labels:
            expected_keys.append((scope,key,label))
            row=tables[(tables.scope==scope)&(tables.group==key)&(tables.author_label==label)]
            n=int(g.author_label.eq(label).sum()); total=len(g); assigned=int(g.author_label.ne('NA').sum())
            if len(row)!=1:
                summary_errors.append([scope,key,label,'missing/duplicate']); continue
            r=row.iloc[0]
            good=(int(r['n'])==n and int(r.total_input_n)==total and int(r.assigned_n)==assigned and close([r.proportion_all],[n/total]))
            good=good and (r.proportion_assigned=='NA' if label=='NA' or not assigned else close([r.proportion_assigned],[n/assigned]))
            if scope=='working_unit' and key.endswith('::UNKNOWN_AGGREGATE_NOT_SAMPLE'):
                good=good and r.unit_interpretation=='UNKNOWN_AGGREGATE_NOT_SAMPLE'
            if not good: summary_errors.append([scope,key,label,'value/denominator'])
check('all_counts_proportions_zero_rows_and_denominators', not summary_errors and len(tables)==len(expected_keys) and set(map(tuple,tables[['scope','group','author_label']].values))==set(expected_keys),summary_errors)
diag=read(RUN/'tables/prediction_diagnostics.csv')
diag_errors=[]
for scope,col in groups.items():
    for key,g in cells.groupby(col):
        r=diag[(diag.scope==scope)&(diag.group==key)]
        if len(r)!=1: diag_errors.append([scope,key,'row']); continue
        r=r.iloc[0]
        nna=int(g.author_label.eq('NA').sum()); ntie=int(g.top_tie.str.lower().eq('true').sum())
        ok=int(r['n'])==len(g) and int(r.NA_n)==nna and int(r.tie_n)==ntie and close([r.NA_fraction,r.tie_fraction],[nna/len(g),ntie/len(g)])
        for c in float_cols:
            values=num(g[c]).dropna()
            ok=ok and int(r[c+'_available_n'])==len(values)
            for q,n in [(0,'min'),(.25,'q25'),(.5,'median'),(.75,'q75'),(1,'max')]:
                actual=float(r[c+'_'+n]) if r[c+'_'+n]!='NA' else np.nan
                ok=ok and close([actual],[values.quantile(q) if len(values) else np.nan])
        if not ok:diag_errors.append([scope,key,'value'])
check('all_support_distance_NA_tie_descriptive_diagnostics', not diag_errors and len(diag)==sum(cells[c].nunique() for c in groups.values()),diag_errors)
old=read(ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/tables/cluster_state_summary.csv')
competition=read(RUN/'tables/competing_interpretation_by_cluster.csv')
check('old_competing_interpretations_preserved', len(competition)==11 and competition[list(old.columns)].equals(old) and competition.OOD_status.eq('NOT_CALIBRATED').all())
dist_errors=[]
for r in competition.itertuples():
    actual=json.loads(r.reference_label_distribution)
    expected=cells.loc[cells.cluster==r.cluster,'author_label'].value_counts().reindex(labels,fill_value=0).to_dict()
    if actual!=expected:dist_errors.append(r.cluster)
check('cluster_interpretation_counts_same_predictions', not dist_errors,dist_errors)

# Verify aggregation against existing sidecar; no RDS, new normalization, scores or DE.
marker_list='TCF7 LEF1 CCR7 SELL IL7R GZMK PDCD1 TOX TIGIT HAVCR2 LAG3 CTLA4 GZMB GNLY PRF1 FOS JUN HLA-DRA MKI67 ISG15'.split()
canonical_path=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz'
chunks=[]
for chunk in pd.read_csv(canonical_path,chunksize=150000):
    chunks.append(chunk[chunk.gene.isin(marker_list)])
raw=pd.concat(chunks,ignore_index=True)
raw=raw.merge(cells[['barcode','author_label','cluster']],on='barcode',validate='many_to_one')
check('fixed_twenty_marker_sidecar_keys', len(raw)==16323*20 and not raw.duplicated(['barcode','gene']).any() and set(raw.gene)==set(marker_list))
observed=read(RUN/'tables/expression_support_descriptive.csv').set_index(['scope','group','gene'])
exp_errors=[]; expected_rows=0
for scope in ['author_label','cluster']:
    for (group,gene),g in raw.groupby([scope,'gene']):
        expected_rows+=1; key=(scope,group,gene)
        if key not in observed.index: exp_errors.append([*key,'missing']);continue
        row=observed.loc[key]
        vals=[len(g),g.counts.notna().sum(),g.counts.gt(0).sum(),g.counts.gt(0).sum()/g.counts.notna().sum(),g.data.notna().sum(),g.data.mean(),g.data.median()]
        names=['total_cells','counts_measured_n','counts_detected_n','detection_fraction','data_measured_n','mean_data','median_data']
        if not close(num(row[names]),vals) or row.new_scores.lower()!='false':exp_errors.append([*key,'value'])
check('all_fixed_marker_summary_values', not exp_errors and len(observed)==expected_rows==360,exp_errors)
candidate=cells[cells.legacy_membership=='candidate127']
tpex=cells[cells.author_label=='CD8.TPEX']
result={'task':'HUMAN-CD8-REFERENCE-MAP-01','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scope':'Read-only delivered CSV/sidecar verification; no RDS, normalization, scores, DE or new projection','checks':checks,'result':'PASS' if all(c['passed'] for c in checks) else 'RETURN','candidate127_label_counts':candidate.author_label.value_counts().to_dict(),'reference_TPEX_n':len(tpex),'reference_TPEX_old_roles':tpex.legacy_membership.value_counts().to_dict(),'reference_TPEX_cohorts':tpex.dataset.value_counts().to_dict(),'reference_TPEX_old_clusters':tpex.cluster.value_counts().to_dict(),'evidence_hashes':{str(p.relative_to(ROOT)):sha(p) for p in [anchor_path,member_path,canonical_path,*sorted((RUN/'tables').glob('*.csv'))]}}
with OUT.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='evidence_hashes'},ensure_ascii=False))
assert result['result']=='PASS'
