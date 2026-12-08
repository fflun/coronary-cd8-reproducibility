"""Read-only metadata aggregation; no expression reads or statistical tests."""
import csv, hashlib, json
from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime, timezone

root = Path(__file__).resolve().parents[2]
tab = root / 'results/tables'
prefix = 'Human_five_cohort_comparison_readiness_20261010'
inputs = [tab/'atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv',
          tab/'atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv',
          tab/'GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv',
          tab/'GSE314596_26sample_approximate_link_overlay_20261010.csv',
          root/'PROJECT_CURRENT.md', root/'STATUS.md']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
pre = {str(p.relative_to(root)): sha(p) for p in inputs}
samples, cells, cross = [read(p) for p in inputs[:3]]
assert len(samples)==54 and len(cells)==16323
assert len({r['barcode'] for r in cells})==16323
assert len({(r['dataset'],r['sample_id']) for r in samples})==54
cc = Counter((r['dataset'],r['sample_id']) for r in cells)
target = Counter((r['dataset'],r['sample_id']) for r in cells if r['in_candidate127']=='TRUE')
assert sum(target.values())==127
for r in samples:
    k=(r['dataset'],r['sample_id'])
    assert cc[k]==int(r['n_cd8']) and target[k]==int(r['n_candidate127'])
assert sum(int(r['n_cd8'])>0 for r in samples)==49
cx={r['sampleID']:r for r in cross}
assert len(cx)==26
for r in samples:
    if r['dataset']=='GSE314596':
        c=cx[r['sample_id']]
        assert int(c['n_CD8'])==int(r['n_cd8'])
        assert int(c['n_candidate127'])==int(r['n_candidate127'])

groups=defaultdict(list)
units=defaultdict(list)
for r in samples:
    ds=r['dataset']
    condition=cx[r['sample_id']]['author_HF'] if ds=='GSE314596' else r['condition_analysis']
    groups[(ds,condition)].append(r)
    unit=r['donor_id'] or r['working_unit_id'] or r['sample_id']
    units[(ds,condition,unit)].append(r)
rows=[]
for (ds,cond),rs in sorted(groups.items()):
    donors={r['donor_id'] for r in rs if r['donor_id']}
    covered={r['donor_id'] for r in rs if r['donor_id'] and int(r['n_cd8'])>0}
    provisional=[r for r in rs if ds=='GSE314596' and cx[r['sample_id']]['link_class']=='UNIQUE_COMPOSITE_MATCH_PROVISIONAL']
    rows.append(dict(dataset=ds,condition=cond,n_libraries_or_working_units=len(rs),
        n_units_with_cd8=sum(int(r['n_cd8'])>0 for r in rs),
        n_resolved_donor_groups=len(donors) if donors else 'NA',
        n_resolved_donor_groups_with_cd8=len(covered) if donors else 'NA',
        n_reported_individuals_in_pool={'SAP':4,'ACS':3}.get(cond,'NA') if ds=='GSE184073' else 'NA',
        n_unique_composite_links=len(provisional) if ds=='GSE314596' else 'NA',
        n_cd8=sum(int(r['n_cd8']) for r in rs), n_candidate127=sum(int(r['n_candidate127']) for r in rs),
        sample_keys='|'.join(r['sample_id'] for r in rs),
        donor_keys='|'.join(sorted(donors)) or 'NA',
        unit_caveat='P4 appears in Ctl and Athero; do not add group counts' if ds=='GSE317680' else
          'RCA grouping from author naming and study design; rca4 has no frozen CD8' if ds=='GSE131778' else
          'Individual contributors inseparable; one pool per condition' if ds=='GSE184073' else
          'Working units and provisional clinical links are not certified independent patients' if ds=='GSE314596' else
          'Aggregate multiple CA libraries within patient; non-diseased vessel not healthy person'))
unit_rows=[]
for (ds,cond,u),rs in sorted(units.items()):
    unit_rows.append(dict(dataset=ds,condition=cond,unit=u,unit_type='donor_group' if rs[0]['donor_id'] else 'pool' if ds=='GSE184073' else 'working_sample',
        sample_keys='|'.join(r['sample_id'] for r in rs),n_cd8=sum(int(r['n_cd8']) for r in rs),
        n_candidate127=sum(int(r['n_candidate127']) for r in rs)))
outputs=[]
for suffix,data in [('groups.csv',rows),('units.csv',unit_rows)]:
    p=tab/f'{prefix}_{suffix}'
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    outputs.append(dict(path=str(p.relative_to(root)),rows=len(data),sha256=sha(p)))
assert sum(r['n_cd8'] for r in rows)==16323 and sum(r['n_candidate127'] for r in rows)==127
post={str(p.relative_to(root)):sha(p) for p in inputs}
assert pre==post
receipt=dict(time=datetime.now(timezone.utc).isoformat(),input_pre=pre,input_post=post,all_inputs_unchanged=True,
    sample_rows=54,positive_cd8_sample_rows=49,cell_rows=16323,candidate127=127,outputs=outputs,
    expression_read=False,clinical_test_run=False,notes='10 disease/background group rows; group donor counts are not additive across P4 conditions or certified across cohorts')
with (tab/f'{prefix}_receipt.json').open('x',encoding='utf-8') as f: json.dump(receipt,f,ensure_ascii=False,indent=2)
print(json.dumps(rows,ensure_ascii=False,indent=2))
