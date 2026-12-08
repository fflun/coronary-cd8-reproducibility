"""Read-only input/key/field audit; no expression or scientific rerun."""
import csv, hashlib, json
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/controller_review_v1'
PREFIX='results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'
def read(rel):
    with (ROOT/rel).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def norm(x):
    if x in ('','NA'): return '<MISSING>'
    if x.lower() in ('true','false'): return x.lower()
    return x
auth=json.loads((ROOT/'results/tables/HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json').read_text(encoding='utf-8-sig'))
for r in auth['inputs']:
    p=ROOT/r['relative_path']; assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
ps=read('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')
ms=read(PREFIX+'cell_metadata.csv'); ss=read(PREFIX+'sample_manifest.csv'); ds=read(PREFIX+'donor_manifest.csv')
pi={p['barcode']:p for p in ps}; mi={m['barcode']:m for m in ms}
assert len(ps)==len(pi)==len(ms)==len(mi)==16323 and pi.keys()==mi.keys()
si={(s['dataset'],s['sample_id']):s for s in ss};bi={(s['dataset'],s['sample_batch']):s for s in ss}
di={(d['dataset'],d['manifest_key']):d for d in ds}
assert len(si)==len(bi)==54 and len(di)==44
counter=Counter(); alias=Counter(); active=set(); technical=[]
for b,p in pi.items():
    m=mi[b]; k=(m['dataset'],m['sample_id']);s=si[k];active.add(k)
    bm=bi.get((m['dataset'],m['sample_batch']))
    assert bm is None or bm==s
    if bm is None: alias[(m['dataset'],m['sample_batch'],s['sample_batch'])]+=1
    for field in ('donor_id','donor_status','donor_evidence','condition_analysis','condition_raw','tissue_site','assay_type','enrichment_status'):
        assert norm(m[field])==norm(s[field]),(b,field)
    d=di[(s['dataset'],s['donor_id'] or s['working_unit_id'])]
    assert s['sample_id'] in d['sample_ids'].split(';')
    for field in p.keys() & m.keys():
        a,z=p[field],m[field]
        if a==z: tag='EXACT'
        elif norm(a)==norm(z): tag='RENDERING_ONLY'
        elif field=='scrublet_score' and m['dataset']=='GSE314596' and z=='' and float(a)<=.2 and norm(m['scrublet_high_gt_0_2'])=='false':
            tag='PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION'
        elif field=='scrublet_high_gt_0_2' and norm(m['scrublet_score_available'])=='false' and norm(a)=='<MISSING>' and norm(z)=='false':
            tag='LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION'
        else: raise AssertionError(('UNRESOLVED_FIELD_DIFFERENCE',b,field,a,z))
        counter[(field,tag)]+=1
    if p['scrublet_score'] not in ('','NA') and m['scrublet_score'] not in ('','NA'):
        assert float(p['scrublet_score'])==float(m['scrublet_score'])
assert sum(alias.values())==282 and len(alias)==7 and len(active)==49
assert counter[('scrublet_score','PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION')]==13171
assert counter[('scrublet_high_gt_0_2','LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION')]==2993
assert counter[('scrublet_score','EXACT')]==159
result=dict(captured_utc=datetime.now(timezone.utc).isoformat(),status='PASS_FOR_SCOPED_INPUT_SEMANTICS_NOT_SCIENTIFIC_COMPLETION',
    input_hash_checks=len(auth['inputs']),cells=16323,sample_skeleton=54,active_samples=len(active),
    nontechnical_conflicts=0,cross_sample_conflicts=0,donor_chain_conflicts=0,
    aliases=[dict(dataset=k[0],cell_batch=k[1],sample_batch=k[2],n=v) for k,v in sorted(alias.items())],
    field_categories=[dict(field=k[0],category=k[1],n=v) for k,v in sorted(counter.items())],
    technical_chain='NOT_USED_IN_DISTRIBUTION; preserve both original fields; NA is not negative',
    upstream_provenance='scripts/atlas/12_cd8_metadata_gate01_r1.py lines 168-170 and 220-224',
    scripts_reviewed=['executor_v1 counts/read/join/aggregation/feasibility/finalize','executor_v2 exact alias repair and fatal common-field assertion'],
    RDS_reads=0,SSH=0,expression_reads=0)
OUT.mkdir(parents=True,exist_ok=True)
with (OUT/'controller_chain_check_v1.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k not in ('field_categories','aliases')},ensure_ascii=False))
