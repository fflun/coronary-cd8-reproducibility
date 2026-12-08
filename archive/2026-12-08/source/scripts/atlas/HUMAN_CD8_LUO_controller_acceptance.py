"""Readback-only controller audit. No expression object, model or new scoring."""
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / 'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01'
RUN = ROOT / 'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01'
OUT = ROOT / 'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_controller_review'
OUT.mkdir(exist_ok=True)

def rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

checks = []
def check(name, ok, details):
    checks.append(dict(check=name, passed=bool(ok), details=details))

manifest = rows(TABLE / 'output_manifest.csv')
bad = []
for rec in manifest:
    p = ROOT / rec['path']
    if not p.is_file() or p.stat().st_size != int(rec['bytes']) or sha(p) != rec['sha256']:
        bad.append(rec['path'])
check('sealed_output_manifest', len(manifest) == 107 and not bad, {'records':len(manifest),'mismatches':bad})
integrity = json.loads((RUN / 'input_post_integrity.json').read_text(encoding='utf-8'))
science = [r for r in integrity if not r['administrative']]
bad_inputs = [r['path'] for r in science if r['pre'] != r['post'] or sha(r['path']) != r['pre']]
check('nonadministrative_inputs', not bad_inputs, {'records':len(science),'mismatches':bad_inputs})
cells = rows(RUN / 'remote/cell_scores.csv')
check('cell_closure', len(cells)==16323 and len({r['barcode'] for r in cells})==16323, len(cells))
groups = Counter(r['working_cluster'] for r in cells)
check('15_group_closure', len(groups)==15 and sum(groups.values())==16323, dict(groups))
old = [sum(r[f].upper()=='TRUE' for r in cells) for f in ('in_candidate127','in_supporting473')]
overlap = sum(r['in_candidate127'].upper()=='TRUE' and r['in_supporting473'].upper()=='TRUE' for r in cells)
check('historical_sets',old==[127,473] and overlap==0,{'counts':old,'overlap':overlap})
g10 = [r for r in cells if r['working_cluster']=='SNN_WORK_10']
counts10 = Counter(r['dataset'] for r in g10)
s37 = sum(r['dataset']=='GSE314596' and r['sample_id']=='sample37' for r in g10)
check('target_source_claim', len(g10)==245 and counts10['GSE314596']==240 and s37==107,{'n':len(g10),'sources':dict(counts10),'sample37':s37})
spot = rows(TABLE / 'spotcheck_scores.csv')
maxerr = max(abs(float(r['official'])-float(r['recomputed'])) for r in spot)
check('existing_independent_score_checks',len(spot)==60 and maxerr<1e-10,{'n':len(spot),'max_error':maxerr,'recomputed_this_turn':False})
qa = rows(TABLE / 'local_readback_QA.csv')
check('existing_readback_QA',len(qa)==19 and all(r['pass'].lower()=='true' for r in qa),{'n':len(qa),'repeated_scientific_calculation':False})
cfg = json.loads((RUN / 'config.json').read_text(encoding='utf-8'))
mapping = rows(TABLE / 'program_gene_source_mapping.csv')
check('program_lists',Counter((r['program'],r['human_object_symbol']) for r in mapping)==Counter((p,g) for p,gs in cfg['programs'].items() for g in gs),{'occurrences':len(mapping),'unique':len({r['human_object_symbol'] for r in mapping})})
within = Counter(r['working_cluster'] for r in cells if r['dataset']=='GSE314596')
contrasts = [
    {'contrast':'10_vs_rest','target_n':within['SNN_WORK_10'],'reference_n':sum(within.values())-within['SNN_WORK_10'],'reference_groups':'0-14 except 10'},
    {'contrast':'10_vs_6','target_n':within['SNN_WORK_10'],'reference_n':within['SNN_WORK_6'],'reference_groups':'6'},
    {'contrast':'10_vs_0_3','target_n':within['SNN_WORK_10'],'reference_n':within['SNN_WORK_0']+within['SNN_WORK_3'],'reference_groups':'0 + 3; union for contrast only'},
    {'contrast':'10_vs_8','target_n':within['SNN_WORK_10'],'reference_n':within['SNN_WORK_8'],'reference_groups':'8'},
]
with (OUT/'planned_contrast_counts.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(contrasts[0]));w.writeheader();w.writerows(contrasts)
receipt={'time_utc':datetime.now(timezone.utc).isoformat(),'status':'PASS' if all(r['passed'] for r in checks) else 'FAIL','scope':'Existing tables/hash/receipts readback only; no new scientific analysis or server connection','checks':checks,'planned_contrasts':contrasts,'remote_RDS_check':'Prior pre/post receipts reused; not re-read remotely','visual_check':'Prior four PNG visual QA reused under matching hashes; no independent PDF page audit'}
(OUT/'controller_readback.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
if receipt['status']!='PASS': raise SystemExit(1)
