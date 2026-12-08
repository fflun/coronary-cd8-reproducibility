"""Administrative closeout and old-table reconciliation; no scientific rerun."""
from pathlib import Path
import csv
import hashlib
import json
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01'
RUN = ROOT / 'results/HUMAN_CORONARY_HLAII_GENE_SUPPORT_01_v1'
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

assert json.loads((RUN/'complete.json').read_text())['hits_reconciled'] == 16323
assert json.loads((RUN/'review_receipt.json').read_text())['status'] == 'PASS'
target = ROOT/'results/tables'/(TASK+'_v1_output_manifest.csv')
assert not target.exists(), 'Already closed; do not overwrite.'
old = { (r['dataset'],r['unit']):r for r in read(ROOT/'results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_unit_comparisons.csv') if r['program']=='activation_HLAII' }
reconciled = 0
for r in read(ROOT/'results/tables'/(TASK+'_v1_existing_program_unit.csv')):
    if r['scope'] != 'ORIGINAL':
        continue
    o = old[(r['dataset'],r['unit'])]
    for a,b in [('n0','n_group0'),('n8','n_group8'),('median0','median_group0'),('median8','median_group8'),('delta_0_minus_8','delta_group0_minus_group8')]:
        if r[a] in ('NA','') or o[b] in ('NA',''):
            assert r[a] in ('NA','') and o[b] in ('NA','')
        else:
            assert abs(float(r[a])-float(o[b])) < 1e-12
    reconciled += 1
assert reconciled == len(old)
(RUN/'original_score_reconciliation.json').write_text(json.dumps({'original_units_reconciled':reconciled,'status':'PASS'}),encoding='utf-8')
admin = [{'file':n,'before_sha256':digest(RUN/(n+'.before')),'after_sha256':digest(ROOT/n),'scope':'administrative completion only; not a scientific input'} for n in ['PROJECT_CURRENT.md','STATUS.md']]
(RUN/'administrative_changes.json').write_text(json.dumps(admin,indent=2),encoding='utf-8')
now = datetime.now(timezone.utc).isoformat()
(RUN/'closeout.json').write_text(json.dumps({'utc':now,'status':'COMPLETE / MULTI-GENE HLA-II SUPPORT WITH NON-UNIFORM ACTIVATION CONTEXT / STOPPED','manuscript_modified':False,'no_new_scores':True,'no_downstream_started':True},indent=2),encoding='utf-8')
log=ROOT/'logs'/(TASK+'_v1.log')
with log.open('a',encoding='utf-8') as f:
    f.write(now+' ORIGINAL SCORE RECONCILIATION PASS '+str(reconciled)+' units; REPORT AND CLOSEOUT COMPLETE\n')
sealed=log.with_name(log.name+'.sealed')
assert not sealed.exists()
sealed.write_bytes(log.read_bytes())
files=[*RUN.iterdir(),*(ROOT/'results/tables').glob(TASK+'_v1_*.csv'),ROOT/'reports'/(TASK+'_completion_v1.md'),ROOT/'reports/tasks'/(TASK+'_plan_v1.md'),log,sealed,*(ROOT/'scripts/atlas').glob('human_coronary_hlaii_gene_support01*.py')]
files=sorted(set(p for p in files if p.is_file() and p!=target))
with target.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
    w.writerows({'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':digest(p)} for p in files)
rows=read(target)
for r in rows:
    p=ROOT/r['path']
    assert p.stat().st_size==int(r['bytes']) and digest(p)==r['sha256']
assert digest(log)==digest(sealed)
print(json.dumps({'manifest_files_verified':len(rows),'original_units_reconciled':reconciled,'log_sealed':True,'status':'STOPPED'}))
