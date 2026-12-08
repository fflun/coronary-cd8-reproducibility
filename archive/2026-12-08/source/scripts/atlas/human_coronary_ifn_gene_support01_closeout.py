"""Administrative closeout only; no scientific recomputation."""
from pathlib import Path
import csv
import hashlib
import json
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-CORONARY-IFN-GENE-SUPPORT-01'
RUN = ROOT / 'results/HUMAN_CORONARY_IFN_GENE_SUPPORT_01_v1'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

assert json.loads((RUN / 'complete.json').read_text(encoding='utf-8'))['hits_reconciled'] == 16323
assert json.loads((RUN / 'review_receipt.json').read_text(encoding='utf-8'))['status'] == 'PASS'
target = ROOT / 'results/tables' / (TASK + '_v1_output_manifest.csv')
assert not target.exists(), 'Closeout already exists; inspect rather than overwrite.'
admin = []
for name in ['PROJECT_CURRENT.md', 'STATUS.md']:
    before = RUN / (name + '.before')
    after = ROOT / name
    admin.append({'file': name, 'before_sha256': digest(before), 'after_sha256': digest(after),
                  'scope': 'authorized completion record; not a frozen scientific input'})
(RUN / 'administrative_changes.json').write_text(json.dumps(admin, indent=2), encoding='utf-8')
now = datetime.now(timezone.utc).isoformat()
(RUN / 'closeout.json').write_text(json.dumps({
    'utc': now, 'status': 'COMPLETE / SPARSE GENE-CONCENTRATED HETEROGENEOUS SUPPORT / STOPPED',
    'manuscript_modified': False, 'no_new_scores': True, 'no_downstream_started': True
}, indent=2), encoding='utf-8')
log = ROOT / 'logs' / (TASK + '_v1.log')
with log.open('a', encoding='utf-8') as f:
    f.write(now + ' REPORT AND ADMINISTRATIVE CLOSEOUT COMPLETE; no additional computation\n')
sealed = log.with_name(log.name + '.sealed')
assert not sealed.exists()
sealed.write_bytes(log.read_bytes())
files = [*RUN.iterdir(), *list((ROOT / 'results/tables').glob(TASK + '_v1_*.csv')),
         ROOT / 'reports' / (TASK + '_completion_v1.md'),
         ROOT / 'reports/tasks' / (TASK + '_plan_v1.md'), log, sealed,
         *list((ROOT / 'scripts/atlas').glob('human_coronary_ifn_gene_support01*.py'))]
files = sorted(set(p for p in files if p.is_file() and p != target))
with target.open('w', encoding='utf-8-sig', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['path','bytes','sha256'])
    writer.writeheader()
    writer.writerows({'path': p.relative_to(ROOT).as_posix(), 'bytes': p.stat().st_size,
                      'sha256': digest(p)} for p in files)
with target.open(encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f))
for row in rows:
    p = ROOT / row['path']
    assert p.stat().st_size == int(row['bytes']) and digest(p) == row['sha256']
assert digest(log) == digest(sealed)
print(json.dumps({'manifest_files_verified':len(rows), 'log_sealed':True,
                  'report':TASK + '_completion_v1.md'}))
