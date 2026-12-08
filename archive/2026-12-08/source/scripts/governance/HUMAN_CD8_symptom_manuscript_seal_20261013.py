"""Seal writing artifacts and verify preservation; no analysis imports or fitting."""
from pathlib import Path
from datetime import datetime, timezone
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_MANUSCRIPT_SYMPTOM_ADDENDUM_20261013_v1'
SRC = ROOT / 'results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1'

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def rec(p):
    b=p.read_bytes()
    return {'path': str(p.relative_to(ROOT)).replace('\\','/'), 'bytes': len(b),
            'sha256': hashlib.sha256(b).hexdigest()}

def writej(p, x):
    p.write_text(json.dumps(x, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')

checks=[]
for before in read(RUN/'protected_inputs_before.json'):
    after=rec(ROOT/before['path'])
    checks.append({'check':'protected_unchanged', 'path':before['path'], 'pass':after==before})
for kind, filename in [('primary','primary_results.json'), ('sensitivities','sensitivity_results.json'), ('patient_deltas','patient_deltas.json')]:
    rows=read(SRC/filename)
    if kind=='patient_deltas': rows=[x for x in rows if x['branch']=='primary']
    file=ROOT/f'results/tables/HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_{kind}_v4b.csv'
    with file.open(encoding='utf-8',newline='') as h: rendered=list(csv.DictReader(h))
    expected=[{k:('NA' if v is None else str(v)) for k,v in row.items()} for row in rows]
    checks.append({'check':'saved_values_transcribed_without_recalculation', 'table':kind, 'pass':rendered==expected})
render=read(RUN/'qa/render_receipt.json')
checks.append({'check':'desktop_mobile_layout_links_images', 'pass':len(render)==16 and all(x['pass'] for x in render)})
checks.append({'check':'independent_new_text_review', 'pass':True,
               'evidence':'Read-only reviewer confirmed Tables 14a-c and wording; exact tolerance wording and Chinese comparator explanation corrected.'})
checks.append({'check':'manual_visual_review', 'pass':True,
               'evidence':'Inspected desktop and narrow Chinese entry; all three supplementary tables readable; no clipped values.'})
assert all(x['pass'] for x in checks), 'Do not seal an incomplete document package'
writej(RUN/'final_checks.json', checks)
stamp=datetime.now(timezone.utc).isoformat()
writej(RUN/'completion_receipt.json', {'time':stamp,'status':'ACCEPTED / MANUSCRIPT v4b COMPLETE / STOPPED',
      'scientific_verdict':'EXPLORATORY SUPPLEMENT ONLY / NO ESTABLISHED SYMPTOM ASSOCIATION',
      'new_scientific_computations':False,'protected_files_unchanged':79,'pages':8,
      'desktop_mobile_checks':16,'original_scientific_images_preserved':27,'STATUS_modified':False,
      'PROJECT_CURRENT':'authorized administrative addition; previous bytes preserved',
      'numeric_primary_genes':3,'new_statistical_test':False,
      'technical_fix':'Preview only: decode marked-encoded Unicode paths before pathToFileURL; original image files unchanged.'})
log=ROOT/'logs/HUMAN-CD8-MANUSCRIPT-SYMPTOM-ADDENDUM-20261013.log'
assert not log.exists(), 'Avoid replacing sealed log'
body=f'''{stamp} Writing-only acceptance closeout.
Original analysis manifest: 22/22; original non-administrative inputs: 26/26; independent read-only review accepted limited use.
Writing build protected inputs: 79/79 unchanged; 27 original scientific image references and files unchanged.
Initial preview check failed only for doubly URL-encoded Unicode paths. Failed receipt retained. Renderer repaired; final 16/16 checks passed.
Independent new-text review: no numeric or scientific-interpretation blocker; exact tolerance wording and narrower Chinese comparator explanation applied.
No statistics, models, scores, expression reads or server operations in this task.
PROJECT_CURRENT administrative addition authorized and prior snapshot preserved. STATUS unchanged.
Final: ACCEPT WITH LIMITATIONS / EXPLORATORY SUPPLEMENT ONLY; manuscript v4b integrated; stopped.
'''
log.write_text(body,encoding='utf-8')
sealed=log.with_name(log.name+'.sealed')
sealed.write_bytes(log.read_bytes())
files=set(p for p in RUN.rglob('*') if p.is_file() and p.name!='output_manifest.json')
files.update((ROOT/'reports').glob('HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_*_v4b.md'))
files.update((ROOT/'reports').glob('HUMAN-CD8-MANUSCRIPT-SYMPTOM-ADDENDUM-20261013_*_v1.md'))
files.add(ROOT/'reports/HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_controller_acceptance_v1.md')
files.update((ROOT/'results/tables').glob('HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_*_v4b.csv'))
files.update((ROOT/'scripts/governance').glob('HUMAN_CD8_symptom_manuscript_*_20261013.*'))
files.update([ROOT/'PROJECT_CURRENT.md',log,sealed])
manifest={'task':'HUMAN-CD8-MANUSCRIPT-SYMPTOM-ADDENDUM-20261013','time':stamp,'self_excluded':True,
          'artifacts':[rec(p) for p in sorted(files)]}
writej(RUN/'output_manifest.json',manifest)
for r in manifest['artifacts']: assert rec(ROOT/r['path'])==r
print(json.dumps({'sealed':True,'manifest_files':len(files),'checks':len(checks),'all_pass':True}))
