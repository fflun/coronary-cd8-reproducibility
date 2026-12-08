"""Read-only result QA and a small inspectable companion; no expression access."""
from pathlib import Path
import json, hashlib, io, contextlib, datetime

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'

def load(p): return json.loads(p.read_text(encoding='utf-8'))
def save(p,d):
 with p.open('x',encoding='utf-8') as f: json.dump(d,f,indent=2,ensure_ascii=False); f.write('\n')
def hashfile(p): return hashlib.sha256(p.read_bytes()).hexdigest()

parts=[
 ('markdown','# GSE260657 coverage review companion\n\nTechnical input PASS; current binary entry HOLD. This notebook only reads existing result JSON files. No source matrices, HLA values or clinical tests. Counts are screening evidence, not final CD8 annotation.'),
 ('code',"from pathlib import Path\nimport json\nroot = Path.cwd()\nwhile not (root / 'PROJECT_CURRENT.md').exists():\n    if root == root.parent: raise RuntimeError('Open within the project')\n    root = root.parent\nout = root / 'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'\npatients = json.loads((out / 'patient_coverage.json').read_text(encoding='utf-8'))\nassert len(patients) == 15\nassert sum(p['released_cells'] for p in patients) == 7690\nprint('15 patients; 7690 released cells; source closure checked separately')"),
 ('markdown','## Existing counts and the interpretation limit\n\nPre-boundary CD8 support is not permission to include these cells. Unknown/low-level competing lineage signals cannot be resolved by treating every positive count as a true conflict.'),
 ('code',"from collections import Counter\nstates = Counter()\nfor p in patients:\n    calls = json.loads((out / 'cell_calls' / (p['gsm'] + '.json')).read_text(encoding='utf-8'))\n    support = [c for c in calls if c['CD8B_support'] or c['CD8A_only_support']]\n    states.update(c['state_screen'] for c in support)\nassert sum(states.values()) == 456\nassert sum(p['CD8_panel_eligible'] for p in patients) == 0\nprint(dict(states))\nprint('Strict no-warning entry = 0; this is NOT a biological absence conclusion.')"),
 ('markdown','## Methods and sources\n\nExact rules and extraction are in scripts/governance/gse260657_minimal_cd8_preflight01.py and reports/tasks/HUMAN-GSE260657-MINIMAL-CD8-COVERAGE-PREFLIGHT-01_design_v1.md. Independent review: scripts/governance/gse260657_panel_independent_review01.py. No score, classifier or outcome is re-run here.\n\n## Takeaway\n\nDo not directly start symptom statistics. The existing binary panel has limited lineage/background discrimination and sparse exclusive-state coverage. Preserve all results without tuning cutoffs.')]
cells=[]; ns={}; n=0
for i,(kind,text) in enumerate(parts):
 c={'id':f'cell-{i}','cell_type':kind,'metadata':{},'source':text.splitlines(True)}
 if kind=='code':
  n+=1; buf=io.StringIO()
  with contextlib.redirect_stdout(buf): exec(compile(text,f'<coverage-companion-{n}>','exec'),ns)
  c.update(execution_count=n,outputs=[{'output_type':'stream','name':'stdout','text':buf.getvalue().splitlines(True)}])
 cells.append(c)
nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'},'language_info':{'name':'python'},'validation_note':'Code cells executed top-to-bottom using standard Python; nbformat/Jupyter frontend unavailable. No frontend visual QA claimed.'},'cells':cells}
assert all(c['cell_type'] in ('code','markdown') and isinstance(c['source'],list) for c in cells)
save(OUT/'coverage_review_companion.ipynb',nb)
assert load(OUT/'coverage_review_companion.ipynb')==nb
save(OUT/'companion_validation.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'code_cells_executed':n,'json_roundtrip':True,'Jupyter_frontend_tested':False,'reason':'nbformat package absent; did not install dependencies for a read-only companion','source_expression_read':False})
save(OUT/'reproducibility_script_manifest.json',[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':hashfile(p)} for p in [ROOT/'scripts/governance/gse260657_minimal_cd8_preflight01.py',ROOT/'scripts/governance/gse260657_panel_independent_review01.py',Path(__file__).resolve()]])
print('Companion code cells executed:',n)
