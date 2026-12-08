"""Seal writing artifacts after human/model visual inspection; no scientific analysis."""
from pathlib import Path
import csv,hashlib,json,re
from datetime import datetime,timezone
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[2]
TAG='HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
OUT=ROOT/'reports'/f'{TAG}_v2'; FIG=ROOT/'results/figures'/f'{TAG}_v2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((OUT/'layout_receipt.json').read_text(encoding='utf-8'))
for src in r['sources']:assert sha(ROOT/src['path'])==src['sha256'],src['path']
md=(OUT/'Results_中英与图注.md').read_text(encoding='utf-8')
links=re.findall(r'\]\(([^)]+)\)',md)
assert all((OUT/p).resolve().exists() for p in links)
assert len(PdfReader(OUT/'三张主图与补充图_阅读版.pdf').pages)==10
assert len(PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages)==8
for name in ['Fig1_state_context.pdf','Fig3_partial_cross_study_support.pdf','FigS1_function_sensitivity.pdf','FigS2_disease_composition.pdf']:
    assert sha(FIG/name)==sha(ROOT/'results/figures'/f'{TAG}_v1'/name)
qa=dict(status='WRITING_AND_LAYOUT_QA_COMPLETE',timestamp=datetime.now(timezone.utc).isoformat(),science_rerun=False,source_files_unchanged=len(r['sources']),relative_links_valid=len(links),figure_pages_visually_reviewed=10,results_pages_visually_reviewed=8,visual_review='All 18 rendered pages inspected, with detailed views of Fig2 overview, volcano, GO and Results pages. No visible clipping, overlap or missing glyphs.',render_warning='Source PDF font fallback warnings: Symbol and ArialUnicode. Source files unchanged; rendered labels visually readable.',scope='Writing/layout validation only; accepted scientific QA reused, not rerun.')
(OUT/'delivery_qa.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
log=ROOT/'logs'/f'{TAG}_v2_writing.log'
log.write_text('\n'.join([qa['timestamp'],qa['status'],'LOCAL WRITING/LAYOUT ONLY; NO SERVER/EXPRESSION/SCIENTIFIC COMPUTATION','Technical correction: first manifest readback stopped with TypeError WindowsPath not subscriptable; ROOT[path] corrected to ROOT/path; only file-level seal rerun, figures and scientific inputs unchanged.','54 source hashes unchanged; old versions and STATUS preserved','10 figure pages and 8 text pages rendered and reviewed','PDF renderer font-fallback warning preserved in delivery_qa.json','PROJECT_CURRENT updated after preserving old administrative snapshot','Stopped: no downstream task authorized'])+'\n',encoding='utf-8')
files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in ['output_manifest.csv','manifest_validation.json']]+list(FIG.glob('*.pdf'))+[Path(__file__),ROOT/'scripts/reporting/HUMAN_CD8_SNN10_mainfig_results_integration02.py',log,ROOT/'PROJECT_CURRENT.md']
manifest=[]
for p in sorted(files):manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),role='administrative point-in-time snapshot' if p.name=='PROJECT_CURRENT.md' else 'writing/layout artifact'))
with (OUT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','role']);w.writeheader();w.writerows(manifest)
with (OUT/'output_manifest.csv').open(encoding='utf-8-sig',newline='') as f:
    check=list(csv.DictReader(f))
assert all((ROOT/x['path']).stat().st_size==int(x['bytes']) and sha(ROOT/x['path'])==x['sha256'] for x in check)
(OUT/'manifest_validation.json').write_text(json.dumps(dict(entries=len(check),matched=len(check),manifest_sha256=sha(OUT/'output_manifest.csv'),status='PASS',self_exclusion='manifest and validation receipt excluded to avoid circular hashes'),indent=2),encoding='utf-8')
print(json.dumps(dict(status=qa['status'],inputs=len(r['sources']),outputs=len(check),relative_links=len(links)),ensure_ascii=False))
