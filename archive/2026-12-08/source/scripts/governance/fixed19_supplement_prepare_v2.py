"""Read-only preservation check and preparation receipt; no expression reads."""
from pathlib import Path
import csv, hashlib, json, datetime
ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1'
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2'
OUT.mkdir(exist_ok=True)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
with (OLD/'output_manifest.csv').open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
checks=[]
for r in rows:
    p=ROOT/r['path']
    checks.append(dict(path=r['path'],expected_sha256=r['sha256'],exists=p.is_file(),match=p.is_file() and p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']))
receipt=json.loads((OLD/'FINAL_RECEIPT.json').read_text(encoding='utf-8'))
ok=len(checks)==93 and all(r['match'] for r in checks) and sha(OLD/'output_manifest.csv')==receipt['manifest_sha256']
(OUT/'parent_preservation.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
task=ROOT/'reports/tasks/HUMAN-GSE196330-PROTEIN-LABEL-BRIDGE-01_supplement_preparation_v2.md'
result=dict(status='PREPARATION_STARTED_AWAITING_SOURCE_CODE_COVERAGE_PACKAGE' if ok else 'STOP_PARENT_PRESERVATION_CONFLICT',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),parent_manifest_items=len(checks),parent_unchanged=ok,parent_manifest_sha256=sha(OLD/'output_manifest.csv'),preparation_scope_sha256=sha(task),author_main_methods_read=True,official_zenodo_listing_read=True,author_code_read=False,supplementary_methods_read=False,external_coverage_independently_verified=False,expression_comparison_started=False,numerical_design_frozen=False,Bashore_rerun=False,PROJECT_CURRENT_modified=False,STATUS_modified=False)
(OUT/'PREPARATION_RECEIPT.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result))
if not ok: raise SystemExit(2)
