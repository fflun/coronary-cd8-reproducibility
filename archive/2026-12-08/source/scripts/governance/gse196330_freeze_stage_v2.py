from pathlib import Path
import json,csv,hashlib,zipfile,datetime
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
task=ROOT/'reports/tasks/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_executor_task_v2.md'
assert json.loads((OUT/'environment_receipt.json').read_text())['status']=='PASS'
assert not (OUT/'design_freeze.json').exists()
zpath=OUT/'sources/SUPPLEMENTARY_CODE_AND_DATA.zip'
assert sha(zpath)=='a9bcdde10c531c0b6e0a2fb5dd0113eeced7fd96c509f87c002fb4b11fdd2a84'
inputs=[task,zpath,OUT/'sources/41467_2022_35281_MOESM6_ESM.csv',OUT/'sources/41467_2022_35281_MOESM1_ESM.pdf',OUT/'final_cell_metadata_bridge.csv',OUT/'design_stratum_membership.csv',OUT/'design_coverage_tradeoffs.csv',OUT/'metadata_design_receipt.json']
inputs+=list((OUT/'sources/author_selected').rglob('*.R'))
inputs+=list((OUT/'sources/author_selected').rglob('*.tsv'))
inputs+=list((OUT/'sources/author_selected').rglob('HCV_metadata_August20_2022.csv'))
records=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in inputs]
(OUT/'design_input_manifest.json').write_text(json.dumps(records,indent=2,ensure_ascii=False),encoding='utf-8')
record=dict(status='DESIGN_FROZEN_BEFORE_EXPRESSION_READ',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),taskbook_sha256=sha(task),input_manifest_sha256=sha(OUT/'design_input_manifest.json'),expression_read=False)
(OUT/'design_freeze.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
# Extraction follows the frozen record; reads no results for design choices.
staged=[]
with zipfile.ZipFile(zpath) as z:
 for rel in ['Referenced_files/sct_combine/matrix.mtx','Referenced_files/sct_combine/final_SCT_nointegration.rds']:
  name='SUPPLEMENTARY_CODE_AND_DATA/'+rel;p=OUT/'sources/author_selected'/name
  assert not p.exists()
  p.write_bytes(z.read(name))
  staged.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
(OUT/'expression_staging_manifest.json').write_text(json.dumps(staged,indent=2),encoding='utf-8')
package_checks=[]
for p in (OUT/'package_cache').glob('*.zip'):
 with zipfile.ZipFile(p) as z:assert z.testzip() is None
 package_checks.append(dict(file=p.name,sha256=sha(p),zip_crc='PASS'))
(OUT/'package_integrity.json').write_text(json.dumps(package_checks,indent=2),encoding='utf-8')
print(json.dumps(record));print('STAGED',len(staged),'PACKAGE_CRC',len(package_checks))
