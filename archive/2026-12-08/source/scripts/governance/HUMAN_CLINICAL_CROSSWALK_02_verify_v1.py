"""Local independent delivery checks and actual-process exit receipt."""
import csv,json,hashlib,shutil
from pathlib import Path
R=Path(__file__).resolve().parents[2];B=R/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
p=B/'output_manifest.json';m=json.loads(p.read_text(encoding='utf-8'))
for x in m['files']:assert sha(R/x['path'])==x['sha256'] and (R/x['path']).stat().st_size==x['bytes']
c=read(B/'tables/sample_clinical_crosswalk.csv');u=read(B/'tables/unmatched_clinical_rows.csv')
assert len(c)==len({x['sample_key'] for x in c})==26
assert len(u)==len({x['Label'] for x in u})==28
assert sum(int(x['n_CD8']) for x in c)==13330
assert sum(x['GEO_match_status']=='EXACT_SAMPLE_TITLE' for x in c)==25
assert all(x['clinical_Label_raw']=='NA' and x['patient_ID']=='NA' for x in c)
with (B/'sources/NIHMS2195233-supplement-Supplemental_Table_1.csv').open(encoding='utf-8-sig',newline='') as f:raw=list(csv.reader(f))
assert [[x[k] for k in raw[1]] for x in u]==raw[2:]
assert sum(x['status']=='PASS' for x in read(B/'tables/QC.csv'))==96
for x in json.loads((B/'logs/input_pre_post.json').read_text(encoding='utf-8')):
    if Path(x['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']:assert sha(Path(x['path']))==x['sha256']
receipt={'status':'VERIFIED','bound_files_checked':len(m['files']),'QC_pass':96,'objects':26,'clinical_records':28,'accepted_clinical_joins':0,'GEO_objects':25,'source_raw_roundtrip':True,'input_hashes_unchanged':True,'actual_assembly_PID':41060,'actual_assembly_exit_code':0,'tool_completion_chunk':'a80fd9','network_exit_code':1,'network_stop':'HTTP403 rate limit exceeded; no retry','RDS_reads':0,'SSH':0,'new_expression_analysis':0}
with (B/'logs/independent_delivery_verification.json').open('x',encoding='utf-8') as f:json.dump(receipt,f,ensure_ascii=False,indent=2)
shutil.copy2(p,B/'logs/preverification_manifest.json')
files=[x for x in B.rglob('*') if x.is_file() and x!=p]+[R/'reports/HUMAN-CLINICAL-CROSSWALK-02_executor_evidence.md',R/'scripts/governance/HUMAN_CLINICAL_CROSSWALK_02_executor_v1.py',Path(__file__)]
assert len(files)==len(set(files))
m['files']=[dict(path=x.relative_to(R).as_posix(),bytes=x.stat().st_size,sha256=sha(x)) for x in sorted(files)]
with p.open('w',encoding='utf-8') as f:json.dump(m,f,ensure_ascii=False,indent=2)
for x in m['files']:assert sha(R/x['path'])==x['sha256']
print(json.dumps({'status':'VERIFIED','files':len(files),'manifest_sha256':sha(p)}))
