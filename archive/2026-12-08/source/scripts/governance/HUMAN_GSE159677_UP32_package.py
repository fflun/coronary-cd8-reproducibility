"""Freeze existing audit and future design, no scientific scoring."""
import csv,json,hashlib,shutil
from pathlib import Path
from datetime import datetime,timezone
root=Path(__file__).resolve().parents[2];run=root/'results/HUMAN_GSE159677_UP32_READINESS_01_v1';tab=root/'results/tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def rec(p):return dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=sha(p))
task=root/'reports/tasks/HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01_executor_task_v1.md'
paths=[run/'fixed_CD8_program_counts.csv',run/'UP32_source_members.csv',run/'sources/gsea_wgcna.rds',run/'sources/genes.rds']
paths += [tab/('HUMAN-GSE159677-UP32-READINESS-01_v1_'+x+'.csv') for x in ('UP32_canonical_gene_freeze','program_gene_freeze','alias_mapping','program_overlap','program_measurability')]
paths += [tab/('HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_'+x+'.csv') for x in ('cell_memory_scores','depth_ranges','sensitivity_patient','tissue_summary','paired_primary')]
paths += [root/'reports/tasks/HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_executor_task_v1.md',root/'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md']
freeze=dict(time=datetime.now(timezone.utc).isoformat(),task='HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01',status='DESIGN FROZEN / NOT STARTED / EXECUTION NOT YET AUTHORIZED',taskbook=rec(task),inputs=[rec(p) for p in paths],primary_gene_count=246,nonoverlap_gene_count=236,old_source_records=250,execution_authorized=False,scientific_result_known=False)
(run/'task_freeze_record.json').write_text(json.dumps(freeze,indent=2),encoding='utf-8')
admin=dict(before=rec(run/'PROJECT_CURRENT.md.before'),after=rec(root/'PROJECT_CURRENT.md'),STATUS_unchanged=True)
(run/'administrative_update.json').write_text(json.dumps(admin,indent=2),encoding='utf-8')
notes=dict(time=datetime.now(timezone.utc).isoformat(),scientific_scoring=False,paired_comparison=False,scope='gene membership/mapping/detection/overlap and design only',technical_repairs=['DOSE str printing error bypassed by base stored attributes; no enrichment method run','NCBI NA uid query preserved; repaired valid query and bounded individual identifier lookup','expected same Gene10507 SEMA4D duplicate preserved in source and deduplicated in adapted gene weights'],source_object_reads=2,second_read_reason='verified aliases absent from initial minimal extraction',native_R_locale_warnings='startup warnings retained; script LC_CTYPE UTF8 successful',old_scientific_outputs_changed=False)
(run/'completion_receipt.json').write_text(json.dumps(notes,indent=2),encoding='utf-8')
for name in ('source_fetch.jsonl','detection.jsonl','alias_detection.jsonl'):
    shutil.copy2(run/name,run/(name+'.sealed'))
report=root/'reports/HUMAN-GSE159677-UP32-READINESS-01_completion_v1.md'
files=[p for p in run.rglob('*') if p.is_file() and p.name not in ('output_manifest.csv','package_QA.json')]
files+=list(tab.glob('HUMAN-GSE159677-UP32-READINESS-01_v1_*.csv'))+list((root/'scripts/governance').glob('HUMAN_GSE159677_UP32*.*'))+[task,report]
rows=[]
for p in sorted(set(files)):
    r=rec(p)
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f:r['data_rows']=max(0,sum(1 for _ in csv.reader(f))-1)
    else:r['data_rows']='NA'
    rows.append(r)
manifest=run/'output_manifest.csv'
with manifest.open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','data_rows']);w.writeheader();w.writerows(rows)
assert all(rec(root/r['path'])['sha256']==r['sha256'] for r in rows)
qa=dict(status='PASS',manifest_files=len(rows),all_bytes_hashes_rechecked=True,manifest_sha256=sha(manifest),taskbook_sha256=sha(task),freeze_record_sha256=sha(run/'task_freeze_record.json'),no_scoring=True,no_comparison=True)
(run/'package_QA.json').write_text(json.dumps(qa,indent=2),encoding='utf-8')
print(json.dumps(qa,indent=2))
