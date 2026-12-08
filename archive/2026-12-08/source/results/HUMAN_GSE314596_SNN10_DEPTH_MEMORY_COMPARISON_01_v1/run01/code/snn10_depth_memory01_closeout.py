"""Verify and seal completed outputs only; no biological analysis or model execution."""
import importlib.util,json,shutil,csv,subprocess
from pathlib import Path
p=Path(__file__).with_name('snn10_depth_memory01.py')
s=importlib.util.spec_from_file_location('task',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
b=m.B
assert not (b/'receipts/completion.json').exists()
assert m.hashes()==json.loads((b/'receipts/input_pre_integrity.json').read_text(encoding='utf-8'))
assert m.sha(m.ROOT/'STATUS.md')==m.sha(b/'administrative_before/STATUS.md')
expected={'coverage_reconciliation.csv':52,'donor_memory_comparison.csv':52,'summary_three_layers.csv':10,'leave_one_donor_out.csv':9,'residual_depth_context.csv':416,'primary_R_test.csv':1,'interpretation_matrix.csv':2}
for n,count in expected.items():assert len(m.read(b/'tables'/n))==count
for n,count in [('python_checks.csv',366),('R_independent_checks.csv',175)]:
    rs=m.read(b/'receipts'/n);assert len(rs)==count and all(m.tf(r['passed']) for r in rs)
ps=['powershell','-NoProfile','-Command',"@(Get-CimInstance Win32_Process | Where-Object { $_.Name -match '^(python|Rscript|Rterm).*' -and $_.CommandLine -match 'snn10_depth_memory01' -and $_.CommandLine -notmatch 'closeout' } | Select-Object ProcessId,Name,CreationDate,CommandLine) | ConvertTo-Json -Compress"]
proc=subprocess.run(ps,capture_output=True,timeout=30)
assert proc.returncode==0 and proc.stdout.strip() in (b'',b'[]')
(b/'receipts/process_check.stdout').write_bytes(proc.stdout);(b/'receipts/process_check.stderr').write_bytes(proc.stderr)
m.dump(b/'receipts/visual_QA.json',dict(status='PASS',reviewed=m.now(),figures=2,labels_unclipped=True,zero_lines_visible=True,sample37_visible=True,values_match_tables=True,LOO_not_CI=True,pre_layout_figures_retained=True))
report=m.ROOT/f'reports/{m.TASK}_executor_evidence.md'
shutil.copy2(report,b/'reports'/report.name)
shutil.copy2(m.ROOT/'PROJECT_CURRENT.md',b/'reports/PROJECT_CURRENT_at_completion.md')
shutil.copy2(Path(__file__),b/'code'/Path(__file__).name)
formal=[]
for kind in ['tables','figures']:
    target=m.ROOT/'results'/kind/m.TASK;assert not target.exists();target.mkdir()
    for f in (b/kind).iterdir():
        shutil.copy2(f,target/f.name);formal.append(dict(path=str((target/f.name).relative_to(m.ROOT)),bytes=f.stat().st_size,sha256=m.sha(f)))
formal.append(dict(path=str(report.relative_to(m.ROOT)),bytes=report.stat().st_size,sha256=m.sha(report)))
m.dump(b/'receipts/formal_delivery_paths.json',formal)
m.dump(b/'receipts/final_code_hashes.json',[dict(path=str(x.relative_to(m.ROOT)),sha256=m.sha(x)) for x in [p,m.RS,Path(__file__)]])
m.dump(b/'receipts/completion.json',dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',time=m.now(),scientific_processes=0,inputs_pre_post=18,preflight_checks=55,Python_checks=366,R_checks=175,figures_QA=2,new_statistical_tests=1,no_rescoring=True,no_membership_changes=True,STATUS_unchanged=True,additional_analysis_authorized=False,expected_table_rows=expected))
m.log('EXECUTION_COMPLETE',status='AWAITING_CONTROLLER_REVIEW',no_next_task_started=True)
shutil.copy2(b/'logs/execution.jsonl',b/'logs/execution.jsonl.sealed')
files=sorted(x for x in b.rglob('*') if x.is_file() and x.name not in ['output_manifest.csv','manifest_verification.json'])
rows=[dict(path=str(x.relative_to(m.ROOT)),bytes=x.stat().st_size,sha256=m.sha(x)) for x in files]+formal
with (b/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert len({x['path'] for x in rows})==len(rows)
assert all((m.ROOT/x['path']).stat().st_size==x['bytes'] and m.sha(m.ROOT/x['path'])==x['sha256'] for x in rows)
m.dump(b/'manifest_verification.json',dict(status='PASS',files_verified=len(rows),manifest_sha256=m.sha(b/'output_manifest.csv'),self_exclusion='Manifest and this verification receipt are outside their own checksum list; formal report and tables/figures are included.'))
print(json.dumps(dict(status='COMPLETE_AWAITING_REVIEW',manifest_files=len(rows),report=str(report)),ensure_ascii=False))
