"""Archive QA output, protect scientific inputs, and seal finite-review deliverables."""
import subprocess
from gse260657_outside456_check01 import *

assert not (OUT/'output_manifest.csv').exists(), 'Already sealed; do not overwrite'
cmd=['C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/powershell/pwsh.exe','-NoProfile','-File',str(ROOT/'scripts/governance/gse260657_outside456_qa01.ps1')]
attempt=1
while (OUT/f'independent_qa.attempt{attempt:02}.stdout.txt').exists():attempt+=1
if (OUT/'independent_qa.stderr.txt').exists():
    log('technical_repair',cause='Unqualified powershell selected legacy shell with unavailable Get-FileHash module; original stderr retained.',repair='Use the already successful bundled PowerShell 7.6.5 executable explicitly; no scientific changes.')
proc=subprocess.run(cmd,cwd=ROOT,capture_output=True)
(OUT/f'independent_qa.attempt{attempt:02}.stdout.txt').write_bytes(proc.stdout)
(OUT/f'independent_qa.attempt{attempt:02}.stderr.txt').write_bytes(proc.stderr)
assert proc.returncode==0, proc.stderr.decode(errors='replace')
qa=json.loads(proc.stdout.decode('utf-8-sig'))
assert len(qa)==14 and all(r['pass'] for r in qa)
save(OUT/'independent_qa.json',dict(command=cmd[0:3]+['scripts/governance/gse260657_outside456_qa01.ps1'],exit_code=proc.returncode,checks=qa))
report=ROOT/'reports/HUMAN-GSE260657-OUTSIDE456-OMISSION-CHECK-01_completion_v1.md'
save(OUT/'administrative_update_receipt.json',dict(time=now(),
    before=[rec(OUT/(n+'.before')) for n in ['PROJECT_CURRENT.md','STATUS.md']],
    after=[rec(ROOT/n) for n in ['PROJECT_CURRENT.md','STATUS.md']],
    note='Authorized execution completion prepended to PROJECT_CURRENT and appended to STATUS. Administrative bytes changed; scientific inputs did not.'))
log('sealed',independent_qa_pass=14,report=report.relative_to(ROOT).as_posix(),status='STOPPED',new_analysis_authorized=False)
shutil.copyfile(OUT/'execution.jsonl',OUT/'execution.jsonl.sealed')
files=sorted(p for p in OUT.iterdir() if p.is_file())
files += [report,SCOPE,ROOT/'scripts/governance/gse260657_outside456_check01.py',ROOT/'scripts/governance/gse260657_outside456_closeout01.py',ROOT/'scripts/governance/gse260657_outside456_qa01.ps1',Path(__file__)]
writecsv(OUT/'output_manifest.csv',[rec(p) for p in files])
for r in rows(OUT/'output_manifest.csv'):
    p=ROOT/r['path']; assert sha(p)==r['sha256'] and p.stat().st_size==int(r['bytes'])
print(json.dumps(dict(manifest_rows=len(files),manifest_sha256=sha(OUT/'output_manifest.csv'),all_verified=True,qa_pass=14)))
