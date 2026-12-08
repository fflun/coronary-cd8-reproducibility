"""Seal completed QC deliverables; no expression read or scientific calculation."""
import json, hashlib, datetime, shutil, csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01'
RUN = ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
def read(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, x):
    with p.open('x', encoding='utf-8') as f: json.dump(x, f, ensure_ascii=False, indent=2, allow_nan=False)
def info(p): return {'path':str(p.relative_to(ROOT)), 'bytes':p.stat().st_size, 'sha256':sha(p)}

s = read(RUN/'summary/summary.json')
assert s['QA_pass'] == s['QA_checks'] == 169
assert s['layers']['core']['n'] == 3999
assert read(RUN/'remote_final/science_exit.json')['exit'] == 0
assert read(RUN/'delivery_verification.json')['file_count'] == 191
protected = read(RUN/'summary/input_post.json')['files']
assert all(x['unchanged'] for x in protected)
for x in protected:
    assert sha(ROOT/x['path']) == x['sha256'], x['path']
assert sha(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md') == 'c41e33892e48641031a8ee15e2536ff39e67f9440ccf15afeceea75e81d084d1'
assert sha(ROOT/'scripts/governance/gse309462_qc_entry01.py') == '3e1a94f02072cf67d4edd281e317add787ac70a64069bfc0fecfbc522b65320b'
now = datetime.datetime.now(datetime.timezone.utc).isoformat()
write(RUN/'visual_QA.json', {
 'time':now,'reviewer':'same executing assistant; not independent expert',
 'overview_figures_reviewed':['core_state_coverage','entry_and_depth','doublet_contact_sheet','quality_and_conditional_retention'],
 'sample_histograms_in_contact_sheet':12,'axes_legends_and_clipping':'READABLE',
 'scientific_caveats':['Sample4 weak separation; native call retained without retuning',
 'Higher-depth prior B-support cells show lower retention',
 'IQR is not confidence interval; no clinical tests']})
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    old=RUN/(name+'.before'); new=ROOT/name
    snapshot=RUN/(name+'.completion_snapshot')
    shutil.copyfile(new,snapshot)
    admin.append({'file':name,'before_sha256':sha(old),'after_sha256':sha(new),
      'changed':sha(old)!=sha(new),'role':'authorized administrative update; not scientific input drift'})
write(RUN/'administrative_transition.json',admin)
notebook={'cells':[
 {'cell_type':'markdown','metadata':{},'source':['# Completed GSE309462 QC review\n','Read-only companion to the executed scripts. No matrix, model or score is recomputed. Cells below are intentionally unexecuted in this notebook; actual execution evidence is in run01 logs.']},
 {'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':['import json\n','from pathlib import Path\n','run = Path.cwd()\n','assert (run / "summary/summary.json").exists(), "Open with run01 as working directory"\n','json.loads((run / "summary/summary.json").read_text(encoding="utf-8-sig"))']}
 ],'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},'nbformat':4,'nbformat_minor':5}
write(RUN/'method_review.ipynb',notebook)
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps({'time':now,'event':'DELIVERY_SEAL','science_rerun':False,
     'QA':169,'status':'COMPLETE / ENTRY PROPOSAL READY FOR CONTROLLER REVIEW / STOPPED'},ensure_ascii=False)+'\n')
shutil.copyfile(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
# Bulk transport containers are covered by transport receipts; only their redundant
# bytes are omitted from this file-level deliverable index.
files=[]
for p in RUN.rglob('*'):
    if not p.is_file(): continue
    if p == RUN/'staging_input.tar' or (p.parent.name=='ssh_delivery_fetch' and p.suffix=='.stdout'): continue
    files.append(p)
for folder in ['tables','figures']:
    files.extend((ROOT/'results'/folder).glob(TASK+'_*_v1.*'))
files.append(ROOT/f'reports/{TASK}_executor_evidence_v1.md')
files.extend((ROOT/'scripts/governance').glob('gse309462_qc_entry*.py'))
records=[info(p) for p in sorted(set(files))]
manifest={'task':TASK,'time':now,'status':s['status'],'files':records,
 'exclusions':['Self manifest and closeout receipt avoid self-hash cycle',
 'Redundant staging tar and fetched transport tar have separate transport checksum receipts'],
 'administrative_state':'Point-in-time completion snapshots included; live files may later change'}
write(RUN/'output_manifest.json',manifest)
for r in records:
    p=ROOT/r['path']; assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
write(RUN/'closeout_receipt.json',{'time':now,'files_verified':len(records),
 'manifest_sha256':sha(RUN/'output_manifest.json'),'protected_files_rechecked':len(protected),
 'model_rerun':False,'downstream_started':False,'status':'STOPPED / AWAITING CONTROLLER REVIEW'})
print(json.dumps({'files_verified':len(records),'protected_files':len(protected),'manifest_sha256':sha(RUN/'output_manifest.json')}))
