"""Verify transport integrity and package existing results; no scientific computation."""
import csv,json,shutil
from pathlib import Path
import HUMAN_GSE253903_C1_reference_composition_transport_v1 as c

R=c.RUN;ROOT=c.t.ROOT;P=c.P;A=R/'remote/analysis'
mf=json.loads((R/'remote_output_manifest.json').read_text(encoding='utf-8'))
verified=[]
for x in mf['artifacts']:
    p=R/'remote'/x['path']
    assert p.stat().st_size==x['bytes'] and c.t.sha(p)==x['sha256'],x['path']
    verified.append(dict(path=x['path'],bytes_match=True,sha256_match=True))
assert len(verified)==47 and all(not x['task_process_running'] for x in mf['processes'])
assert not mf['new_RDS_files']
qa=json.loads((R/'independent_numeric_validation_v2.json').read_text(encoding='utf-8'))
assert qa['status']=='PASS_INDEPENDENT_ARITHMETIC_AND_KEY_CHECKS'
rec=json.loads((A/'receipt.json').read_text(encoding='utf-8'))
assert rec['models_run']=='U_primary' and not rec['S_depth_evaluable']
formal=[]
def copy(src,dest):
    dest.parent.mkdir(exist_ok=True,parents=True)
    if dest.exists():assert c.t.sha(dest)==c.t.sha(src),'Do not overwrite changed formal output'
    else:shutil.copy2(src,dest)
    formal.append(dest)
for src in sorted((A/'tables').iterdir()):
    ext=''.join(src.suffixes);stem=src.name[:-len(ext)]
    copy(src,ROOT/'results/tables'/f'{P}_{stem}_v1{ext}')
for src in sorted((A/'models/U_primary').iterdir()):
    if src.suffix in ['.json','.csv']:copy(src,ROOT/'results/tables'/f'{P}_U_primary_{src.stem}_v1{src.suffix}')
for src in sorted((A/'figures').glob('*.png')):copy(src,ROOT/'results/figures'/f'{P}_{src.stem}_v1.png')
copy(A/'depth_gate_receipt.json',ROOT/'results/tables'/f'{P}_depth_gate_receipt_v1.json')
rep=ROOT/'reports'/f'{P}_executor_evidence_v1.md';assert rep.exists();formal.append(rep)
repairs=json.loads((R/'implementation_repairs.json').read_text(encoding='utf-8'))
c.t.log('LOCAL_PACKAGING_COMPLETE',remote_artifacts_verified=len(verified),independent_checks=qa['checks_n'],formal_artifacts=len(formal),models_run=rec['models_run'],status='EXECUTION_COMPLETE_DEPTH_LIMITED_AWAITING_CONTROLLER_REVIEW',repairs=repairs['repairs'])
log=ROOT/'logs'/f'{P}.log';sealed=ROOT/'logs'/f'{P}.log.sealed'
assert not log.exists() and not sealed.exists()
with log.open('x',encoding='utf-8') as out:
    out.write((R/'execution.jsonl').read_text(encoding='utf-8'))
    for stage in ['M0_startup_override_failed','M0','analysis']:
        for n in ['run.stdout','run.stderr']:
            p=R/'remote'/stage/n
            if p.exists():out.write('\n### '+stage+'/'+n+'\n'+p.read_text(encoding='utf-8',errors='replace'))
shutil.copy2(log,sealed);formal.extend([log,sealed])
receipt=dict(status='DELIVERY_COMPLETE_AWAITING_CONTROLLER_REVIEW',remote_verification=verified,remote_files_verified=len(verified),input_pre_post_n=len(mf['inputs']),source_sha256=mf['source_post_sha256'],new_RDS_files=[],processes=mf['processes'],independent_checks=qa['checks_n'],visual_QA=dict(figures=2,status='MANUALLY_VIEWED_NO_CLIPPING_OR_LABEL_FAILURE'),log_and_sealed_same=c.t.sha(log)==c.t.sha(sealed),STATUS_unchanged=c.t.sha(ROOT/'STATUS.md')==c.t.sha(R/'STATUS.md.start_snapshot'),scientific_status='DEPTH_LIMITED',optional_diagnostic='common_NB_dispersion NOT_RECORDED; no fit rerun')
c.t.save(R/'delivery_receipt.json',receipt)
manifest=[]
paths=set(formal)|{p for p in R.rglob('*') if p.is_file() and p.suffix not in ['.pyc']}
paths|={p for p in (ROOT/'scripts/atlas').glob('HUMAN_GSE253903_C1_reference_composition_*') if p.is_file()}
for p in sorted(paths):manifest.append(dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=c.t.sha(p)))
dest=ROOT/'results/tables'/f'{P}_output_manifest_v1.json'
c.t.save(dest,dict(task=P,status=receipt['status'],scientific_status='DEPTH_LIMITED',manifest_self_excluded=True,artifacts=manifest))
print(json.dumps(dict(status=receipt['status'],scientific_status='DEPTH_LIMITED',remote_files=len(verified),manifest_artifacts=len(manifest),formal_artifacts=len(formal),report=str(rep),manifest=str(dest)),ensure_ascii=False,indent=2))
