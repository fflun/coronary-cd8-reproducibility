"""Finalize portable report copies; never alter source science."""
from pathlib import Path
import hashlib, json, zipfile, os, datetime
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
OUT=ROOT/'reports/handoffs/PROJECT-FULL-GROK-REVIEW-20261001_v1'
def sha(b): return hashlib.sha256(b).hexdigest()
def file_sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def save(n,v): (OUT/n).write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
old_receipts=json.loads((OUT/'archive_receipts.json').read_text(encoding='utf-8'))
save('packaging_before_final_preface_receipts.json',old_receipts)
inventory=json.loads((OUT/'file_inventory.json').read_text(encoding='utf-8'))
by_arc={r['archive_path']:r for r in inventory if 'archive_path' in r}
handoff=[p for p in OUT.iterdir() if p.is_file() and (p.name[:2].isdigit() or p.name in ['file_inventory.json','document_index.json','phase_ledger.json','handoff_coverage.json','privacy_and_scope_exclusions.json'])]
receipts=[]
for old in old_receipts:
    target=OUT/old['file']; tmp=OUT/(target.name+'.packaging_tmp')
    if tmp.exists(): raise RuntimeError('Unexpected prior temporary')
    source_entries=0
    with zipfile.ZipFile(target) as zin,zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=5,allowZip64=True) as zout:
        for p in handoff: zout.write(p,p.name)
        for n in zin.namelist():
            if not n.startswith('evidence/'):continue
            b=zin.read(n); r=by_arc[n]
            assert sha(b)==r['sha256'] and len(b)==r['bytes'],n
            zout.writestr(n,b);source_entries+=1
    with zipfile.ZipFile(tmp) as z:
        assert z.testzip() is None
        assert len(z.namelist())==len(set(z.namelist()))
        for p in handoff: assert z.read(p.name)==p.read_bytes(),p.name
    os.replace(tmp,target) # Only this turn's generated package; never original research.
    receipts.append({'file':target.name,'bytes':target.stat().st_size,'sha256':file_sha(target),'source_entries':source_entries,'handoff_entries':len(handoff),'source_hashes_verified_during_repackage':True,'full_crc_readback':True,'current_handoff_bytes_verified':True})
    print('Final package verified:',target.name,flush=True)

# Convenient small reading package, in addition to the full two-volume evidence set.
core=OUT/'Grok_先读_人类核心审查包.zip'
if core.exists():raise RuntimeError('Core package exists')
selected=[]
for r in inventory:
    if 'archive_path' not in r:continue
    p=r['path']; n=Path(p).name
    include=(p.startswith('reports/HUMAN') and n.endswith('.md'))
    include |= (p.startswith('reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01') and n.endswith(('.md','.json')))
    include |= (p.startswith('results/tables/HUMAN-') and n.endswith(('.csv','.json')) and r['bytes']<=262144)
    include |= n in {'ORCHESTRATOR-MAINLINE-DECISION-01.md','MA-ID-TPEX-COMPETE-01-IR1_controller_acceptance_v1.md','MOUSE-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md','revision_v6_stemlike664_freeze.md'}
    if include:selected.append(r)
with zipfile.ZipFile(core,'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
    for p in handoff:z.write(p,p.name)
    for r in selected:
        b=(ROOT/r['path']).read_bytes();assert sha(b)==r['sha256'],r['path']
        z.writestr(r['archive_path'],b)
    z.writestr('CORE_PACKAGE_SCOPE.md','This is a convenient subset. Full documents are in package A and detailed evidence in B. Missing from this subset does not mean nonexistent. See file_inventory.json.\n')
with zipfile.ZipFile(core) as z:
    assert z.testzip() is None
    for r in selected:assert sha(z.read(r['archive_path']))==r['sha256']
receipts.insert(0,{'file':core.name,'bytes':core.stat().st_size,'sha256':file_sha(core),'source_entries':len(selected),'handoff_entries':len(handoff),'all_source_entries_readback_verified':True,'role':'Convenience subset; A+B provide full included evidence'})
save('archive_receipts.json',receipts)
verification=json.loads((OUT/'delivery_verification.json').read_text(encoding='utf-8'))
verification['archives']=receipts
verification['finalized_at']=datetime.datetime.now().astimezone().isoformat()
verification['current_handoff_in_all_archives']=True
for r in verification['protected_files']:
    r['post_sha256']=file_sha(ROOT/r['path']);r['same']=r['packaging_snapshot_sha256']==r['post_sha256'];assert r['same']
save('delivery_verification.json',verification)
print(json.dumps(receipts,ensure_ascii=False,indent=2))
