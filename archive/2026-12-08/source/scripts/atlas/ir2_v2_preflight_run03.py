"""IR2 v2 metadata/hash-only preflight. Never opens expression objects."""
import csv, hashlib, json, pathlib, subprocess, sys, datetime
B=pathlib.Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1')
A=B/'staging/IR2_v2_authority'
O=B/'results/A1_TR1_IR2_v2_run03'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows,fields=None):
    with (O/'tables'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
if O.exists():sys.exit('STOP: occupied output root; no overwrite')
jobs=subprocess.check_output(['ps','-eo','pid,comm,args'],text=True)
active=[x for x in jobs.splitlines() if len(x.split())>2 and x.split()[1] in ('R','Rscript') and ('IR2' in x or 'ir2' in x)]
if active:sys.exit('STOP: active IR2: '+str(active))
for d in ['tables','figures','objects','logs','report']:(O/d).mkdir(parents=True,exist_ok=True)
(O/'logs/preflight_process_snapshot.txt').write_text('\n'.join(active) or 'No Rscript IR2 process observed\n')
records=[]
def verify(p,n,h,role):
    ok=p.is_file(); size=p.stat().st_size if ok else None; got=sha(p) if ok else None
    records.append(dict(path=str(p),role=role,expected_bytes=n,bytes=size,expected_sha256=h,sha256=got,status='PASS' if ok and size==int(n) and got==h.lower() else 'FAIL'))
for r in read(A/'mouse_aorta_meta_atlas_IR2_amendment_manifest_v2.csv'):
    verify(A/pathlib.Path(r['path']).name,r['bytes'],r['sha256'],'authority')
im=B/'results/A1_TR1_IR1_v4/output_manifest.csv'
if sha(im)!='025b5912d58070886870b63d96c68233b73254eebea1bb958d327d8248edb624':sys.exit('IR1 canonical manifest conflict')
for manifest in [B/'results/tables/mouse_aorta_meta_atlas_A1_output_manifest.csv',B/'results/A1_TR1_v6/output_manifest.csv',im]:
    for r in read(manifest):verify(B/r['relative_path'],r['bytes'],r['sha256'],str(manifest.relative_to(B)))
for p in [im,B/'results/A1_TR1_v6/output_manifest.csv',B/'results/tables/mouse_aorta_meta_atlas_A1_output_manifest.csv']+list(A.iterdir()):
    if p.is_file():verify(p,p.stat().st_size,sha(p),'frozen_control_snapshot')
write('input_manifest.csv',records)
bad=[r for r in records if r['status']!='PASS']
if bad:
    (O/'TERMINAL_STATUS.txt').write_text('EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT\n')
    (O/'report/preflight_return.json').write_text(json.dumps(bad,indent=2))
    sys.exit('INPUT CONFLICT: '+json.dumps(bad))
x=read(B/'results/A1_TR1_IR1_v4/tables/cell_lineage_evidence_and_reviewed_decisions_ir1.csv')
assert len(x)==15593 and len({r['cell_key'] for r in x})==15593
units=read(B/'results/tables/mouse_aorta_meta_atlas_A1_biological_unit_summary.csv')
assert len(units)==29 and {(r['dataset'],r['biological_unit']) for r in units}=={(r['dataset'],r['biological_unit']) for r in x}
write('cell_universe_freeze.csv',[{k:r[k] for k in ['cell_key','dataset','source_barcode','biological_unit']} for r in x])
write('unit_registry_freeze.csv',units)
s70=[r for r in x if r['CD8_entry_reviewed_ir1']=='KEEP' and r['author_annotation_ir1']=='NKT/CD8 Tcm']
s9=[r for r in x if r['CD8_entry_reviewed_ir1']=='KEEP' and r['parent_cluster_CD8_support_ir1']=='FALSE' and r['author_CD8_support_ir1']=='FALSE']
write('targeted_70_keys.csv',s70);write('targeted_9_keys.csv',s9)
assert len(s70)==70 and len(s9)==9
print(json.dumps(dict(status='PREFLIGHT_PASS',files=len(records),cells=len(x),units=len(units),audit70=len(s70),audit9=len(s9),overlap=len({r['cell_key'] for r in s70}&{r['cell_key'] for r in s9}))))
(O/'logs/preflight_sealed.log').write_text(datetime.datetime.now().isoformat()+' PREFLIGHT_PASS; expression_object_read=FALSE\n')
