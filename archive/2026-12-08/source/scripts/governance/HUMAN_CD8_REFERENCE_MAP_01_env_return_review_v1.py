"""Controller audit of the stopped ENV-IR1 package. No network or RDS loading."""
from pathlib import Path
import hashlib,json,datetime,tarfile,io
ROOT=Path(__file__).resolve().parents[2]
run=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
ir=run/'env_ir1'
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def check(name,passed,detail=None):checks.append({'check':name,'pass':bool(passed),'detail':detail})
manifest=load(ir/'output_manifest.json')
check('manifest_sha',sha(ir/'output_manifest.json')=='d92658b7b3a499cf8a775aca04eb76bed8acb0b9110f22329ea2ca7d355f8dc4')
for row in manifest['files']:
    p=(ir/row['path']).resolve()
    check('artifact_'+row['path'],p.is_relative_to(ir.resolve()) and p.is_file() and p.stat().st_size==row['bytes'] and sha(p)==row['sha256'])
check('manifest_unique',len(manifest['files'])==len({r['path'] for r in manifest['files']})==38)
post=load(ir/'preflight/input_post.json')['inputs']
frozen=load(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_input_freeze_v1.json')['inputs']
for row in post:
    p=Path(row['path'])
    check('input_'+p.name,row['unchanged'] and row['sha256']==row['expected_sha256']==sha(p) and row['bytes']==p.stat().st_size)
check('all_160_frozen_inputs_covered',{r['path'] for r in frozen}<={r['path'] for r in post})
dl=load(ir/'sources/download_manifest.json')
verified=[];unresolved=[]
for row in dl['rows']:
    check('transport_budget_'+row['package'],len(row['attempts'])<=2 and all(a['elapsed']<=121 for a in row['attempts']))
    if row['status']=='VERIFIED':
        p=Path(row['path']);b=p.read_bytes()
        check('official_checksum_'+row['package'],len(b)==row['bytes'] and sha(p)==row['sha256'] and hashlib.md5(b).hexdigest()==row['md5']==row['index_entry']['MD5sum'])
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tf:
            members=[m for m in tf.getmembers() if m.name.count('/')==1 and m.name.endswith('/DESCRIPTION')]
            text=tf.extractfile(members[0]).read().decode()
        check('package_version_'+row['package'],f"Package: {row['package']}" in text and f"Version: {row['version']}" in text)
        verified.append(row['package'])
    else:
        check('unresolved_two_actual_errors_'+row['package'],len(row['attempts'])==2 and all(a['exit']!=0 for a in row['attempts']))
        unresolved.append(row['package'])
check('bounded_fetch_elapsed',dl['elapsed']<=600 and dl['max_workers']==2)
check('precise_blockers',set(unresolved)=={'SparseArray','DelayedArray','Biobase'})
phase=load(ir/'final_phase_status.json')
check('science_not_started',phase['status']=='PARTIAL / ENVIRONMENT BLOCKED / SCIENCE NOT STARTED' and phase['ssh_attempts']==0 and phase['query_RDS_reads']==0 and phase['reference_RDS_reads']==0 and phase['mapping_started'] is False and phase['environment_install_started'] is False)
exitrec=load(run/'logs/transport_followup01/snapshot/logs/pipeline_exit.json')
error=load(run/'logs/transport_followup01/snapshot/logs/pipeline_error.json')
check('real_environment_exit',exitrec['pid']==2180576 and exitrec['exit']==1 and exitrec['actual_exit_observed'] and error['phase']=='environment' and not exitrec['resource_violation'])
for row in load(ir/'script_manifest.json'):
    check('script_'+Path(row['path']).name,sha(Path(row['path']))==row['sha256'] and Path(row['path']).stat().st_size==row['bytes'])
result={'task':'HUMAN-CD8-REFERENCE-MAP-01','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'review_scope':'Bounded technical return only; no scientific mapping acceptance',
        'artifacts':len(manifest['files']),'input_records':len(post),'unique_input_paths':len({r['path'] for r in post}),
        'verified_packages':verified,'unresolved_packages':unresolved,'checks':checks,
        'result':'RETURN ACCEPTED / ENVIRONMENT BLOCKED / SCIENCE NOT STARTED' if all(c['pass'] for c in checks) else 'NEEDS REVIEW',
        'report_corrections':['R.utils was fetched anew after cached MD5 mismatch; not a successful cache reuse.','input_post.json is under env_ir1/preflight, not env_ir1 root.']}
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_environment_return_controller_checks_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
assert all(c['pass'] for c in checks)
