"""Independent read-only ENV-IR2 evidence review; no connection or package install."""
from pathlib import Path, PurePosixPath, PureWindowsPath
import json, hashlib, tarfile, gzip, datetime

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
D=RUN/'env_ir2'
checks=[]
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def check(name,ok,detail=None): checks.append(dict(check=name,pass_=bool(ok),detail=detail))
def dcf(block):
    result={};key=None
    for line in block.splitlines():
        if line.startswith((' ','\t')) and key:result[key]+=' '+line.strip()
        elif ': ' in line:key,value=line.split(': ',1);result[key]=value
    return result
manifest=read(D/'output_manifest.json')['files']
check('output_manifest_32_unique',len(manifest)==32 and len({r['path'] for r in manifest})==32)
for r in manifest:
    p=D/r['path'];check('output_'+r['path'],p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
freeze=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_freeze_v1.json')
pre=read(D/'preflight/input_pre.json');post=read(D/'preflight/input_post.json')['checks']
check('exact_freeze_pre',pre==freeze)
check('202_pre_post_unique_coverage',len(post)==202 and len({r['path'] for r in post})==202 and {r['path'] for r in post}=={r['path'] for r in pre['inputs']})
postby={r['path']:r for r in post}
for r in pre['inputs']:
    p=Path(r['path']);q=postby[str(p)]
    check('input_'+str(p),q['unchanged'] and q['sha256']==r['sha256']==sha(p) and p.stat().st_size==r['bytes'])
index={}
for file in ['CRAN_PACKAGES.gz','Bioc3.22_PACKAGES.gz']:
    for block in gzip.decompress((RUN/'env_ir1/sources'/file).read_bytes()).decode().split('\n\n'):
        row=dcf(block)
        if 'Package' in row:index[row['Package']]=row
packages=read(D/'sources/package_manifest.json')
check('13_distinct_packages',len(packages)==13 and len({r['package'] for r in packages})==13)
package_results=[]
for r in packages:
    p=Path(r['path']);raw=p.read_bytes()
    with tarfile.open(p,'r:gz') as tf:
        desc=[m for m in tf.getmembers() if m.name.endswith('/DESCRIPTION') and m.name.count('/')==1]
        assert len(desc)==1
        actual=dcf(tf.extractfile(desc[0]).read().decode())
        for m in tf.getmembers():
            if m.isfile():tf.extractfile(m).read()
    origin=Path(r['original_path'])
    check('package_content_'+r['package'],hashlib.sha256(raw).hexdigest()==r['sha256']==sha(origin) and actual['Package']==r['package'] and actual['Version']==r['version'] and actual==r['description'])
    official=index.get(r['package'])
    md5_checked=official is not None and official['Version']==r['version']
    if md5_checked:check('official_MD5_'+r['package'],hashlib.md5(raw).hexdigest()==official['MD5sum'])
    package_results.append(dict(package=r['package'],version=r['version'],sha256=r['sha256'],official_index_match=md5_checked,original_preserved=True))
snap=D/'logs/ssh02/snapshot'
staged=read(snap/'preflight/staged_hashes.json')
paths=[]
for key,h in staged.items():
    normalized=PureWindowsPath(key).as_posix()
    candidate=PurePosixPath(normalized)
    check('safe_posix_key_'+normalized,not candidate.is_absolute() and '..' not in candidate.parts and '\\' not in normalized)
    local=(ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_audit.R') if normalized=='scripts/audit.R' else D/normalized
    check('staged_byte_match_'+normalized,sha(local)==h)
    paths.append(dict(original_transport_key=key,required_posix_key=normalized,sha256=h,malformed_key=key!=normalized,repair_applied=False))
check('14_malformed_15_total_transport_keys',len(paths)==15 and sum(r['malformed_key'] for r in paths)==14)
receipts=[read(D/f'logs/ssh0{i}/receipt.json') for i in [1,2,3]]
check('ssh_exits_and_bounded_cycle',[r['ssh_exit'] for r in receipts]==[255,0,255] and [r['attempt'] for r in receipts]==[1,2,3])
for i in [1,3]:check('explicit_MaxStartups_'+str(i),'Exceeded MaxStartups' in (D/f'logs/ssh0{i}/ssh_protocol.log').read_text())
check('auth_success_then_environment_audit_failure','Authenticated to' in (D/'logs/ssh02/ssh_protocol.log').read_text() and read(snap/'logs/audit_exit.json')['actual_exit']==1)
check('missing_path_parse_error','lexical error: invalid char in json text' in (snap/'logs/audit.stderr').read_text())
check('no_DAG_or_install_evidence',not (snap/'preflight/dependency_dag_audit.json').exists() and 'install.packages' not in (ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_audit.R').read_text())
check('old_workers_checked_exited',read(snap/'logs/audit_exit.json')['old_workers_exited'] and not read(snap/'logs/audit_exit.json')['duplicate_workers'])
check('no_science_outputs',not (RUN/'input/read_receipt.json').exists() and not (RUN/'mapping/author_predictions.csv').exists() and not (RUN/'implementation_and_input_lock.json').exists())
check('local_proposed_repair_only',not (D/'logs/ssh03/snapshot').exists() and read(D/'final_phase_status.json')['path_fix']=='PREPARED_NOT_EXECUTED')
result=dict(task='HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 verdict='TECHNICAL RETURN ACCEPTED / PATH ADAPTATION AND SSH ADMISSION BLOCKED / SCIENCE NOT STARTED',
 check_result='PASS' if all(c['pass_'] for c in checks) else 'NEEDS REVIEW',checks=checks,packages=package_results,path_diagnosis=paths,
 real_scientific_result='NOT_EXECUTED',RDS_reads_this_review=0,ssh_this_review=0,new_connection_authorized=False,
 inputs_unchanged_at_review=202,output_manifest_hash=sha(D/'output_manifest.json'))
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_checks_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(result=result['check_result'],checks=len(checks),failed=[c for c in checks if not c['pass_']],packages=len(packages),malformed_paths=14,output_sha256=sha(out)),ensure_ascii=False))
assert result['check_result']=='PASS'
