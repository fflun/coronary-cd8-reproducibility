"""Adopt completed M0 checkpoints after explicit recovery01 path authorization.
No old calculation is restarted. Synthetic interfaces precede checkpoint adoption.
"""
import os,json,hashlib,tempfile,csv,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
PARENT=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
OLD=PARENT/'resume01';RUN=PARENT/'recovery01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,o):
    with p.open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
def unit_check(current,historical):return 'NOT_EVALUABLE_UNKNOWN_WORKING_UNIT' if current is None else 'PASS' if current==historical else 'RETURN'
def main():
    assert not RUN.exists(),'Existing recovery01: query only, no restart'
    auth=ROOT/'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_M0_recovery01_authorization_v1.md'
    fr=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_M0_recovery01_freeze_v1.json'
    assert sha(auth)=='d69c7358c8e92df67f255f88a1e527152c471e9b5de595983952c75b7cb47d7d'
    assert sha(fr)=='646a8831fe82bfe2fc94f1ff9861e753ef8e501c31a754a84a6c9a6e620a9813'
    f=json.loads(fr.read_text(encoding='utf-8'));orig=json.loads((ROOT/f['original_input_freeze']['relative_path']).read_text(encoding='utf-8'))
    controls=orig['inputs']+f['parent_artifacts']+[f['parent_manifest'],f['authorization'],f['original_input_freeze'],f['controller_note'],f['script']]
    pre={}
    for row in controls:
        p=ROOT/row['relative_path'];assert p.stat().st_size==row['bytes'] and sha(p)==row['sha256']
        pre[p.relative_to(ROOT).as_posix()]=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
    # Entire already-produced resume01 is frozen as historical checkpoints, no new writes there.
    for p in [*OLD.rglob('*'),fr,Path(__file__).resolve(),ROOT/'scripts/atlas/HUMAN_TPEX_CLUSTER_REVIEW_01_resume_m0.py',ROOT/'scripts/atlas/HUMAN_TPEX_CLUSTER_REVIEW_01_transport.py']:
        if p.is_file():pre[p.relative_to(ROOT).as_posix()]=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
    tests=[dict(test='known_equal',passed=unit_check('u1','u1')=='PASS'),dict(test='known_conflict',passed=unit_check('u1','u2')=='RETURN'),dict(test='unknown_retained',passed=unit_check(None,'source_sample')=='NOT_EVALUABLE_UNKNOWN_WORKING_UNIT')]
    with tempfile.TemporaryDirectory(prefix='human_cluster_interface_') as td:
        p=Path(td)/'old.txt';p.write_text('preserve',encoding='utf-8');h=sha(p)
        try:
            with p.open('x'):pass
            blocked=False
        except FileExistsError:blocked=True
        tests.append(dict(test='exclusive_create_blocks_duplicate',passed=blocked and sha(p)==h))
        tests.append(dict(test='existing_success_reused_by_hash',passed=p.read_text()=='preserve' and sha(p)==h))
    files=['tables/key_and_version_QC.csv','tables/unit_semantics_coverage.csv','tables/descriptive_anchor.csv','tables/old_annotation_to_reviewed_overlay.csv','canonical/expected_barcodes_clusters.csv','isolation/legacy_membership_preservation_only.csv','input_config.json']
    planned=files+['logs/start_receipt.json','input_manifest.json','tables/recovery_interface_tests.csv','logs/checkpoint_adoption.json','phase_status.json']
    assert len(planned)==len(set(planned)) and all((RUN/p).resolve().is_relative_to(RUN.resolve()) and not (RUN/p).exists() for p in planned)
    with (OLD/'tables/descriptive_anchor.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    names=set(rows[0]);assert len(rows)==16323 and len({r['barcode'] for r in rows})==16323 and len({r['cluster'] for r in rows})==11
    assert not any('candidate' in n.lower() or 'supporting' in n.lower() or 'working_class' in n.lower() for n in names)
    assert {'barcode','cluster','dataset','working_unit_id'}<=names
    with (OLD/'tables/key_and_version_QC.csv').open(encoding='utf-8-sig',newline='') as f:assert all(r['passed']=='True' for r in csv.DictReader(f))
    tests.append(dict(test='real_16323_join_and_membership_isolation',passed=True));assert all(t['passed'] for t in tests)
    for d in ['logs','tables','canonical','existing_scores','figures','isolation']:(RUN/d).mkdir(parents=True,exist_ok=False)
    save(RUN/'logs/start_receipt.json',dict(pid=os.getpid(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),script=__file__,sha256=sha(__file__),mode='ADOPT_COMPLETED_M0_NO_RECOMPUTATION'))
    save(RUN/'input_manifest.json',dict(inputs=list(pre.values()),read_paths=list(pre),planned_create_paths=planned,recovery_permission=str(auth)))
    adopted=[]
    for rel in files:
        p=OLD/rel
        with (RUN/rel).open('xb') as out:out.write(p.read_bytes())
        assert sha(p)==sha(RUN/rel);adopted.append(dict(source=p.relative_to(ROOT).as_posix(),destination=rel,sha256=sha(p)))
    with (RUN/'tables/recovery_interface_tests.csv').open('x',encoding='utf-8',newline='') as out:
        w=csv.DictWriter(out,fieldnames=tests[0]);w.writeheader();w.writerows(tests)
    save(RUN/'logs/checkpoint_adoption.json',dict(adopted=adopted,SSH_preflight_reused=str(OLD/'logs/remote_preflight_result.json'),readRDS=0,resume01_writes_after_authorization=0))
    save(RUN/'phase_status.json',dict(M0='COMPLETE_ADOPTED_AFTER_INTERFACE_TESTS',M1='NOT_STARTED',M2='NOT_STARTED',M3='NOT_STARTED',M4='NOT_STARTED'))
    print(json.dumps(dict(M0='COMPLETE',pid=os.getpid(),interface_tests=len(tests),adopted_checkpoints=len(adopted),run=str(RUN))))
if __name__=='__main__':main()
