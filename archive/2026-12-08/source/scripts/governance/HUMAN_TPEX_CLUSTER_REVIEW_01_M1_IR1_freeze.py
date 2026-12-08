"""Freeze the explicitly authorized bounded repair; no SSH, RDS or calculations."""
import datetime
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
PARENT=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
OUT=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_input_freeze_v1.json'
TASK=ROOT/'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_executor_task_v1.md'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rec(p):return dict(path=str(p.resolve()),relative_path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def main():
    assert not OUT.exists()
    prior=read(ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json')
    accepted_path=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_acceptance_freeze_v1.json'
    assert sha(accepted_path)=='1eac244a5c6cc42d56e9f4d5a7bd09562ea9be1e27c0e6bbdfb9fe3590641712'
    paths={TASK.resolve()}
    def verify_add(x):
        p=ROOT/x['path']
        assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p)
        paths.add(p.resolve())
    for x in prior['inputs']:
        if x.get('relative_path')=='STATUS.md':continue
        verify_add(x)
    accepted=read(accepted_path)
    for x in accepted['artifact_bindings']:
        if x['path']=='STATUS.md':continue
        verify_add(x)
    assert sha(PARENT/'manifest.json')=='0dad0bd98d10be224eacdae93af1d00c7b615603aa54c70eaf60d8523790a31c'
    parent=read(PARENT/'manifest.json')
    for x in parent['artifacts']:verify_add(x)
    for p in [ROOT/'STATUS.md',ROOT/'AGENTS.md',accepted_path,ROOT/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md',Path(__file__).resolve()]:paths.add(p)
    config=read(PARENT/'input_config.json')
    assert len(config['fixed_genes'])==len(set(config['fixed_genes']))==93 and len(config['pairs'])==8
    obj=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',frozen_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='AUTHORIZED / AWAITING EXECUTOR START',authorization='User explicit extra single canonical read after complete synthetic interface preflight, relayed by original coordination thread 01a08a08-526e-70d1-b7ea-88036c3bc9eb; complete repair or specific blocker',controller_thread='019fae29-d509-7622-93ed-00d8a1163e1c',executor_thread='01a03e7a-e3f0-74a3-8091-640df910f5b5',taskbook=rec(TASK),inputs=[rec(p) for p in sorted(paths)],fixed_genes=config['fixed_genes'],pairs=config['pairs'],remote_canonical=dict(path='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',bytes=212601105,md5='43e1d7f3fd37b75de44a2062cea99570',sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',additional_readRDS_authorized=1,third_project_read_authorized=False),run=dict(local=str(ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'),remote='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'),resources=dict(max_workers=2,internal_threads=1,CPU=2,max_process_tree_memory_bytes=8589934592,reader_workers=1),parent_preservation=dict(parent_artifacts=len(parent['artifacts']),all_verified=True,previous_STATUS_hashes='Historical administrative timepoints; current STATUS independently bound in inputs; do not rewrite old freeze'),identity_upgrade_authorized=False,new_science_scope_authorized=False)
    with OUT.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
    print(json.dumps(dict(taskbook=rec(TASK),input_count=len(obj['inputs']),freeze_sha256=sha(OUT)),ensure_ascii=False))
if __name__=='__main__':main()
