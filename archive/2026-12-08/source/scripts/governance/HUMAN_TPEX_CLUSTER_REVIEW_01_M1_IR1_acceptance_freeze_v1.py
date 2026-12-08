"""Administrative acceptance binding after preserved execution; no analysis or SSH."""
import hashlib,json,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def record(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def main():
    out=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_acceptance_freeze_v1.json'
    assert not out.exists()
    c1=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_checks_v1.json'
    c2=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_final_checks_v1.json'
    a,b=load(c1),load(c2);assert a['failed']==b['failed']==0
    assert sha(RUN/'manifest.json')==b['manifest_sha256']=='543aa7af37ffe85b98f46d78c2bb3950a69bef8b8a1199125d53f42702583cff'
    assert sha(RUN/'executor_evidence.md')==b['report_sha256']
    files=[ROOT/'STATUS.md',ROOT/'reports/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_acceptance_v1.md',ROOT/'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_executor_task_v1.md',ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_input_freeze_v1.json',c1,c2,RUN/'manifest.json',RUN/'executor_evidence.md',RUN/'final_phase_status.json',RUN/'logs/final_input_preservation.json',RUN/'tables/cluster_interpretation_proposed.csv',RUN/'tables/legacy_membership_crosswalk.csv',ROOT/'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_controller_checks_v1.py',ROOT/'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_controller_final_checks_v1.py',Path(__file__).resolve()]
    value=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',frozen_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),controller_verdict='PASS / CANONICAL READOUT REPAIR COMPLETE',combined_parent_verdict='PASS WITH DESCRIPTIVE LIMITATIONS / CLOSED FOR AUTHORIZED SCOPE',target_identity='NOT UPGRADED',frozen_science_unchanged=dict(CD8=16323,clusters=11,candidate=127,supporting=473),canonical_requested_genes=93,canonical_present_genes=91,absent_features=['CXCL13','TRAV1-2'],HVG_n=3000,representative_comparable_pass=108,representative_historical_unavailable=12,additional_readRDS_actual=1,additional_analysis_authorized=False,executor_thread='01a03e7a-e3f0-74a3-8091-640df910f5b5',executor_observed_state='COMPLETED / IDLE',execution_STATUS_sha256=b['execution_STATUS_sha256'],current_STATUS_sha256=sha(ROOT/'STATUS.md'),status_change='Controller administrative closeout only after 189 execution inputs verified; old freezes and pre/post records not rewritten',artifact_bindings=[record(p) for p in files])
    with out.open('x',encoding='utf-8') as f:json.dump(value,f,ensure_ascii=False,indent=2)
    reread=load(out)
    assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in reread['artifact_bindings'])
    print(json.dumps(dict(freeze=str(out),sha256=sha(out),artifact_bindings=len(files),report=record(files[1]),current_STATUS_sha256=value['current_STATUS_sha256']),ensure_ascii=False))
if __name__=='__main__':main()
