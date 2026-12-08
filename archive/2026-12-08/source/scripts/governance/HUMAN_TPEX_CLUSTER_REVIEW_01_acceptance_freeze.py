"""Seal Controller PARTIAL acceptance only; no science, network, or RDS access."""
import datetime
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
OUT = ROOT / 'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_acceptance_freeze_v1.json'

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()

def main():
    assert not OUT.exists()
    manifest = json.loads((RUN/'manifest.json').read_text(encoding='utf-8'))
    assert sha(RUN/'manifest.json') == '0dad0bd98d10be224eacdae93af1d00c7b615603aa54c70eaf60d8523790a31c'
    for x in manifest['artifacts']:
        p = ROOT/x['path']
        assert p.stat().st_size == x['bytes'] and sha(p) == x['sha256']
    prior = json.loads((RUN/'logs/final_preservation_check.json').read_text(encoding='utf-8'))['checks']
    for x in prior:
        if x['path'] == 'STATUS.md':
            assert x['final_sha256'] == '6a0b12b9e36c75395bc6bcb978548383bf029a5cddef149691039538e15334fb'
            continue
        p = ROOT/x['path']
        assert p.stat().st_size == x['bytes'] and sha(p) == x['final_sha256']
    fixed = [
        'STATUS.md',
        'reports/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_acceptance_v1.md',
        'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_v1.md',
        'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_resume01_checkpoint_adoption_v1.md',
        'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json',
        'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_resume01_checkpoint_adoption_freeze_v1.json',
        'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_checks_v1.json',
        'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_final_checks_v1.json',
        'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_controller_check.py',
        'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_final_package_check.py',
        'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_acceptance_freeze.py',
    ]
    fixed += [(RUN/p).relative_to(ROOT).as_posix() for p in ['manifest.json','executor_evidence.md','final_phase_status.json','logs/final_preservation_check.json','logs/M2_interpretation_proposal_seal.json','tables/semantic_output_groups.csv']]
    bindings = [dict(path=p, bytes=(ROOT/p).stat().st_size, sha256=sha(ROOT/p)) for p in fixed]
    result = dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01', controller_verdict='PARTIAL ACCEPTED / CANONICAL READOUT BLOCKED', sealed_at=datetime.datetime.now(datetime.timezone.utc).isoformat(), artifact_bindings=bindings, executor_manifest_artifacts_verified=125, prior_preservation_live_verified_before_STATUS_update=151, unchanged_prior_files_reverified_after_STATUS_update=150, semantic_groups_verified=13, file_QA_rows_verified=107, CSV_shapes_and_rows_verified=47, controller_checks=[dict(n=130,failed=0),dict(n=210,failed=0)], checks_overlap=True, figure_QA=dict(inspected=2,redraw_required=False,color_vision_simulation='NOT_PERFORMED'), frozen_boundaries=dict(CD8=16323,clusters=11,candidate=127,supporting=473,membership_changed=False,target_identity='NOT_UPGRADED'), authorized_exceptions=dict(STATUS='Administrative prepend after execution preservation accepted; historical hash not rewritten'), current_phase_record='final_phase_status.json', proposed_next='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1', next_authorized=False, additional_RDS_read_authorized=False, executor_stopped=True, new_downstream_authorized=False)
    with OUT.open('x',encoding='utf-8') as f:
        json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps(dict(bindings=len(bindings),freeze_sha256=sha(OUT),status=result['controller_verdict'])))

if __name__ == '__main__':
    main()
