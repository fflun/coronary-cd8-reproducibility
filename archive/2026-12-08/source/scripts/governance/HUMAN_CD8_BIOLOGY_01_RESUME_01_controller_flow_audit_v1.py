"""Read-only local control-flow review; no SSH, RDS, R or biological computation.

New audit artifacts only. A mocked timeout tests the unexecuted transport error
path; generated remote source is parsed, never sent to a remote interpreter.
"""
from pathlib import Path
import ast
import contextlib
import datetime
import hashlib
import importlib.util
import io
import json
import subprocess
import sys
import tempfile
from unittest.mock import patch

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
PRE = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight'
OUT = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_controller_flow_review01'


def digest(path):
    path = Path(path)
    assert path.suffix.lower() != '.rds', 'RDS reads forbidden in this review'
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def verify(records, base):
    found = []
    seen = set()
    for row in records:
        name = row['path'].replace('\\', '/')
        p = (base / name).resolve()
        assert p.is_relative_to(base.resolve()) and name not in seen
        seen.add(name)
        found.append(dict(path=name, bytes_match=p.stat().st_size == row['bytes'],
                          sha256_match=digest(p) == row['sha256']))
    assert all(x['bytes_match'] and x['sha256_match'] for x in found)
    return found


def load_module(path):
    spec = importlib.util.spec_from_file_location('flow_review_transport', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    assert not OUT.exists(), 'Preserve existing audit output'
    inputs = read_json(ROOT / 'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01_authorization_freeze_v1.json')
    seal = read_json(PRE / 'return_seal.json')
    returned = read_json(PRE / 'return_manifest.json')
    before = dict(authority=verify(inputs['inputs'], ROOT),
                  return_manifest=verify(returned, ROOT),
                  seal=verify([seal['manifest']], ROOT),
                  staged_science=verify(read_json(ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json'),
                                       ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs'))
    receipts = read_json(PRE / 'authorization_input_pre_post.json')
    assert len(receipts) == 18 and all(x['unchanged'] and x['sha256'] == x['post_sha256'] == digest(ROOT/x['path']) for x in receipts)
    codepaths = sorted((ROOT / 'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_run05_*.py'))
    syntax = []
    for p in codepaths:
        ast.parse(p.read_text(encoding='utf-8'), filename=str(p))
        syntax.append(dict(path=p.relative_to(ROOT).as_posix(), parse='PASS', sha256=digest(p)))
    transport_path = ROOT / 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_transport_v1.py'
    mod = load_module(transport_path)
    captured = {}

    class ProbeStop(Exception):
        pass

    def capture_only(code, label, timeout=60):
        captured['source'] = code
        captured['label'] = label
        captured['timeout'] = timeout
        raise ProbeStop

    with patch.object(mod, 'ssh', capture_only):
        try:
            mod.stage_preflight()
        except ProbeStop:
            pass
    remote_tree = ast.parse(captured['source'])
    payload = next(ast.literal_eval(n.value) for n in remote_tree.body
                   if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) and n.targets[0].id == 'FILES')
    staged_paths = [x['path'] for x in payload]
    assert len(staged_paths) == len(set(staged_paths))
    # No subprocess is run here. Mocked timeout preserves only synthetic bytes.
    with tempfile.TemporaryDirectory(prefix='human_controller_flow_probe_') as td:
        with patch.object(mod, 'PRE', Path(td)), patch.object(mod.subprocess, 'run',
              side_effect=subprocess.TimeoutExpired(['MOCK_ONLY'], 1, output=b'MOCK partial stdout', stderr=b'MOCK partial stderr')):
            raised = False
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    mod.ssh('MOCK_NOT_TRANSMITTED', 'mock_timeout', 1)
                except subprocess.TimeoutExpired:
                    raised = True
            timeout_probe = dict(exception_propagated=raised,
                                 files_written=sorted(p.name for p in Path(td).iterdir()),
                                 network_calls=0, scope='synthetic timeout path only')
    assert timeout_probe['exception_propagated'] and timeout_probe['files_written'] == []
    # Revalidate untouched evidence after all local probes.
    after = dict(authority=verify(inputs['inputs'], ROOT), return_manifest=verify(returned, ROOT))
    result = dict(
        review='HUMAN-CD8-BIOLOGY-01-RESUME-01 controller end-to-end flow review',
        utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='LOCAL_CONTROL_FLOW_REVIEW_COMPLETE / TRANSPORT_HOLD / ADOPTION_NOT_COMPLETE',
        network_calls=0, RDS_reads=0, R_invocations=0, main_analysis_invocations=0,
        control_and_evidence_integrity=before, integrity_after=after,
        executor_control_pre_post_records=len(receipts), python_parse=syntax,
        generated_remote_source=dict(parse='PASS', transmitted=False, staged_paths=staged_paths,
                                     external_timeout_seconds=captured['timeout']),
        mocked_timeout_probe=timeout_probe,
        local_run05_exists=(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05').exists(),
        implementation_lock_exists=(PRE/'implementation_lock.json').exists(),
        preflight_pass_exists=(PRE/'preflight_pass.json').exists(),
        remote_stage_state='UNKNOWN_NO_NEW_REMOTE_PROBE',
        conclusion='Return is execution/transport only, not scientific FAIL; specific connector completion required before resumption.')
    OUT.mkdir()
    with (OUT/'controller_checks.json').open('x', encoding='utf-8') as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps(dict(status=result['status'], returned_artifacts=len(returned),
                         current_control_inputs=len(inputs['inputs']), local_staged_science_inputs=49,
                         python_files_parsed=len(syntax), mocked_timeout_receipt_missing=True,
                         RDS_reads=0, network_calls=0, audit=str(OUT/'controller_checks.json')), ensure_ascii=False))


if __name__ == '__main__':
    main()
