"""Final delivery integrity; no R/Seurat deserialization or new science."""
from pathlib import Path
import csv, json, hashlib, datetime

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
csv.field_size_limit(16 * 1024 * 1024)
checks = []

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()

def js(p):
    return json.loads(p.read_text(encoding='utf-8'))

def ck(name, ok, observed=None):
    checks.append(dict(check=name, passed=bool(ok), observed=observed))

manifest = js(RUN / 'output_manifest.json')
items = manifest['artifacts']
paths = {Path(x['path']).resolve() for x in items}
expected = {p.resolve() for p in RUN.rglob('*') if p.is_file() and p.name not in ('output_manifest.json', 'terminal_verification.json')}
expected |= {p.resolve() for p in (ROOT / 'scripts/atlas').glob('HUMAN_CD8_STATE_REFERENCE_01*') if p.suffix in ('.py', '.R')}
ck('manifest_unique_exact_scope', len(items) == len(paths) and paths == expected, {'n': len(items), 'missing': [str(p) for p in expected-paths], 'extra': [str(p) for p in paths-expected]})
csv_count = 0
for x in items:
    p = Path(x['path'])
    ck('output_hash_bytes:' + str(p.relative_to(ROOT)), p.stat().st_size == x['bytes'] and sha(p) == x['sha256'])
    if p.suffix == '.csv':
        csv_count += 1
        with p.open(encoding='utf-8-sig', newline='') as f:
            it = csv.reader(f)
            header = next(it)
            rows = 0
            rectangular = True
            for r in it:
                rows += 1
                rectangular &= len(r) == len(header)
        ck('CSV_shape:' + str(p.relative_to(ROOT)), rectangular and rows == x['rows'] and len(header) == x['columns'])
required = set(manifest['required_artifacts']) | {
    'tables/reference_source_study_audit.csv', 'tables/reference_accession_study_links.csv',
    'tables/reference_space_coverage.csv', 'tables/implementation_revision_ledger.csv',
    'logs/transport03/snapshot/body/sessionInfo.txt', 'logs/transport03/snapshot/body/body_receipt.json',
    'logs/transport03/snapshot/body/reference_public_metadata.csv',
    'logs/transport03/snapshot/body/reference_features.csv',
    'logs/transport03/snapshot/body/reference_variable_features.csv',
    'logs/transport03/snapshot/body/reference_commands_dput.txt',
    'supplemental_input_integrity.json'}
ck('task_required_artifacts_present_and_manifested', all((RUN/p).resolve() in paths for p in required), len(required))
pre = js(RUN / 'input_pre.json')['inputs']
post = {x['path']: x for x in js(RUN / 'input_post.json')['inputs']}
ck('53_prepost_same_keys', len(pre) == len(post) == 53 and {x['path'] for x in pre} == set(post))
for x in pre:
    p = Path(x['path'])
    z = post[x['path']]
    ck('frozen_prepost_current:' + str(p), (x['sha256'], x['bytes']) == (z['sha256'], z['bytes']) == (sha(p), p.stat().st_size))
extra = js(RUN / 'supplemental_input_integrity.json')
extr_post = {x['path']: x for x in extra['post_observations']}
ck('supplemental_observation_keys', len(extra['pre_observations']) == len(extr_post) and set(extr_post) == {x['path'] for x in extra['pre_observations']})
for x in extra['pre_observations']:
    p = Path(x['path'])
    z = extr_post[x['path']]
    ck('supplemental_preservation:' + p.name, (x['sha256'], x['bytes']) == (z['sha256'], z['bytes']) == (sha(p), p.stat().st_size))

term = js(RUN / 'terminal_verification.json')
ck('terminal_manifest_hash', term['manifest_sha256'] == sha(RUN/'output_manifest.json') == '8b0b5d5bd6aeeb5b4518f13d263c5ca3d75cdfb70dc6b5578601e643dc7321b8')
ck('terminal_independent_hash', sha(RUN/'terminal_verification.json') == '3566b21b9f1f9cb090bfaa480cbd0474e87ff16e7cb9e1717cb965de60bdb69b')
phase = js(RUN / 'final_phase_status_v2.json')
actual_exit = js(RUN / 'logs/packaging_recovery01/actual_child_exit.json')
ck('real_packaging_exit_and_stop', actual_exit['exit'] == phase['parent_observed_child_exit'] == term['child_exit'] == 0 and phase['stop'] and term['stop'])
ck('no_new_recovery_analysis', phase['project_RDS_reads'] == phase['recovery_RDS_reads'] == phase['recovery_SSH'] == 0 and phase['reference_RDS_reads_total'] == 1 and not phase['analysis_rerun'] and not phase['identity_upgraded'])
ck('historical_failed_status_preserved_not_authoritative', (RUN/'final_phase_status.json').exists() and (RUN/'logs/seal_failure_chain_review.md').exists() and 'prewritten' in phase['supersedes'])
body = js(RUN/'logs/transport03/snapshot/body/body_receipt.json')
ck('body_real_read_and_scope', body['validity'] is True and body['reference_reads'] == 1 and body['project_reads'] == 0 and not body['object_resaved'] and not body['query_projection'])
receipt = js(RUN/'sources/local_download_attempt1.json')
ref = ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'
ck('external_reference_current_bytes_sha', ref.stat().st_size == 257797783 and sha(ref) == '03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99')
with (RUN/'tables/QC.csv').open(encoding='utf-8-sig', newline='') as f:
    q = list(csv.DictReader(f))
ck('executor_QC_413', len(q) == 413 and all(x['pass_check'] == 'True' for x in q))
semantic = js(ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_semantic_checks_v2.json')
initial = js(ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_prechecks_v1.json')
ck('reuse_scoped_controller_checks', len(semantic['checks']) == 23 and not semantic['failures'] and len(initial['checks']) == 67 and not initial['failures'])
out = dict(task='HUMAN-CD8-STATE-REFERENCE-01', created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), artifact_count=len(items), csv_count=csv_count, frozen_inputs=len(pre), supplemental_observations=len(extr_post), checks=checks, failures=[x for x in checks if not x['passed']], project_RDS_reads=0, reference_deserializations=0, query_mapping=False, note='Includes overlapping technical checks, not independent biological evidence count. Root STATUS verified before Controller administrative acceptance; historical execution hashes must not be rewritten.')
dest = ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_final_checks_v1.json'
with dest.open('x', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(json.dumps({k: out[k] for k in ['artifact_count','csv_count','frozen_inputs','supplemental_observations','failures']}, ensure_ascii=False))
print('controller_checks', len(checks))
if out['failures']:
    raise SystemExit(1)
