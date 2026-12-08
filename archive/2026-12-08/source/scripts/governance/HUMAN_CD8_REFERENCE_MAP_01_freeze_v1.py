"""Freeze only the newly authorized mapping task; never execute science or SSH."""
from pathlib import Path
import datetime
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-CD8-REFERENCE-MAP-01'
prior = ROOT / 'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
review = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
source = ROOT / 'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1'
out = ROOT / f'results/tables/{TASK}_input_freeze_v1.json'

def record(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return {'path': str(path), 'bytes': path.stat().st_size,
            'sha256': digest.hexdigest(), 'mode': 'read_only'}

assert not out.exists(), 'Preserve an existing freeze; do not overwrite.'
manifest = prior / 'output_manifest.json'
assert record(manifest)['sha256'] == '8b0b5d5bd6aeeb5b4518f13d263c5ca3d75cdfb70dc6b5578601e643dc7321b8'
old = json.loads(manifest.read_text(encoding='utf-8-sig'))['artifacts']
assert len(old) == 131
paths = [ROOT/'AGENTS.md', ROOT/'STATUS.md', Path(__file__),
         ROOT/f'reports/tasks/{TASK}_executor_task_v1.md',
         ROOT/'reports/HUMAN-CD8-STATE-REFERENCE-01_controller_acceptance_v1.md',
         ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_acceptance_freeze_v1.json',
         ROOT/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md', manifest,
         Path('C:/Users/CYZ20/Documents/Codex/2026-09-10/realtime-voice-chat-2/outputs/人体映射_作者输出对齐_v1.md')]
for entry in old:
    item = record(entry['path'])
    assert item['bytes'] == entry['bytes'] and item['sha256'] == entry['sha256'], entry['path']
    paths.append(Path(entry['path']))
for rel in ['tables/descriptive_anchor.csv','canonical/expected_barcodes_clusters.csv',
            'tables/existing_program_cluster_distributions.csv',
            'tables/existing_program_unit_distributions.csv','tables/source_concentration.csv']:
    paths.append(review/'resume01'/rel)
for rel in ['tables/legacy_membership_crosswalk.csv','summaries/canonical_cluster_summary.csv',
            'summaries/canonical_unit_cluster_summary.csv',
            'tables/unknown_unit_source_coverage.csv',
            'interface_revision02/staging/remote/I1/bundle/RNA_feature_catalog.csv',
            'interface_revision02/staging/remote/I1/bundle/HVG_full_list.csv',
            'interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz',
            'interface_revision02/staging/remote/I1/bundle/original_commands_dput.txt',
            'interface_revision02/staging/remote/I1/bundle/assay_metadata.json',
            'interface_revision02/staging/remote/I1/bundle/canonical_manifest.json']:
    paths.append(review/'m1_ir1'/rel)
for name in ['source_manifest.json','carmonalab_ProjecTILs__R__main.R',
             'carmonalab_ProjecTILs__R__rotations.R','carmonalab_ProjecTILs__DESCRIPTION']:
    paths.append(source/name)
paths.append(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
paths = list(dict.fromkeys(paths))
records = [record(p) for p in paths]
task_record = next(r for r in records if r['path'].endswith(f'{TASK}_executor_task_v1.md'))
document = {
    'task': TASK, 'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'status': 'AUTHORIZED / AWAITING EXECUTOR START', 'taskbook': task_record,
    'inputs': records, 'parent_artifacts_checked': len(old),
    'author_code_pin': 'carmonalab/ProjecTILs@1159e1778820180fd0233bbfc0d7f296e35bd25f',
    'expected_remote_expression_objects': [
        {'role':'query', 'path':'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',
         'bytes':212601105, 'md5':'43e1d7f3fd37b75de44a2062cea99570',
         'sha256':'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'},
        {'role':'reference', 'path':'/home/data/t130627/coronary_Tcell/atlas/data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds',
         'local_path':str(ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'),
         'bytes':257797783, 'md5':'524d9a554241f18ad3bb976c88c6a179',
         'sha256':'03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99'}],
    'object_verification_note':'Expected hashes inherited from accepted records; Executor verifies actual source before read. Controller did not deserialize RDS or connect SSH.',
    'frozen_boundaries': {'human_cd8':16323, 'clusters':11, 'candidate':127, 'supporting':473,
                          'candidate_reselection':False, 'original_annotation_mutation':False,
                          'mouse_or_C1_authorized':False, 'disease_authorized':False},
    'mapping_authorized':True, 'required_complete_query':True,
    'project_RDS_read_permission':'Once if no hash-traceable complete RNA cache; read-only, preserve checkpoints',
    'prediction_prerequisite':'M0 unique official same-gene name audit and toy output equivalence; lock implementation, input and resolved dependencies before prediction',
    'seed':20260911, 'joint_query_cells':16323,
    'resources':{'cpu_total_max':4, 'mapping_ncores':1, 'internal_threads':1,
                 'memory_bytes_max':17179869184, 'independent_metadata_or_plot_workers_max':2},
    'executor_thread':'01a03e7a-e3f0-74a3-8091-640df910f5b5',
    'controller_thread':'019fae29-d509-7622-93ed-00d8a1163e1c',
    'historical_STATUS_policy':'Current STATUS is a new administrative authorization; old acceptance-time STATUS hashes remain historical and are not rewritten.',
    'terminal_requirement':'Actual 16323-row mapping, figures and interpretation or concrete evidenced blocker; not a plan-only/start-only response.'}
with out.open('x', encoding='utf-8', newline='\n') as stream:
    json.dump(document, stream, ensure_ascii=False, indent=2)
    stream.write('\n')
assert all(record(r['path']) == r for r in records)
print(json.dumps({'taskbook':task_record,'freeze':record(out),'inputs':len(records),
                  'parent_manifest_verified':len(old)}, ensure_ascii=False))
