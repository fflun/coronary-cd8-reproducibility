"""Controller authorization freeze; no analysis, RDS reads or server access."""
from pathlib import Path
import json
import hashlib
from datetime import datetime, timezone

root = Path(__file__).resolve().parents[2]
dest = root / 'results/tables/HUMAN-SCRUBLET-RESTORE-01_task_freeze_v1.json'
assert not dest.exists()
task = 'reports/tasks/HUMAN-SCRUBLET-RESTORE-01_executor_task_v1.md'
provenance = json.loads((root / 'reports/reviews/HUMAN-SCRUBLET-PROVENANCE-01_checks.json').read_text(encoding='utf-8'))
paths = {r['path'] for r in provenance['inputs_pre'].values()}
paths.update({task, 'AGENTS.md', 'reports/reviews/HUMAN-SCRUBLET-PROVENANCE-01.md',
    'reports/reviews/HUMAN-SCRUBLET-PROVENANCE-01_checks.json',
    'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md',
    'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R',
    'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_core_v1.R',
    'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_summary_v1.R',
    'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables/atlas_CD8_state01_cell_program_scores.csv',
    'reports/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_v1.md',
    'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_executor_evidence_v1.md',
    'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_interpretation_addendum_v1.md',
    'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/evidence_package_manifest.json',
    'results/tables/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_freeze_v1.json',
})
parent = root / 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'
for folder in ('tables', 'figures'):
    paths.update(str(p.relative_to(root)).replace('\\', '/') for p in (parent / folder).iterdir() if p.is_file())
paths.add('results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/descriptive_companion.md')
files = []
for rel in sorted(paths):
    p = root / rel
    assert p.is_file() and p.suffix.lower() != '.rds', rel
    files.append({'path': rel, 'bytes': p.stat().st_size, 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()})
source = next(r for r in files if r['path'] == 'results/tables/atlas_CD8_only_provisional_v1_metadata.csv')
assert source['sha256'] == '98c824abad3530d949186204fb28e254499c0e4dce9f7bb232a70f6e78ff3427'
tb = next(r for r in files if r['path'] == task)
out = {'task_id': 'HUMAN-SCRUBLET-RESTORE-01', 'status': 'AUTHORIZED / DESIGN FROZEN / EXECUTION NOT STARTED',
       'frozen_at_utc': datetime.now(timezone.utc).isoformat(), 'taskbook': tb,
       'authorized_executor_thread': '01a03e7a-e3f0-74a3-8091-640df910f5b5',
       'source_authorization_thread': '01a08a08-526e-70d1-b7ea-88036c3bc9eb',
       'output_root': 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run01',
       'local_workers': 1, 'internal_threads': 1, 'memory_budget_gib': 4,
       'SSH_authorized_now': False, 'RDS_reads_authorized': 0, 'Scrublet_runs_authorized': 0,
       'boundary': {'CD8': 16323, 'candidate': 127, 'supporting': 473, 'primary': 126, 'unmatched': 1, 'reference': 630, 'strata': 60},
       'only_recomputed_view': 'GSE314596_scrublet_le_0_2', 'inputs': files,
       'preservation': 'All listed files are read-only during execution, including STATUS and prior taskbook/scripts.'}
with dest.open('x', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(json.dumps({'taskbook': tb, 'freeze_path': str(dest), 'freeze_sha256': hashlib.sha256(dest.read_bytes()).hexdigest(), 'n_inputs': len(files)}, ensure_ascii=False, indent=2))
