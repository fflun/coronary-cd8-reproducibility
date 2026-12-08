"""Controller authorization and resource amendment; does not execute science."""
from pathlib import Path
import json,hashlib,datetime
R=Path(__file__).resolve().parents[2]
out=R/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01_authorization_freeze_v1.json'
assert not out.exists()
def record(s):
 p=R/s;assert p.suffix.lower()!='.rds' and p.is_file(),s
 return dict(path=s,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
paths=[
 'AGENTS.md','STATUS.md',
 'reports/tasks/HUMAN-CD8-BIOLOGY-01-RESUME-01_executor_task_v1.md',
 'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md',
 'results/tables/HUMAN-CD8-BIOLOGY-01_input_manifest_v1.json',
 'results/tables/HUMAN-CD8-BIOLOGY-01_program_freeze_v1.json',
 'reports/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_controller_acceptance_v1.md',
 'results/tables/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_acceptance_freeze_v1.json',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_e2e_candidate_v1.R',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1.py',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1.py',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_render_v1.py',
 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_required_outputs_v1.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01/logs/remote_invocation_contract.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01/logs/output_manifest.json',
 'scripts/governance/HUMAN_CD8_BIOLOGY_01_RESUME_01_freeze.py']
records=[record(s) for s in paths]
ix={x['path']:x for x in records}
assert ix['reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md']['sha256']=='2a3b4e9d650c4824bd546b8f495157a786df25bdd9c5996d6519b654cc4f8962'
assert ix['scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R']['sha256']=='0afa0894c8e8113d1f35fd5ba6f977b6fd1400899461015b331b49930cd1b270'
assert ix['scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1.py']['sha256']=='a3e54bb5d017da9ab264eb65bac6cbd21277fdf3b09d54d15919848f32020e11'
obj=dict(task_id='HUMAN-CD8-BIOLOGY-01-RESUME-01',parent_task='HUMAN-CD8-BIOLOGY-01',
 status='CONTROLLER_AUTHORIZED_REAL_RESUME_AFTER_BOUNDED_ADOPTION_PREFLIGHT',
 utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 authorization_source_thread='01a08a08-526e-70d1-b7ea-88036c3bc9eb',
 executor_thread='01a03e7a-e3f0-74a3-8091-640df910f5b5',
 taskbook=ix[paths[2]],inputs=records,
 science_allowed=True,scope='ORIGINAL_FROZEN_HUMAN_ONLY',mouse_allowed=False,
 resource_amendment=dict(workers=4,internal_threads=1,heavy_compute_cpu_budget=4,
  aggregate_memory_limit_bytes=16*1024**3,nested_parallelism=False,serial_fallback=False,
  random_seed_if_library_needs_one=1101601,actual_worker_trace_required=True),
 live_readonly_resource_probe=dict(epoch=1789023216.876055,host='staru06-server',uid=1280,
  affinity_cpus=256,logical_cpus=256,loadavg=[56.337890625,53.578125,51.98681640625],
  memory_bytes=dict(MemTotal=2151328575488,MemAvailable=1203838193664,SwapTotal=8589930496,SwapFree=0),
  related_processes=[],run05_exists=False,root_exists=True,Rscript_exists=True,
  RDS_read=False,source='Controller live SSH python metadata-only probe'),
 remote_root='/home/data/t130627/coronary_Tcell/atlas',
 preparation_output='results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight',
 real_output='results/HUMAN_CD8_BIOLOGY_01_v1/run05',
 maximum_targeted_postnumeric_retry='run05_retry01',
 required_preconditions=['exact_environment','frozen_scientific_inputs','bounded_API_adoption',
  'parallel_serial_toy_equivalence','implementation_lock_before_values','no_duplicate_run','resource_headroom'],
 frozen_membership=dict(CD8=16323,clusters=11,candidate=127,supporting=473,primary=126,
  unmatched=1,reference=630,exact_strata=60),
 authoritative_RDS=dict(path='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',
  bytes=212601105,md5='43e1d7f3fd37b75de44a2062cea99570',
  sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',
  current_controller_read=False),
 status_transition=dict(prior_administrative_sha256='44710521f655caafda4d1bc3158919e43c7bc1dc3cd5bc38a911b06a5da167df',
  authorized_current=ix['STATUS.md'],historical_staged_STATUS_untouched=True,
  rule='Do not rewrite old science snapshot or historical pre/post; only current root administration is updated'),
 final_scientific_acceptance='AWAITING_REAL_RESULTS_AND_CONTROLLER_REVIEW')
with out.open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps(dict(taskbook=obj['taskbook'],freeze=record(out.relative_to(R).as_posix()),STATUS=ix['STATUS.md']),ensure_ascii=False,indent=2))
