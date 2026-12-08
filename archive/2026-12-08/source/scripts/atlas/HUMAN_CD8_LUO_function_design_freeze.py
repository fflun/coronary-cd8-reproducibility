"""Seal the design and controller review; never launch scientific analysis."""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[2]
task = 'HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01'
run = root/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01'
review = root/'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_controller_review'
table = root/'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01'
target = root/f'reports/tasks/{task}_freeze_v1.json'
if target.exists():
    raise SystemExit('Freeze already exists. Do not overwrite.')
receipt = json.loads((review/'controller_readback.json').read_text(encoding='utf-8'))
assert receipt['status']=='PASS'

def record(p):
    p=Path(p)
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    try: name=str(p.relative_to(root))
    except ValueError: name=str(p)
    return {'path':name,'bytes':p.stat().st_size,'sha256':h.hexdigest()}

sources = [Path(r['path']) for r in json.loads((run/'input_post_integrity.json').read_text(encoding='utf-8')) if not r['administrative']]
sources += [root/'references/403007220014_罗仁飞_学位论文.pdf', run/'remote/cell_scores.csv', run/'config.json', run/'input_post_integrity.json', run/'completion.json', table/'output_manifest.csv', table/'program_gene_source_mapping.csv', table/'Luo_state_annotation_layer_v1.csv', table/'state_evidence_summary.csv',table/'source_sample_coverage.csv',table/'group_scores.csv',table/'sample_group_scores.csv',root/'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_executor_evidence.md']
sources = list(dict.fromkeys(sources))
taskbook=root/f'reports/tasks/{task}_executor_task.md'
acceptance=root/'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_controller_acceptance.md'
artifact_paths=[taskbook,acceptance,review/'controller_readback.json',review/'planned_contrast_counts.csv',root/'scripts/atlas/HUMAN_CD8_LUO_controller_acceptance.py',Path(__file__)]
payload={
 'task':task,'version':'v1','time_utc':datetime.now(timezone.utc).isoformat(),
 'status':'DESIGN_FROZEN_NOT_AUTHORIZED_FOR_EXECUTION',
 'parent_verdict':'ACCEPT_WITH_LIMITATIONS_CLOSED_AS_TRANSCRIPTIONAL_STATE_ANNOTATION',
 'taskbook':record(taskbook),'controller_acceptance':record(acceptance),
 'scientific_inputs':[record(p) for p in sources],
 'remote_expression':{'path':'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds','sha256':'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','verified_now':False,'authority':'sealed upstream pre/post receipts; recheck before authorized future execution'},
 'contrasts':receipt['planned_contrasts'],
 'scope':{'source':'GSE314596','cells':13330,'target_group':'SNN_WORK_10','target_cells':240,'frozen_atlas_cells':16323,'all_source_target_cells':245,'historical_candidate':127,'historical_supporting':473,'sample37':'retain','new_analysis_run_created':False,'server_connected':False},
 'methods':{'DE':'Seurat FindMarkers RNA data Wilcoxon','min_pct':0.1,'logfc_prefilter':0,'DE_selection':'native Bonferroni p_val_adj < 0.05 and abs(avg_log2FC) >= 0.25','enrichment':'clusterProfiler ORA; main contrast only; GO BP/CC/MF and KEGG hsa; up/down separately','enrichment_adjustment':'BH per direction x ontology/database','minGSSize':10,'maxGSSize':500,'seed':20261021,'new_scoring':False,'new_clustering':False,'new_disease_test':False,'max_workers':2,'inner_threads':1,'memory_GiB':8,'software_resource_freeze':'record actual validated versions and annotation snapshot before scientific run; no scope or threshold changes'},
 'artifacts':[record(p) for p in artifact_paths],
 'administrative_post':[record(root/'PROJECT_CURRENT.md'),record(root/'STATUS.md')],
 'notes':'Historical taskbook, executor package, results and STATUS preserved. PROJECT_CURRENT intentionally updated. No raw object loaded and no model executed. The freeze file itself is excluded from its own hash.'
}
target.write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'taskbook':payload['taskbook'],'freeze':record(target),'input_files':len(sources),'status':payload['status']},ensure_ascii=False,indent=2))
