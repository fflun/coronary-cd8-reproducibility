import hashlib,json,sys,shutil
from pathlib import Path
from datetime import datetime,timezone
root=Path(__file__).resolve().parents[2];run=root/'results/HUMAN_GSE159677_UP32_READINESS_01_v1'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
if sys.argv[1]=='pre':
    files=[root/'results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01/sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds',root/'reports/tasks/HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_executor_task_v1.md',root/'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',root/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4c.md',root/'STATUS.md']
    files+=list((root/'results/tables').glob('HUMAN-GSE159677-PAIRED-*_v1_*.csv'))
    records=[dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
    dest=run/'protected_inputs_pre.json';assert not dest.exists();dest.write_text(json.dumps(records,indent=2),encoding='utf-8')
    shutil.copy2(root/'PROJECT_CURRENT.md',run/'PROJECT_CURRENT.md.before')
    scope=dict(time=datetime.now(timezone.utc).isoformat(),authorized='UP32 membership, detection and overlap audit; freeze one future comparison only',programs={'memory8':'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(),'cytotoxic4':'PRF1 GZMB FGFBP2 GNLY'.split(),'effector_memory4':'GZMK CCL5 NKG7 GZMH'.split()},source_set="gsea_wgcna.rds geneSets[['UP-32']]",mapping_rule='exact unique symbol; missing NA, never zero; alias repair requires authoritative source before scoring',n_CD8=6450,program_scoring_authorized=False,comparison_authorized=False,resource='one local worker, one internal thread, estimated peak24GiB/budget28GiB; no simultaneous object reads; >30GiB current virtual headroom')
    (run/'audit_scope_freeze.json').write_text(json.dumps(scope,indent=2),encoding='utf-8')
    print('PRE',len(records))
else:
    records=json.loads((run/'protected_inputs_pre.json').read_text())
    for r in records:r['post_sha256']=sha(root/r['path']);r['unchanged']=r['post_sha256']==r['sha256']
    (run/'protected_inputs_post.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
    assert all(r['unchanged'] for r in records);print('POST PASS',len(records))
