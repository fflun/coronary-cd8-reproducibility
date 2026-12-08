import json,hashlib,shutil,base64,csv
from pathlib import Path
from HUMAN_CD8_LUO_transport import ROOT,RUN,request
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
RUN.mkdir(parents=True,exist_ok=True)
inputs=RUN/'inputs';inputs.mkdir(exist_ok=False)
base=Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output')
sources={'metadata.csv':base/'annotation_v2/working_cell_annotations_v2.csv','umap.csv':base/'markers_resume_v2/umap_reused_coordinates.csv','old_group_annotations.csv':base/'annotation_v2/working_group_annotations_v2.csv','markers_new_snn.csv':base/'markers_resume_v2/markers_new_snn.csv','PROJECT_CURRENT_before.md':ROOT/'PROJECT_CURRENT.md','STATUS_before.md':ROOT/'STATUS.md','plan.md':ROOT/'reports/HUMAN-CD8-LUO-METHOD-REPLICATION-REVIEW-01/最小复现执行计划.md','plan_freeze.json':ROOT/'reports/HUMAN-CD8-LUO-METHOD-REPLICATION-REVIEW-01/plan_freeze_v1.json'}
records=[]
for n,p in sources.items():
 shutil.copy2(p,inputs/n);records.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p),copy=n,administrative=n.startswith(('PROJECT','STATUS'))))
(RUN/'input_manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
cfg=dict(task='HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01',expression_path='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',expression_sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',programs={
 'stem_related':['TCF7','SELL','IL7R','CCR7'],
 'cytotoxic':['PRF1','GZMB','GZMK','TIGIT','IFNG','NKG7'],
 'exhaustion':['HAVCR2','LAG3','PDCD1','CTLA4','TIGIT','CD160','TOX'],
 'proliferation':['AURKA','BUB1','CCNB1','CCND1','CCNE1','DEK','E2F1','FEN1','FOXM1','H2AFZ','HMGB2','MCM2','MCM3','MCM4','MCM5','MCM6','MKI67','MYBL2','PCNA','PLK1','TOP2A','TYMS','ZWINT']},
 panel=['PTPRC','CD3D','CD3E','CD3G','CD8A','CD8B','TCF7','CCR7','CD44','SELL','IL7R','NKG7','PRF1','GZMB','GZMK','IFNG','CCL5','PDCD1','TIGIT','CTLA4','LAG3','HAVCR2','TOX'],
 implementation=dict(UCell='2.14.0',maxRank=1500,w_neg=1,ties_method='average',missing_genes='skip',chunk_size=100,workers=2,inner_threads=1,seed=20261021,assay='RNA',layer='counts',memory_budget_GiB=8),
 interpretation='Descriptive group annotation, not per-cell target calling. Parameter values not reported in thesis are explicitly study implementation. Missing genes reported, not protein-negative. No p-values, clustering, threshold sweep or disease comparison.')
(RUN/'config.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
files={'config.json':RUN/'config.json','metadata.csv':inputs/'metadata.csv','run.R':ROOT/'scripts/atlas/HUMAN_CD8_LUO_run.R'}
payload='FILES='+repr({n:base64.b64encode(p.read_bytes()).decode() for n,p in files.items()})+'\n'+r'''
import os,socket,json,base64,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server'
run=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01')
assert not run.exists(),'Existing run; do not overwrite'
run.mkdir(parents=True)
for n,b in FILES.items():(run/n).write_bytes(base64.b64decode(b))
p=subprocess.run(['/usr/local/bin/Rscript',str(run/'run.R'),'preflight',str(run)],capture_output=True,text=True,timeout=90)
(run/'preflight_stdout.log').write_text(p.stdout);(run/'preflight_stderr.log').write_text(p.stderr)
print(json.dumps(dict(exit=p.returncode,out=p.stdout,err=p.stderr,files={n:(run/n).read_text() for n in ['preflight.json','UCell_stat_source.txt'] if (run/n).exists()})))
'''
out=request('preflight01',payload,120);(RUN/'preflight_result.json').write_bytes(out);print(out.decode())
