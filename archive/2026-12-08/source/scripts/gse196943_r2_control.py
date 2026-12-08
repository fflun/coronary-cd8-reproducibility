import sys,json,shutil,hashlib,importlib.util,base64,csv,gzip
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];B=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R2'
s=importlib.util.spec_from_file_location('transport',ROOT/'scripts/atlas/HUMAN_GSE253903_feasibility_transport.py');t=importlib.util.module_from_spec(s);s.loader.exec_module(t)
t.RUN=D;t.REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if sys.argv[1]=='init':
 D.mkdir(exist_ok=False)
 for n in ['inputs','code','reports','tables','figures','receipts','administrative_before']:(D/n).mkdir()
 for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,D/'administrative_before'/n)
 with (B/'R1/tables/atlas_exact_join.csv').open(encoding='utf-8') as f:rows=[x for x in csv.DictReader(f) if x['join_status']=='EXACT_UNIQUE_KEY_DONOR_TISSUE']
 rows.sort(key=lambda x:int(x['original_column_1based']))
 fields=['original_column_1based','original_barcode','patient','cell_type_level1','cell_type_level2','assay','known_Wirka_shared_expression']
 with gzip.open(D/'inputs/published_members.csv.gz','wt',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
 cfg=dict(task='HUMAN-CD8-GSE196943-VALIDATION-01',phase='R2',authorization='User explicitly 启动 after explanation of finite reannotation; no formal IFN validation authorized',scope='Published exact kept-set as QC starting point, original GEO counts, within-cohort lineage and memory annotation evidence; frozen AB preparation only after entry is resolved',cells_context=21991,cells_atlas_CD8_candidate=9380,patients=10,source_counts='/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943/GSE196943_counts_matrix.txt',counts_sha256='3135ce081fda8328cc0539b1b423082ac2dac19aaf3fa00ca252714728d1ba02',source_gene_count=23858,source_cell_count=26352,counts_input='ALL_ORIGINAL_GENES_NO_NEW_CELL_QC_NO_DECONTX',normalization='log1p(10000*counts/full_gene_cell_UMI)',Harmony=False,Harmony_reason='Single-study reannotation; donor/chemistry/biological variation confounded, no independently verified technical batch suitable for correction. Primary PCA preserves variation; report donor/chemistry concentration without claiming batch removal. No per-cell batch.',context=dict(hvg=3000,PC=30,k=20,resolution=.4),CD8_candidate=dict(hvg=2500,PC=30,k=20,resolution=.4,sensitivity_resolutions=[.2,.6]),clustering='Seurat Louvain algorithm1 n.start10 n.iter10 seed20261019; same SNN with prune1/15; no selection between resolutions',UMAP='uwot cosine,neighbors30,min.dist.3,seed20261019; visualization only',annotation='Evidence review after marker tables; no hard-coded cluster IDs or old13 gates; individual zero-expression never purification',marker_ranking='Reuse PhaseB descriptive mean-log-expression difference and detection; no hypothesis test',no_IFN_marker_panel=True,no_DoubletFinder=True,no_new_classifier=True,no_edgeR=True,no_GSEA=True,workers_total=2,internal_threads=1,CPU_total=2,memory_budget_GiB=16,resource_reason='Sequential parsing/embedding to avoid duplicate loads; 2 isolated workers only independent cluster summaries',AB_entry='Full accepted conventional CD8 cell-weighted ddof1 baseline; per-patient all-entry type7 quantiles, not memory-subset quantiles; source functions must remain unchanged',AB_reference='Pre-AB evidence-supported naive/Tcm-like memory cluster(s); A+B vs C+U in same fixed reference background',minimum_candidate=5,minimum_reference=10,minimum_pairs=6,minimum_df=5)
 (D/'inputs/CONFIG.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
 sources=['scripts/revision_v4/10_integrate_unified.R','scripts/revision_v4/12_annotate_unified.R','scripts/revision_v4/13_cd8_stem_unified.R','scripts/atlas/HUMAN_GSE253903_phaseB_analysis.R','scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py','results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json']
 records=[]
 for rel in sources:
  p=ROOT/rel;dest=D/'code'/('original_'+p.name);shutil.copy2(p,dest);records.append(dict(source=rel,sha256=sha(p),copy=dest.name))
 (D/'receipts/CODE_PROVENANCE.json').write_text(json.dumps(records,indent=2));print('R2 initialized 21991 published members; no real computation yet')
elif sys.argv[1]=='stage':
 fs=[]
 for p in (D/'inputs').iterdir():
  fs.append(dict(name=p.name,b64=base64.b64encode(p.read_bytes()).decode(),sha=sha(p)))
 payload='rootpath='+repr(t.REMOTE)+'\nfiles='+repr(fs)+'\n'+r'''
from pathlib import Path
import json,os,subprocess,base64,hashlib
root=Path(rootpath);assert not root.exists(),'R2 already exists; inspect instead of relaunch'
proc=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True)
running=[x for x in proc.splitlines() if 'gse196943_r2_' in x];assert not running,running
(root/'inputs').mkdir(parents=True)
for x in files:
 b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha'];(root/'inputs'/x['name']).write_bytes(b)
print(json.dumps(dict(status='STAGED_PUBLIC_DERIVED_METADATA_AND_CONFIG',load=os.getloadavg(),memory_available=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable')],cpu=os.cpu_count(),scientific_started=False)))
'''
 r=json.loads(t.request('ssh01_stage_probe',payload));t.save(D/'receipts/STAGE.json',r);print(r)
elif sys.argv[1]=='phase':t.phase(*sys.argv[2:])
elif sys.argv[1]=='status':
 prev=D/'remote'/sys.argv[2]
 if prev.exists():prev.rename(prev.with_name(prev.name+'_snapshot_'+sys.argv[3]))
 t.status(sys.argv[2],sys.argv[3],True)
elif sys.argv[1]=='collect_compressed':
 phase=sys.argv[2];label=sys.argv[3]
 payload='workpath='+repr(t.REMOTE+'/'+phase)+'\n'+r'''
from pathlib import Path
import json,hashlib,base64
w=Path(workpath);assert (w/'exit.json').exists() and json.loads((w/'exit.json').read_text())['exit']==0
rows=[]
for p in w.glob('*.csv.gz'):
 assert p.stat().st_size<12000000
 b=p.read_bytes();rows.append(dict(name=p.name,sha=hashlib.sha256(b).hexdigest(),b64=base64.b64encode(b).decode()))
print(json.dumps(rows))
'''
 rows=json.loads(t.request(label,payload));dest=D/'remote'/phase;dest.mkdir(exist_ok=True)
 for x in rows:
  p=dest/x['name'];assert not p.exists();b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha'];p.write_bytes(b)
 print('collected',len(rows),'compressed tables')
elif sys.argv[1]=='final_check':t.final_process_check()
