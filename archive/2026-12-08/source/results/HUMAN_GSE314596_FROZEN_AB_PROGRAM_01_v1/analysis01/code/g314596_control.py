import os,sys,json,hashlib,shutil,csv,base64
from pathlib import Path
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
HERE=Path(__file__).resolve().parent
RUN=(HERE.parent.parent if HERE.parent.name=='analysis01' else HERE.parent) if HERE.name=='code' else HERE.parent if HERE.name=='recovery01' else HERE/'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=RUN;t.REMOTE=REMOTE
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):
 p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def init():
 RUN.mkdir(exist_ok=False)
 for n in ['inputs','code','tables','figures','logs','receipts']: (RUN/n).mkdir()
 files={
 'clinical_author.csv':Path(r'C:\Users\CYZ20\Downloads\Supplementary_Table_1_with_Seurat_SampleIDs.csv'),
 'entry_metadata.csv':ROOT/'results/tables/atlas_CD8_only_provisional_v1_metadata.csv',
 'reviewed_metadata.csv':ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv',
 'cluster_decisions.csv':ROOT/'results/tables/atlas_CD8_only_provisional_v1_cluster_decisions.csv',
 'rule_spec.json':ROOT/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json',
 'endpoints.csv':ROOT/'results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_frozen_gene_endpoints_v1.csv',
 'definition.csv':ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv',
 'gene_sets41.json':ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/inputs/gene_sets41.json',
 'discovery.csv':ROOT/'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_fgsea41_complete_results_v1.csv',
 'GSE246315_all41.csv':ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1/remote/analysis/P8/all41.csv',
 }
 for n in ['HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py','HUMAN_GSE246315_paired_replication_v1b.R','HUMAN_GSE246315_FROZEN41_run.R','HUMAN_GSE253903_CAI41_analysis.R']:
  files[n]=ROOT/'scripts/atlas'/n
 rec=[]
 for n,p in files.items():
  if not p.exists() and n=='GSE246315_all41.csv':
   matches=list((ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1').rglob('all41.csv'));p=next(x for x in matches if x.parent.name=='P8')
  dest=RUN/('code' if n.endswith(('.py','.R')) else 'inputs')/n;shutil.copy2(p,dest)
  rec.append(dict(source=str(p),staged=str(dest.relative_to(RUN)),bytes=p.stat().st_size,sha256=sha(p)))
 put(RUN/'receipts/input_manifest.json',rec)
 print('STAGED',len(rec))
def probe():
 payload=r'''import os,json,subprocess
from pathlib import Path
b=Path('/home/data/t130627/coronary_Tcell')
paths=[b/'atlas/objects/atlas_CD8_only_provisional_v1.rds',b/'GSE314596_CD8_purified.rds',b/'atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1']
code=".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('SeuratObject','Matrix','edgeR','limma','statmod','fgsea','BiocParallel','jsonlite','digest'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING','\\n')"
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,env=e,timeout=35)
print(json.dumps(dict(host=os.uname().nodename,paths=[dict(path=str(x),exists=x.exists(),bytes=x.stat().st_size if x.exists() else None) for x in paths],load=os.getloadavg(),cpu=os.cpu_count(),mem_available=next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')),R_exit=p.returncode,stdout=p.stdout,stderr=p.stderr)))
'''
 r=json.loads(t.request('ssh01_probe',payload));put(RUN/'receipts/server_probe.json',r);print(json.dumps(r,ensure_ascii=False,indent=2))
if __name__=='__main__':
 globals()[sys.argv[1]]()
