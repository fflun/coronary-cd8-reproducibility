"""Targeted original-environment repair. Upload code/config only; reuse server inputs."""
from pathlib import Path
import sys,json,base64,hashlib
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
def launch():
 cfg=json.loads((W/'inputs/CONFIG.json').read_text(encoding='utf-8'))
 cfg['cohorts']=['GSE314596'];cfg['workers']=1;cfg['scientific_runtime']='original Linux R4.5.3 OpenBLAS0.3.26; P16 numeric consistency repair only'
 cfg['staged']=[x for x in cfg['staged'] if 'GSE246315' not in x['path']]
 data={x['path']:base64.b64encode((W/x['path']).read_bytes()).decode() for x in cfg['staged'] if x['path'].startswith('code/')}
 source=(ROOT/'scripts/fullbackground_validation01.R').read_text(encoding='utf-8')
 source=source.replace("Sys.setlocale('LC_CTYPE','English_United States.utf8')","Sys.setlocale('LC_CTYPE','en_US.UTF-8')")
 source=source.replace(".libPaths(c(file.path(dirname(root),'HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),\n            'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))",".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()))")
 (W/'code/remote_original_environment.R').write_text(source,encoding='utf-8')
 data['code/remote_original_environment.R']=base64.b64encode(source.encode()).decode()
 mapping={'counts.csv.gz':'pseudobulk/P16_full_counts.csv.gz','library_design.csv':'pseudobulk/P16_design.csv','definition.csv':'inputs/definition.csv','old_programs.csv':'programs/P16/all41.csv','filter_ledger.csv':'de/primary_filter_ledger.csv','old_parameters.json':'de/P16/parameters_before_fit.json','old_design_matrix.csv':'de/P16/design_matrix.csv','old_library_QC.csv':'de/P16/library_QC.csv','old853.csv':'de/P16/fixed853_effects.csv'}
 payload='remote='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\ndata='+repr(data)+'\nmapping='+repr(mapping)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,shutil,subprocess,os,resource
w=Path(remote);assert not w.exists(),'Never duplicate existing repair task'
old=w.parent/'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01'
for d in ['code','inputs/GSE314596','logs','receipts','preflight']:(w/d).mkdir(parents=True,exist_ok=True)
for name,encoded in data.items():(w/name).write_bytes(base64.b64decode(encoded))
for name,src in mapping.items():shutil.copy2(old/src,w/'inputs/GSE314596'/name)
for name in ['gene_sets41.json','core17.csv']:shutil.copy2(old/'inputs'/name,w/'inputs'/name)
for x in cfg['staged']:
 p=w/x['path'];assert p.stat().st_size==x['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256'],x['path']
(w/'inputs/CONFIG.json').write_text(json.dumps(cfg,indent=2))
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
results=[]
for stage in ['preflight','de']:
 with (w/'logs'/(stage+'.stdout.txt')).open('xb') as out,(w/'logs'/(stage+'.stderr.txt')).open('xb') as err:
  p=subprocess.run(['/usr/local/bin/Rscript','--vanilla',str(w/'code/remote_original_environment.R'),str(w),stage,'GSE314596'],env=e,stdout=out,stderr=err,timeout=40)
 results.append(dict(stage=stage,exit=p.returncode,stdout=(w/'logs'/(stage+'.stdout.txt')).read_text()[-1500:],stderr=(w/'logs'/(stage+'.stderr.txt')).read_text()[-2000:]))
 if p.returncode:break
receipt=dict(results=results,uploaded='code_and_parameter_configuration_only',input_copies='existing_server_files_all_SHA_match_local',real_DE_fits=1 if (w/'GSE314596/FULL_MODEL.rds').exists() else 0,peak_child_RSS_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
(w/'receipts/repair_execution.json').write_text(json.dumps(receipt,indent=2))
if (w/'GSE314596/old853_statistic_consistency.csv').exists():receipt['consistency']=(w/'GSE314596/old853_statistic_consistency.csv').read_text()
print(json.dumps(receipt))
'''
 raw=t.request('ssh02_original_environment_P16_repair',payload)
 (W/'receipts/P16_REMOTE_REPAIR.json').write_text(raw,encoding='utf-8');print(raw)
def collect():
 payload='remote='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
w=Path(remote);receipt=json.loads((w/'GSE314596/DE_COMPLETE.json').read_text());assert receipt['status']=='PASS'
files=[]
for base in ['GSE314596','preflight','logs','receipts']:
 for p in (w/base).rglob('*'):
  if p.is_file():
   b=p.read_bytes();files.append(dict(path=str(p.relative_to(w)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(dict(files=files)))
'''
 raw=t.request('ssh03_collect_original_environment_P16',payload);data=json.loads(raw);dest=W/'original_environment';dest.mkdir(exist_ok=False)
 manifest=[]
 for x in data['files']:
  b=base64.b64decode(x.pop('data'));assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256'];p=dest/x['path'];p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(b);manifest.append(x)
 (W/'receipts/P16_COLLECTED_MANIFEST.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
 print('COLLECTED',len(manifest),'files; original local mismatching model preserved separately')
if __name__=='__main__':globals()[sys.argv[1]]()
