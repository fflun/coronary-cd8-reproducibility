"""Freeze approved inputs and 41 gene-set members; download official resources only."""
from pathlib import Path
import json,csv,hashlib,re,urllib.request,urllib.error,time,tarfile,io,shutil,sys
from datetime import datetime,timezone
from openpyxl import load_workbook
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1'
SRC=OUT/'resources';SRC.mkdir(exist_ok=True);INP=OUT/'inputs';INP.mkdir(exist_ok=True)
RECOVERY='--authorized-recovery-20261016' in sys.argv
STOP=OUT/('DOWNLOAD_STOP_recovery01.json' if RECOVERY else 'DOWNLOAD_STOP.json')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def log(**x):
 with (OUT/'preparation.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),**x},ensure_ascii=False)+'\n')
def get(url,name):
 p=SRC/name
 if p.exists():return p
 if STOP.exists():raise RuntimeError('prior download stop; user recovery required')
 for attempt in [1,2]:
  log(event='download_start',url=url,attempt=attempt)
  try:
   with urllib.request.urlopen(url,timeout=45) as r:
    b=r.read(20*1024*1024+1);expected=r.headers.get('Content-Length')
   assert len(b)<=20*1024*1024
   if expected:assert len(b)==int(expected),'incomplete download'
   p.write_bytes(b);log(event='download_success',url=url,attempt=attempt,bytes=len(b),sha256=sha(p));return p
  except Exception as e:
   log(event='download_error',url=url,attempt=attempt,error=str(e))
   if attempt==2 or isinstance(e,urllib.error.HTTPError):
    STOP.write_text(json.dumps({'url':url,'error':str(e),'attempt':attempt,'utc':datetime.now(timezone.utc).isoformat(),'recovery':RECOVERY}));raise
   time.sleep(60)
if RECOVERY:
 if STOP.exists():raise RuntimeError('authorized recovery already stopped; do not repeat')
 log(event='user_authorized_environment_recovery',authorization='补齐fgsea环境后续行原任务',old_stop_preserved=(OUT/'DOWNLOAD_STOP.json').exists(),scientific_rules_changed=False)
files=['h.all.v7.5.1.symbols.gmt','c2.cp.v7.5.1.symbols.gmt']
gmts=[get('https://data.broadinstitute.org/gsea-msigdb/msigdb/release/7.5.1/'+n,n) for n in files]
if '--manual-package' in sys.argv:
 supplied=Path(sys.argv[sys.argv.index('--manual-package')+1]);assert supplied.is_file()
 with tarfile.open(supplied) as z:
  desc=z.extractfile('fgsea/DESCRIPTION').read().decode()
  assert re.search(r'^Package: fgsea$',desc,re.M) and 'Repository: Bioconductor 3.22' in desc
  version=re.search(r'^Version: (.+)$',desc,re.M)[1]
  checks=[]
  for line in z.extractfile('fgsea/MD5').read().decode().splitlines():
   expected,rel=line.split(None,1);rel=rel.strip().lstrip('*')
   b=z.extractfile('fgsea/'+rel).read();assert hashlib.md5(b).hexdigest()==expected,rel;checks.append(rel)
 n=f'fgsea_{version}.tar.gz';tar=SRC/n
 if tar.exists():assert sha(tar)==sha(supplied)
 else:shutil.copy2(supplied,tar)
 receipt={'source':'user supplied official download','path':str(supplied),'version':version,'bytes':tar.stat().st_size,'sha256':sha(tar),'internal_MD5_entries_verified':len(checks),'publisher_archive_checksum':'NOT_AVAILABLE; internal integrity verified, not independent authenticity proof','prior_download_stops_preserved':True}
 (OUT/'manual_package_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf8');log(event='manual_package_verified',**receipt);block=json.dumps(receipt,ensure_ascii=False)
else:
 pkg=get('https://bioconductor.org/packages/3.22/bioc/src/contrib/PACKAGES','bioc_3.22_PACKAGES.txt').read_text()
 block=next(s for s in pkg.split('\n\n') if s.startswith('Package: fgsea\n'))
 version=re.search(r'^Version: (.+)$',block,re.M)[1];n=f'fgsea_{version}.tar.gz'
 tar=get('https://bioconductor.org/packages/3.22/bioc/src/contrib/'+n,n)
 md5=re.search(r'^MD5sum: (.+)$',block,re.M)
 assert md5 and hashlib.md5(tar.read_bytes()).hexdigest()==md5[1]
 with tarfile.open(tar) as z:desc=z.extractfile('fgsea/DESCRIPTION').read().decode()
(SRC/'fgsea_DESCRIPTION.txt').write_text(desc)
print(block);print(desc)
source=ROOT/'results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources'
w=load_workbook(source/'41467_2022_35281_MOESM9_ESM.xlsx',read_only=True,data_only=True)['Phenotypes_GSEA'];rows=list(w.values);names=sorted({r[1] for r in rows[1:] if r[1]})
assert len(names)==41
msig={}
for p in gmts:
 for line in p.read_text().splitlines():
  x=line.split('\t');msig[x[0]]=x[2:]
custom=list(load_workbook(source/'41467_2022_35281_MOESM8_ESM.xlsx',read_only=True,data_only=True).active.values)
mapping={'CD8+ EM':'CD8+.EM','CD8+ TRM':'CD8+.TRM','CD8+ cytotoxic':'CD8+.cytotoxic','NK receptor':'NK.receptor','NK-like cytotoxicity':'NK-like.cytotoxicity','NK-like suppressive':'NK-like.suppressive','NK-like activating':'NK-like.activating','NKT':'NKT','NK':'NK','NK complete':'NK.complete','MAIT':'MAIT','Progenitor exhausted':'Progenitor.exhausted','Proliferating T cells':'Proliferating.T.cells','Cell cycle':'Cell.cycle','Tcell exhaustion (ZhangCell2017)':'Tcell.exhaustion.(ZhangCell2017)','Central memory':'Central.memory','Effector memory':'Effector.memory'}
sets={};ledger=[]
for j,h in enumerate(custom[0]):
 n=mapping[h.strip()];vals=[r[j] for r in custom[1:] if r[j] is not None];assert all(isinstance(x,str) for x in vals)
 sets[n]=sorted(set(v.strip() for v in vals if v.strip()))
 for v in vals:ledger.append({'pathway':n,'source':'Cai2022_official_Data5','original_symbol':v,'normalized_symbol':v.strip(),'action':'TRIM' if v!=v.strip() else 'EXACT'})
for n in names:
 if n not in sets:
  assert n in msig,('missing_frozen_name',n)
  sets[n]=sorted(set(x.strip() for x in msig[n] if x.strip()))
  for x in msig[n]:ledger.append({'pathway':n,'source':'MSigDB_7.5.1_explicit_replacement','original_symbol':x,'normalized_symbol':x.strip(),'action':'TRIM' if x!=x.strip() else 'EXACT'})
assert set(sets)==set(names) and len(mapping)==17
(INP/'gene_sets41.json').write_text(json.dumps(sets,indent=2))
with (OUT/'gene_set_mapping_audit.csv').open('w',encoding='utf-8-sig',newline='') as f:
 d=csv.DictWriter(f,fieldnames=ledger[0]);d.writeheader();d.writerows(ledger)
copy={
 'de.csv':'results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv',
 'cells.csv':'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/tables/cell_analysis_eligibility.csv',
 'libraries.csv':'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/tables/primary_library_design.csv',
 'definition.csv':'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv',
 'features.csv':'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv',
 'old_rank.csv':'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01/rank_main.csv'}
parent=json.loads((ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote_output_manifest.json').read_text())
print('parent manifest keys',list(parent)[:6])
protected=[]
for n,rel in copy.items():
 p=ROOT/rel
 expected={'de.csv':'analysis/tables/primary_all_gene_effects.csv','cells.csv':'analysis/tables/cell_analysis_eligibility.csv','libraries.csv':'analysis/tables/primary_library_design.csv'}.get(n,rel)
 matches=[x for x in parent['artifacts']+parent['inputs'] if x['path']==expected]
 if n!='old_rank.csv':
  assert len(matches)==1,('parent manifest lookup',n,matches)
  assert sha(p)==matches[0]['sha256'],('parent hash conflict',n)
 if (INP/n).exists():assert sha(INP/n)==sha(p)
 else:shutil.copy2(p,INP/n)
 protected.append({'path':rel,'staged_name':n,'bytes':p.stat().st_size,'sha256':sha(p),'parent_manifest_verified':n!='old_rank.csv'})
for rel in ['reports/tasks/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_executor_task_v1.md','reports/HUMAN-FIXED19-BIOLOGICAL-MEANING-AND-NOVELTY-REVIEW-01_literature_comparison_v1.md']:
 p=ROOT/rel;protected.append({'path':rel,'bytes':p.stat().st_size,'sha256':sha(p)})
for p in gmts+[source/'41467_2022_35281_MOESM8_ESM.xlsx',source/'41467_2022_35281_MOESM9_ESM.xlsx']:
 protected.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)})
cfg={'task':'HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01','authorized_source_thread':'01a13fe8-4bef-75cf-b7c8-00dd671990d0','seed':25390341,'nperm':10000,'minSize':5,'maxSize':500,'fgsea_version':version,'MSigDB':'7.5.1 replacement, not claimed original version','protected_inputs':protected,'genesets_sha256':sha(INP/'gene_sets41.json'),'no_HCV_computation':True,'no_DE_refit':True}
(OUT/'design_freeze.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf8')
print('Prepared frozen41',len(sets),'fgsea',version)
