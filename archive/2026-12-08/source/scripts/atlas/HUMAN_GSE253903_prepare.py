"""Sample-design closure before downloading counts; private environment preflight."""
import csv,gzip,hashlib,json,os,re,subprocess,sys,tarfile,time,urllib.request
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd();INP=ROOT/'input';INP.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def fetch(url,name,optional=False):
 p=INP/name;r=dict(url=url,path=str(p),start=time.time(),optional=optional)
 if p.exists():raise RuntimeError('Input already exists; verify explicit reuse, no silent overwrite')
 try:
  with urllib.request.urlopen(url,timeout=60) as resp,p.open('xb') as f:
   r['http']=resp.status;r['content_length']=resp.headers.get('Content-Length')
   while True:
    b=resp.read(1024*1024)
    if not b:break
    f.write(b)
  r.update(ok=True,bytes=p.stat().st_size,sha256=sha(p))
  if r['content_length']:assert p.stat().st_size==int(r['content_length'])
  return p
 except Exception as e:
  r.update(ok=False,error=str(e))
  if not optional:raise
 finally:
  r['end']=time.time()
  with (OUT/'downloads.jsonl').open('a') as f:f.write(json.dumps(r)+'\n')
  print(json.dumps(r),flush=True)
def csvout(name,rows):
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
meta=json.loads((ROOT/'metadata_env/GSE253903_metadata.json').read_text());rows=[]
for s in meta:
 if s['entity']!='SAMPLE':continue
 f=s['fields'];c=dict(v.split(': ',1) for v in f['Sample_characteristics_ch1']);urls=[u for k,vs in f.items() if k.startswith('Sample_supplementary_file_') for u in vs]
 prefixes={re.search(r'GSM\d+_(.*?)_(?:barcodes|features|matrix)',u).group(1) for u in urls};assert len(prefixes)==1 and len(urls)==3
 rows.append(dict(gsm=s['accession'],author_sample=f['Sample_title'][0].split(',')[0],file_prefix=prefixes.pop(),symptom=c['symptom presence'],age=c.get('age','NA'),sex=c.get('Sex','NA'),race=c.get('race','NA'),tissue=c['tissue'],species=f['Sample_organism_ch1'][0],clinical_patient_id='NA_NOT_LINKED',biological_unit_basis='GEO series 12 subjects; one GSM per source sample',pooling='NOT_EXPLICITLY_REPORTED',technical_replicate='NO_SEPARATE_REPLICATE_REPORTED',processing_date='NA',library=f['Sample_extract_protocol_ch1'][0],files=';'.join(u.rsplit('/',1)[1] for u in urls),file_urls=';'.join(urls),source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+s['accession'],upstream_processing=' | '.join(f['Sample_data_processing'])))
rows=sorted(rows,key=lambda r:r['gsm'])
expected=[('carotid_4','RPE007','Symptomatic'),('carotid_6','RPE009','Asymptomatic'),('carotid_9','RPE013','Symptomatic'),('carotid_13','RPE020','Symptomatic'),('carotid_14','RPE022','Symptomatic'),('carotid_15','RPE026','Asymptomatic'),('carotid_16','RPE027','Asymptomatic'),('carotid_17','RPE029','Asymptomatic'),('carotid_18','RPE031A','Symptomatic'),('carotid_19','RPE032','Asymptomatic'),('carotid_20','RPE033','Asymptomatic'),('carotid_21','RPE034','Symptomatic')]
assert len(rows)==12
for i,r in enumerate(rows):assert r['gsm']=='GSM'+str(8029962+i) and tuple(r[k] for k in ['author_sample','file_prefix','symptom'])==expected[i]
csvout('sample_design.csv',rows)
(OUT/'sample_design_gate.json').write_text(json.dumps(dict(status='PASS',n=12,symptomatic=6,asymptomatic=6,source_metadata_sha256=sha(ROOT/'metadata_env/GSE253903_metadata.json'),matrix_read=False,time=time.time()),indent=2))
print('SAMPLE DESIGN PASS before count download',flush=True)
# Download authorized primary archive and ancillary metadata/panel only.
p=fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/suppl/GSE253903_RAW.tar','GSE253903_RAW.tar')
dest=INP/'GSE253903';dest.mkdir()
members=[]
with tarfile.open(p) as tf:
 for m in tf.getmembers():
  assert m.isfile() and Path(m.name).name==m.name,('Unsafe or unexpected member',m.name)
  target=dest/m.name
  with tf.extractfile(m) as src,target.open('xb') as out:
   while True:
    b=src.read(1024*1024)
    if not b:break
    out.write(b)
  with gzip.open(target,'rb') as g:
   while g.read(1024*1024):pass
  members.append(dict(file=m.name,bytes=target.stat().st_size,sha256=sha(target),gzip_integrity=True))
assert {r['file'] for r in members}=={f for r in rows for f in r['files'].split(';')}
csvout('input_manifest.csv',members)
fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253902/suppl/GSE253902_Samples_ADT_barcodesequences.txt.gz','GSE253902_Samples_ADT_barcodesequences.txt.gz',True)
fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10978277/fullTextXML','PMC10978277.xml',True)
# Private package installation; no shared package modifications.
venv=ROOT/'private_env';subprocess.run([sys.executable,'-m','venv','--system-site-packages',str(venv)],check=True)
py=str(venv/'bin/python');pypi=fetch('https://pypi.org/pypi/scrublet/0.2.3/json','scrublet_0.2.3_pypi.json')
release=json.loads(pypi.read_text());wheel=next(x for x in release['urls'] if x['packagetype']=='bdist_wheel')
wp=fetch(wheel['url'],wheel['filename']);assert sha(wp)==wheel['digests']['sha256']
cmd=[py,'-m','pip','install','--disable-pip-version-check','--retries','1','--timeout','45','--report',str(OUT/'pip_install_report.json'),str(wp)]
with (OUT/'pip.stdout').open('w') as o,(OUT/'pip.stderr').open('w') as e:p=subprocess.run(cmd,stdout=o,stderr=e,timeout=900)
assert p.returncode==0,'Private pip install failed; see logs'
code=r'''import json,importlib.metadata as im,numpy as np,scipy.sparse as sp,scrublet as scr
rng=np.random.RandomState(20260919);x=rng.poisson(.15,(400,1200));x[:200,:100]+=rng.poisson(2,(200,100));x[200:,100:200]+=rng.poisson(2,(200,100))
s=scr.Scrublet(sp.csc_matrix(x),expected_doublet_rate=.06,random_state=20260919);scores,pred=s.scrub_doublets(n_prin_comps=15,verbose=False)
assert len(scores)==400 and np.isfinite(scores).all()
print(json.dumps(dict(status='PASS',synthetic_only=True,n_cells=400,threshold=float(s.threshold_),versions={p:im.version(p) for p in ['scrublet','numpy','scipy','scikit-learn','scikit-image','annoy','numba','pandas','umap-learn']})))'''
p=subprocess.run([py,'-c',code],capture_output=True,text=True,timeout=180);(OUT/'python_toy.stdout').write_text(p.stdout);(OUT/'python_toy.stderr').write_text(p.stderr);assert p.returncode==0,'Scrublet toy failed'
r_code='suppressPackageStartupMessages(library(Seurat)); set.seed(20260919); x=matrix(rpois(500*200,1),500,200,dimnames=list(paste0("g",1:500),paste0("c",1:200))); s=CreateSeuratObject(x);s=NormalizeData(s,verbose=FALSE);s=FindVariableFeatures(s,nfeatures=200,verbose=FALSE);s=ScaleData(s,verbose=FALSE);s=RunPCA(s,npcs=10,verbose=FALSE);s=FindNeighbors(s,dims=1:10,compute.SNN=TRUE,graph.name=c("feas_nn","feas_snn"),verbose=FALSE);s=FindClusters(s,graph.name="feas_snn",resolution=.5,random.seed=20260919,verbose=FALSE);stopifnot(length(s@graphs)==2,any(s@graphs$feas_snn@x<1));cat("SYNTHETIC_SEURAT_SNN_PASS\\n");print(sessionInfo())'
p=subprocess.run(['/usr/local/bin/Rscript','-e',r_code],capture_output=True,text=True,timeout=180);(OUT/'R_toy.stdout').write_text(p.stdout);(OUT/'R_toy.stderr').write_text(p.stderr);assert p.returncode==0,'R toy failed'
(OUT/'receipt.json').write_text(json.dumps(dict(status='ENVIRONMENT_AND_INPUT_STAGING_PASS',n_samples=12,n_files=len(members),sample_design_sha256=sha(OUT/'sample_design.csv'),expression_matrix_read=False,archive_integrity_pass=True,python=py),indent=2))
print('ENVIRONMENT AND STAGING PASS',flush=True)
