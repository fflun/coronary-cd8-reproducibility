"""Bounded inventory/collection and synthetic preflight. No real-data fit."""
from pathlib import Path
import sys,json,base64,gzip,hashlib
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_LAYER_AUDIT_v1/run01'
RUN.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'))
import transport
transport.RUN=RUN
header="""from pathlib import Path
import os,json,subprocess,hashlib,base64,gzip
b=Path('/home/data/t130627/coronary_Tcell');a=b/'atlas'
d=a/'results/LUO_LAYER_AUDIT_v1/run01';p=a/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
"""
def request(tag,code):
    raw=transport.request(tag,header+code,120)
    z=json.loads(raw);(RUN/(tag+'.json')).write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8');return z
if sys.argv[1]=='parent_identity':
    z=request('03_parent_identity',"""
e=dict(os.environ,R_LIBS_USER='/home/data/t130627/R_libs',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
code='library(jsonlite); a<-'+json.dumps(str(a))+'; m<-readRDS(file.path(a,"objects/atlas_major_reviewed_v1_metadata.rds")); t<-readRDS(file.path(a,"objects/atlas_T_reviewed_v1_metadata.rds")); cat(toJSON(list(major_n=nrow(m),major_columns=colnames(m),major_counts=as.data.frame(table(m$major_type_reviewed)),T_n=nrow(t),T_md5=unname(tools::md5sum(file.path(a,"objects/atlas_T_reviewed_v1_metadata.rds"))),T_object_md5=unname(tools::md5sum(file.path(a,"objects/atlas_Tcells_annotated.rds")))),auto_unbox=TRUE))'
j=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],env=e,capture_output=True,text=True,timeout=75)
g=a/'results/tables/atlas_major_reviewed_v1_gate.csv'
print(json.dumps(dict(exit=j.returncode,stdout=j.stdout,stderr=j.stderr,current_major_gate=g.read_text() if g.is_file() else None)))
""")
    print(json.dumps(z,ensure_ascii=False))
elif sys.argv[1]=='inventory':
    z=request('01_inventory',"""
names=['atlas_integrated.rds','atlas_major_annotated.rds','atlas_major_reviewed_v1_metadata.rds','atlas_Tcells_annotated.rds','atlas_T_reviewed_v1_metadata.rds','atlas_CD8_only_provisional_v1.rds','GSE314596_slim.rds','GSE131778_slim.rds','GSE198750_slim.rds','GSE317680_slim.rds']
objects=[dict(path=str(a/'objects'/n),exists=(a/'objects'/n).is_file(),bytes=(a/'objects'/n).stat().st_size if (a/'objects'/n).is_file() else None) for n in names]
files={}
for n in ['atlas_major_reviewed_v1_cell_labels.csv','atlas_T_reviewed_v1_cell_labels.csv','atlas_cluster_x_sample_concentration.csv','atlas_T_cluster_x_sample_concentration.csv']:
 f=a/'results/tables'/n
 if f.is_file():
  data=f.read_bytes();files[n]=dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),data=base64.b64encode(gzip.compress(data)).decode())
receipts={}
for n in ['preflight.json','preflight_R_versions.csv','preflight_python_environment.json','environment_install_current.json']:
 f=p/n
 if f.is_file():receipts[n]=f.read_text()
print(json.dumps(dict(objects=objects,files=files,receipts=receipts,load=os.getloadavg(),memory=next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')),active_task_dir=d.exists())))
""")
    for n,v in z['files'].items():
        data=gzip.decompress(base64.b64decode(v['data']));assert hashlib.sha256(data).hexdigest()==v['sha256']
        dest=RUN/'parent_tables'/n;dest.parent.mkdir(exist_ok=True);dest.write_bytes(data)
    print(json.dumps(dict(objects=z['objects'],collected=list(z['files']),load=z['load']),indent=2))
elif sys.argv[1]=='environment':
    z=request('02_environment_reuse_'+sys.argv[2],"""
prior=json.loads((p/'preflight.json').read_text())
hashes={n:hashlib.sha256((p/n).read_bytes()).hexdigest() for n in ['pipeline.R','resolved_config.json']}
assert hashes['pipeline.R']==prior['pipeline_sha256'] and hashes['resolved_config.json']==prior['config_sha256']
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
e=dict(os.environ,RETICULATE_PYTHON=py,R_LIBS_USER='/home/data/t130627/R_libs',NUMBA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
code='.libPaths(c('+json.dumps(str(p/'task_library'))+',.libPaths()));suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(jsonlite);library(reticulate)});use_python(Sys.getenv("RETICULATE_PYTHON"),required=TRUE);stopifnot(as.character(packageVersion("Seurat"))=="5.6.0",as.character(packageVersion("harmony"))=="2.0.5");py_run_string("import umap, numpy, scipy, sklearn");m<-Matrix(matrix(c(1,0,2,3,4,0),nrow=2),sparse=TRUE);stopifnot(all(Matrix::colSums(m)==c(1,5,4)));cat(toJSON(list(status="LOAD_INTERFACE_PASS",R=R.version.string,Seurat=as.character(packageVersion("Seurat")),Harmony=as.character(packageVersion("harmony")),new_real_data_read=FALSE),auto_unbox=TRUE))'
j=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],env=e,capture_output=True,text=True,timeout=75)
sources={}
for n in ['03b_finalize_major_labels.R','02_tcell_recluster_annotate.R']:
 f=a/'scripts'/n
 if f.is_file():sources[n]=f.read_text()
print(json.dumps(dict(exit=j.returncode,stdout=j.stdout,stderr=j.stderr,hashes=hashes,synthetic_full_chain_reused=prior,scope='Existing H30 chain only; new parent extraction/fit needs its own synthetic validation',source_scripts=sources)))
""")
    print(json.dumps({k:z[k] for k in ['exit','stdout','stderr','hashes']},ensure_ascii=False))
elif sys.argv[1]=='preflight':
    print(request('02_synthetic_preflight_launch',"""
assert not d.exists(),'Existing task directory: do not restart'
assert os.getloadavg()[0]<os.cpu_count()
d.mkdir(parents=True)
for n in ['pipeline.R','resolved_config.json','environment_install_current.json','task_library']:(d/n).symlink_to(p/n)
e=dict(os.environ,RETICULATE_PYTHON=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'],NUMBA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
def limits():
 import resource
 os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4]);resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
job=subprocess.Popen(['/usr/local/bin/Rscript',str(d/'pipeline.R'),'preflight',str(d)],cwd=d,env=e,stdout=open(d/'synthetic.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL,preexec_fn=limits)
(d/'launch.json').write_text(json.dumps(dict(pid=job.pid,synthetic_only=True,cpu=4,memory_GiB=24)))
print(json.dumps(dict(pid=job.pid,synthetic_only=True,cpu=4,memory_GiB=24)))
"""))
elif sys.argv[1]=='status':
    print(request('03_preflight_status_'+sys.argv[2],"""
files={n:(d/n).read_text() for n in ['preflight.json','synthetic.log','preflight_R_versions.csv','preflight_python_environment.json'] if (d/n).is_file()}
print(json.dumps(dict(files=files)))
""")['files'].get('preflight.json','No PASS receipt yet'))
