"""Bounded local runtime and immutable-input preparation; no expression analysis."""
import csv, datetime as dt, gzip, hashlib, json, os, pathlib, shutil, subprocess, sys, urllib.request, zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
RUN=ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01'
RS='C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe'
def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def log(event,**kw):
    RUN.mkdir(parents=True,exist_ok=True)
    with (RUN/'runtime.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(dict(time=dt.datetime.now(dt.timezone.utc).isoformat(),event=event,**kw),ensure_ascii=False)+'\n')
def dump(name,obj): (RUN/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf-8')
def fetch(url,path):
    if path.exists(): log('CACHE_REUSE',url=url,path=str(path)); return path.read_bytes()
    log('FETCH_START',url=url)
    try:
        with urllib.request.urlopen(url,timeout=45) as r: data=r.read()
        path.write_bytes(data); log('FETCH_OK',url=url,bytes=len(data),sha256=sha(path)); return data
    except Exception as e:
        log('FETCH_FAILURE',url=url,error=str(e)); raise
def init():
    if (RUN/'authorization.json').exists(): raise RuntimeError('Run already initialized; resume, do not duplicate')
    RUN.mkdir(parents=True,exist_ok=True)
    dump('authorization.json',dict(user_authorization='2026-09-26: authorized frozen GSE253902 RNA-ADT task; first M0/lineage/background checks',scope='Frozen taskbook only; no old membership change',server_started=False))
    for n in ['PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(ROOT/n,RUN/(n+'.before'))
    freeze=json.loads((ROOT/f'results/tables/{TASK}_design_freeze_v1.json').read_text(encoding='utf-8'))
    recs=list(csv.DictReader((ROOT/f'results/tables/{TASK}_design_input_manifest_v1.csv').open(encoding='utf-8-sig')))
    recs += [freeze[k] for k in ['taskbook','program_specification','input_manifest']]
    recs += freeze['prior_results_unchanged']
    rows=[]
    for r in recs:
        p=ROOT/r['path']; actual=sha(p)
        rows.append(dict(path=r['path'],bytes=p.stat().st_size,sha256=actual,expected=r['sha256'],pass_hash=actual==r['sha256'] and p.stat().st_size==int(r['bytes']),role=r.get('role','')))
    dump('input_integrity_pre.json',rows)
    assert all(r['pass_hash'] for r in rows), 'Input conflict'
    log('INPUT_HASH_PASS',n=len(rows),unique=len({r['path'] for r in rows}))
    log('INITIAL_ENVIRONMENT_PROBE',R='4.6.1',Seurat='5.5.1',SeuratObject='5.4.0',missing=['dsb','mclust','limma'],warning='Inherited LC_* C.UTF-8 unsupported on Windows; next process uses C locale',real_expression_read=False)
def packages():
    cache=RUN/'packages'; cache.mkdir(exist_ok=True)
    wanted={'dsb':'2.0.1','mclust':'6.1.3','limma':'3.68.5','statmod':None}
    repos=[('CRAN','https://cloud.r-project.org/bin/windows/contrib/4.6'),('BioC','https://bioconductor.org/packages/3.23/bioc/bin/windows/contrib/4.6')]
    found={}
    for name,url in repos:
        raw=fetch(url+'/PACKAGES.gz',cache/(name+'_PACKAGES.gz'))
        for block in gzip.decompress(raw).decode().split('\n\n'):
            d={}; key=None
            for line in block.splitlines():
                if line.startswith(' ') and key: d[key]+=' '+line.strip()
                elif ': ' in line: key,val=line.split(': ',1); d[key]=val
            if d.get('Package') in wanted: found[d['Package']]=(url,d)
    receipts=[]
    for pkg,wv in wanted.items():
        url,d=found[pkg]; ver=d['Version']; assert wv is None or ver==wv,(pkg,ver,wv)
        path=cache/f'{pkg}_{ver}.zip'; data=fetch(url+'/'+path.name,path)
        md5=hashlib.md5(data).hexdigest()
        if 'MD5sum' in d: assert md5==d['MD5sum'],pkg
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None, pkg
            assert ('Version: '+ver) in z.read(pkg+'/DESCRIPTION').decode(), pkg
        receipts.append(dict(package=pkg,version=ver,path=str(path),url=url+'/'+path.name,md5=md5,sha256=sha(path),published_md5_verified=('MD5sum' in d),zip_crc_pass=True,imports=d.get('Imports'),depends=d.get('Depends')))
    dump('package_download_receipts.json',receipts)
    lib=RUN/'R-library'; lib.mkdir(exist_ok=True)
    env=os.environ.copy()
    for k in list(env):
        if k.startswith('LC_') or k in ['LANG','LANGUAGE']: env.pop(k,None)
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    rr=RUN.relative_to(ROOT).as_posix()
    expr="Sys.setlocale('LC_CTYPE','English_United States.utf8');p<-jsonlite::fromJSON('"+rr+"/package_download_receipts.json');lib<-'"+rr+"/R-library';for(n in c('statmod','mclust','limma','dsb'))install.packages(file.path('"+rr+"/packages',basename(p$path[p$package==n])),lib=lib,repos=NULL,type='win.binary');.libPaths(c(lib,.libPaths()));stopifnot(requireNamespace('dsb'),requireNamespace('mclust'),requireNamespace('limma'));print(sessionInfo())"
    p=subprocess.run([RS,'--vanilla','-e',expr],env=env,capture_output=True)
    (RUN/'package_install.stdout').write_bytes(p.stdout);(RUN/'package_install.stderr').write_bytes(p.stderr)
    log('INSTALL_EXIT',returncode=p.returncode)
    if p.returncode: print(p.stderr.decode(errors='replace')); raise RuntimeError('Package installation failed')
    print(p.stdout.decode(errors='replace'))
if __name__=='__main__':
    os.chdir(ROOT)
    {'init':init,'packages':packages}[sys.argv[1]]()
