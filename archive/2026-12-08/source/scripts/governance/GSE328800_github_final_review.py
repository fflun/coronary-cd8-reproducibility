"""Bounded static public GitHub review. Does not execute downloaded code."""
import sys,json,time,re,csv,hashlib,urllib.request,urllib.error,zipfile
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path('results/GSE328800_GITHUB_FINAL_REVIEW_20261015');ROOT.mkdir(exist_ok=True,parents=True)
def log(**d):
    with (ROOT/'requests.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'time':datetime.now(timezone.utc).isoformat(),**d})+'\n')
def get(url,name,limit=5000000):
    p=ROOT/name
    if p.exists():return p.read_bytes()
    for n in [1,2]:
        log(event='start',url=url,attempt=n)
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'bounded-public-metadata-review'}),timeout=40) as r:
                if int(r.headers.get('Content-Length',0))>limit:raise ValueError('oversize')
                b=r.read(limit+1)
                if len(b)>limit:raise ValueError('oversize')
                p.write_bytes(b);log(event='success',url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest());return b
        except urllib.error.HTTPError as e:
            log(event='http_error_stop',url=url,status=e.code);raise
        except (urllib.error.URLError,TimeoutError) as e:
            log(event='connection_error',url=url,attempt=n,error=str(e))
            if n==2:raise
            time.sleep(60)
def api(endpoint,name):return json.loads(get('https://api.github.com/'+endpoint,name))
def writecsv(name,rows,fields=None):
    with (ROOT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
if sys.argv[1]=='closeout':
    protection=[]
    for name,expected in [('PROJECT_CURRENT.md','6a4a57cbae6b54480c77d656dc09c14a2973abdaa976779281fa02695b91469f'),('STATUS.md','d674cc9062d7a67e02035b51b10fc66fb87ba70d2478dd5f7d89076cc3c0deb0')]:
        actual=hashlib.sha256(Path(name).read_bytes()).hexdigest();assert actual==expected
        protection.append({'file':name,'sha256':actual,'unchanged':True})
    writecsv('state_protection.csv',protection)
    log(event='complete',expression_read=False,scientific_state_changed=False)
    files=[p for p in ROOT.iterdir() if p.is_file() and p.name!='output_manifest.csv']+[Path(__file__),Path('reports/GSE328800_GITHUB_FINAL_REVIEW_20261015.md')]
    writecsv('output_manifest.csv',[{'file':str(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files])
    print('COMPLETE',len(files),'artifacts')
elif sys.argv[1]=='list':
    rs=api('users/jamrute/repos?per_page=100&type=owner','repos.json')
    rows=[{k:r.get(k) for k in ['name','description','fork','default_branch','size','pushed_at']} for r in rs]
    writecsv('repo_inventory.csv',rows);print(json.dumps(rows,ensure_ascii=False,indent=2))
elif sys.argv[1]=='tree':
    for repo in sys.argv[2:]:
        t=api(f'repos/jamrute/{repo}/git/trees/HEAD?recursive=1',repo+'__tree.json')
        assert not t.get('truncated')
        print(repo,'SHA',t['sha'],'FILES',len(t['tree']))
        print('\n'.join(str(x) for x in t['tree'] if x['type']=='blob' and re.search(r'meta|clinical|patient|sample|phenotyp|readme|supp|\.csv$|\.tsv$',x['path'],re.I)))
elif sys.argv[1]=='controls':
    repo='CAD-scV2E2G'
    for route in ['branches?per_page=100','tags?per_page=100','releases?per_page=100','issues?state=all&per_page=100','commits?per_page=100']:
        x=api(f'repos/jamrute/{repo}/{route}',repo+'__'+route.split('?')[0]+'.json')
        print(route,'COUNT',len(x),json.dumps([{k:v for k,v in a.items() if k in ['name','sha','title','body','assets','commit']} for a in x],ensure_ascii=False)[:14000])
elif sys.argv[1]=='scan':
    hits=[]; inventory=[]
    pat=re.compile(r'\bHF\b|\bICM\b|\bNICM\b|ischemi|etiolog|clinical|demograph|T1055|T1133|T1149|T1106|T1182|D1127|T1127|328800|314596|phs004118|multiome_samples|supplementary.{0,12}table',re.I)
    def scan(repo,path,b,source):
        t=b.decode('utf-8',errors='replace')
        inventory.append({'repo':repo,'path':path,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'source':source})
        if path.endswith('.ipynb'):
            nb=json.loads(t);t='\n'.join(''.join(c.get('source',[])) for c in nb.get('cells',[]))
        for i,line in enumerate(t.splitlines(),1):
            if pat.search(line):hits.append({'repo':repo,'path':path,'line':i,'text':line[:1800]})
    zpath=Path('results/GSE328800_HF_PATIENT_REVIEW_20261015/author_code_fixed_commit.zip')
    current=json.loads((ROOT/'CAD-scV2E2G__tree.json').read_text())
    assert current['sha']=='c325f85919369f280d66c7f01f42a9934a801efb'
    with zipfile.ZipFile(zpath) as z:
        for info in z.infolist():
            if info.is_dir():continue
            path=info.filename.split('/',1)[-1];b=z.read(info)
            treeitem=next(a for a in current['tree'] if a['path']==path)
            assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==treeitem['sha']
            scan('CAD-scV2E2G',path,b,'existing_archive_verified_against_current_git_blob')
    for repo in ['fap-bite-atherosclerosis','immune-fibroblast-heart-failure','2023_Amrute_et_al_NatureCVR_CardiacRecovery']:
        tree=json.loads((ROOT/(repo+'__tree.json')).read_text())
        for x in tree['tree']:
            path=x['path']
            if x['type']!='blob' or x['size']>150000 or not path.endswith(('.R','.Rmd','.csv','.tsv','.md','.cff')):continue
            if any(k in path for k in ['mouse','tac_jq1','fibroblast_models','environment/','archive/']):continue
            url='https://raw.githubusercontent.com/jamrute/'+repo+'/'+tree['sha']+'/'+urllib.parse.quote(path)
            b=get(url,repo+'__'+path.replace('/','__'))
            scan(repo,path,b,url)
    for commit in json.loads((ROOT/'CAD-scV2E2G__commits.json').read_text())[:2]:
        detail=api('repos/jamrute/CAD-scV2E2G/commits/'+commit['sha'],'CAD_history_'+commit['sha']+'.json')
        print('HISTORY',commit['sha'],[(f['filename'],f['status']) for f in detail['files']])
    writecsv('searched_file_inventory.csv',inventory);writecsv('keyword_hits.csv',hits)
    print('SEARCHED',len(inventory),'HITS',len(hits))
    print('\n'.join(json.dumps(h,ensure_ascii=False) for h in hits if h['repo']!='CAD-scV2E2G'))
