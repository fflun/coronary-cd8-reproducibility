"""Read-only public code/document retrieval; no expression or scientific analysis."""
from pathlib import Path
import urllib.request, urllib.parse, json, datetime, hashlib, sys

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_AUTHOR_DOCS_FOLLOWUP_01_v1'
OUT.mkdir(exist_ok=True)
def fetch(url,name):
    p=OUT/name
    if p.exists():
        print('REUSE',name); return
    start=datetime.datetime.now(datetime.timezone.utc).isoformat()
    row={'start':start,'url':url,'file':name,'attempt':1,'expression_read':False}
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'Author public code and metadata review'})
        with urllib.request.urlopen(req,timeout=30) as r:
            b=r.read(1000001)
            if len(b)>1000000: raise ValueError('Small document cap exceeded')
            row.update(http_status=r.status,pagination_link=r.headers.get('Link'),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            p.write_bytes(b)
        row['exit_code']=0
    except Exception as e:
        row.update(exit_code=1,error=str(e),retry='NONE_AUTOMATIC')
    row['end']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (OUT/'fetch_log.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(row,ensure_ascii=False)+'\n')
    print(json.dumps(row,ensure_ascii=False))

base='https://api.github.com/repos/BjorkegrenLab/scRNAseq-HCP/'
if sys.argv[1]=='metadata':
    fetch(base+'commits?per_page=100','commits.json')
    fetch(base+'issues?state=all&per_page=100','issues.json')
elif sys.argv[1]=='code':
    tree=json.loads((ROOT/'results/HUMAN_GSE260657_HLADRB1_CONTEXT_READINESS_01_v1/sources/author_repo_tree.json').read_text())
    for x in tree['tree']:
        if x['path'] in ('Carotid-seurat-object','README.md'): continue
        fetch('https://raw.githubusercontent.com/BjorkegrenLab/scRNAseq-HCP/'+tree['sha']+'/'+urllib.parse.quote(x['path']),x['path'].replace(' ','_')+'.txt')
elif sys.argv[1]=='finish':
    previous=ROOT/'results/HUMAN_GSE260657_AUTHOR_CELL_LABEL_QC_RECONCILIATION_01_v1/protected_after.json'
    checks=[]
    for r in json.loads(previous.read_text(encoding='utf-8')):
        p=ROOT/r['path']; ok=hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'] and p.stat().st_size==r['bytes']
        checks.append({'path':r['path'],'unchanged_since_previous_review':ok})
    assert all(x['unchanged_since_previous_review'] for x in checks)
    with (OUT/'integrity_receipt.json').open('x',encoding='utf-8') as f: json.dump(checks,f,ensure_ascii=False,indent=2)
    with (OUT/'fetch_log.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'end':datetime.datetime.now(datetime.timezone.utc).isoformat(),'event':'read_only_review_complete','protected_unchanged':len(checks),'expression_read':False,'lists_changed':False})+'\n')
    files=[p for p in OUT.iterdir() if p.is_file()]+[Path(__file__).resolve(),ROOT/'reports/GSE260657_author_supplement_code_followup_20261015.md']
    rows=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]
    with (OUT/'output_manifest.json').open('x',encoding='utf-8') as f: json.dump(rows,f,ensure_ascii=False,indent=2)
    print('COMPLETE',len(rows),'artifacts;',len(checks),'prior protected inputs unchanged')
