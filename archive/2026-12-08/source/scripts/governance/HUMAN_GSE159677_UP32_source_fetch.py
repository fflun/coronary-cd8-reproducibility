"""Small public source retrieval only; no expression downloads or analysis."""
import sys,json,hashlib,urllib.request,urllib.parse,time,csv
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE159677_UP32_READINESS_01_v1'
SRC=RUN/'sources';SRC.mkdir(parents=True,exist_ok=True)
def log(**kw):
    with (RUN/'source_fetch.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),**kw))+'\n')
def fetch(url,name,md5=None):
    p=SRC/name
    if p.exists():
        b=p.read_bytes()
        if md5: assert hashlib.md5(b).hexdigest()==md5
        print('REUSE',name,len(b));return
    for attempt in (1,2):
        log(event='start',url=url,name=name,attempt=attempt)
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'AcademicMetadataAudit/1.0'})
            with urllib.request.urlopen(req,timeout=40) as r:
                b=r.read(8_000_001);assert len(b)<=8_000_000,'source too large'
            if md5: assert hashlib.md5(b).hexdigest()==md5,'publisher MD5 mismatch'
            p.write_bytes(b)
            log(event='complete',url=url,name=name,attempt=attempt,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest())
            print(name,len(b));return
        except Exception as e:
            log(event='error',url=url,name=name,attempt=attempt,error=str(e))
            if attempt==2 or isinstance(e,AssertionError) or getattr(e,'code',None) in (401,403):raise
            time.sleep(60)
mode=sys.argv[1]
if mode=='index':
    fetch('https://api.github.com/repos/jha14/PRDM1_Tcell_atherosclerosis/git/trees/cdfd8a71aaf941916388d31f508e9d4896321323?recursive=1','github_tree.json')
    fetch('https://zenodo.org/api/records/15852128','zenodo_record.json')
elif mode in ('genes','gsea','go'):
    meta=json.loads((SRC/'zenodo_record.json').read_text())
    key={'genes':'genes.rds','gsea':'gsea_wgcna.rds','go':'GO_result_UP.rds'}[mode]
    f=next(x for x in meta['files'] if x['key']==key)
    fetch(f['links']['self'],key,f['checksum'].split(':')[1])
elif mode=='aliases':
    mapping=list(csv.DictReader((RUN/'source_symbol_entrez_map.csv').open(encoding='utf-8-sig')))
    missing=[r['gene'] for r in csv.DictReader((ROOT/'results/tables/HUMAN-GSE159677-UP32-READINESS-01_v1_gene_mapping.csv').open(encoding='utf-8-sig')) if r['n_rows']=='0']
    ids=[]
    for g in missing:
        rows=[r for r in mapping if r['gene_symbol']==g];assert len(rows)==1
        if rows[0]['gene_entrez'].isdigit():ids.append(rows[0]['gene_entrez'])
    fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&retmode=json&id='+','.join(ids),'ncbi_missing_valid29_gene_summary.json')
elif mode=='missing-search':
    names=['FLJ33590','LOC150383','LOC158830','LOC728358','MGC26718','MGC33556']
    term='('+ ' OR '.join('"'+g+'"[All Fields]' for g in names)+') AND 9606[Taxonomy ID]'
    fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&retmode=json&retmax=100&term='+urllib.parse.quote(term),'ncbi_missing6_search.json')
elif mode=='missing-summary':
    ids=json.loads((SRC/'ncbi_missing6_search.json').read_text())['esearchresult']['idlist']
    if ids:fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&retmode=json&id='+','.join(ids),'ncbi_missing6_summary.json')
elif mode=='missing-individual':
    for g in ['FLJ33590','LOC150383','LOC158830','LOC728358','MGC26718','MGC33556']:
        term='"'+g+'"[All Fields] AND 9606[Taxonomy ID]'
        fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&retmode=json&retmax=100&term='+urllib.parse.quote(term),'ncbi_search_'+g+'.json')
        time.sleep(.4)
else:
    name=mode
    assert name.startswith('codes/') and name.endswith('.R')
    fetch('https://raw.githubusercontent.com/jha14/PRDM1_Tcell_atherosclerosis/cdfd8a71aaf941916388d31f508e9d4896321323/'+name,Path(name).name)
