"""Metadata-only public-source inventory. Never reads expression matrices/RDS.
Requests are cached, size-capped, and logged. No automatic retries.
"""
import argparse, csv, hashlib, json, time, urllib.request, urllib.parse
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1'
OUT.mkdir(parents=True, exist_ok=True)
SRC = OUT / 'sources'
SRC.mkdir(exist_ok=True)
CAP = 8_000_000

def fetch(url, name):
    dest = SRC / name
    if dest.exists():
        return dest.read_bytes()
    start = datetime.now(timezone.utc).isoformat()
    rec = dict(url=url, path=str(dest.relative_to(ROOT)), started_utc=start)
    try:
        req = urllib.request.Request(url, headers={'User-Agent':'Public-metadata-audit/1.0'})
        with urllib.request.urlopen(req, timeout=35) as r:
            data = r.read(CAP + 1)
            if len(data) > CAP:
                raise ValueError('METADATA_SIZE_CAP_EXCEEDED')
            rec.update(status=r.status, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
        dest.write_bytes(data)
    except Exception as e:
        rec.update(status='ERROR', error=str(e))
        data = None
    rec['ended_utc'] = datetime.now(timezone.utc).isoformat()
    with (OUT / 'source_requests.jsonl').open('a', encoding='utf-8') as f:
        f.write(json.dumps(rec, ensure_ascii=False)+'\n')
    print(json.dumps(rec, ensure_ascii=False), flush=True)
    return data

def search():
    queries = {
      'coronary': '(coronary OR "cardiac allograft vasculopathy")',
      'carotid': '(carotid OR endarterectomy)',
      'aorta': '(aorta OR aortic)',
      'peripheral': '(femoral OR "peripheral artery" OR "lower extremity" OR infrapopliteal)',
      'atherosclerosis': '(atherosclerosis OR atherosclerotic OR "normal artery")'
    }
    rows=[]
    for key, terms in queries.items():
        q=f'{terms} AND ("single cell" OR "single-cell" OR "single nucleus" OR "single-nucleus" OR scRNA OR snRNA OR "CITE-seq") AND "Homo sapiens"[Organism] AND gse[Entry Type] AND ("1900/01/01"[PDAT] : "2026/09/22"[PDAT])'
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(dict(db='gds',term=q,retmode='json',retmax=1000))
        data=fetch(url, f'esearch_gds_{key}.json')
        if data:
            obj=json.loads(data); res=obj.get('esearchresult',{})
            rows.append(dict(block=key,query=q,count=res.get('count'),ids=res.get('idlist',[]),url=url))
        time.sleep(0.5)
    (OUT/'systematic_search.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
    ids=sorted(set(x for r in rows for x in r['ids']))
    for i in range(0,len(ids),100):
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(dict(db='gds',id=','.join(ids[i:i+100]),retmode='json'))
        fetch(url,f'esummary_gds_{i//100}.json'); time.sleep(0.5)

def geo(ids):
    import gzip
    for gse in ids:
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{gse}_family.soft.gz'
        data=fetch(url, f'{gse}_family.soft.gz')
        if data:
            txt=gzip.decompress(data).decode('utf-8',errors='replace')
            if len(txt)>40_000_000: raise ValueError('EXPANDED_METADATA_SIZE_CAP')
            # Retain metadata only; never retain matrix table payloads.
            lines=[x for x in txt.splitlines() if x.startswith(('!Series_', '!Sample_', '^SERIES', '^SAMPLE')) and not x.startswith(('!Sample_contact_', '!Series_contact_'))]
            (SRC/f'{gse}_metadata.txt').write_text('\n'.join(lines),encoding='utf-8')
        time.sleep(0.35)

def additional_search():
    scopes={
     'pubmed': '(atherosclerosis OR carotid OR "coronary artery" OR "aortic wall" OR "femoral artery" OR "allograft vasculopathy") AND ("single-cell" OR "single-nucleus" OR "CITE-seq") AND (human OR patient) AND ("1900/01/01"[Date - Publication] : "2026/09/22"[Date - Publication])',
     'sra': '(carotid OR "coronary artery" OR atherosclerosis OR "aortic wall" OR "femoral artery" OR "peripheral artery" OR "allograft vasculopathy") AND ("single cell" OR "single-cell" OR "single nucleus" OR "single-nucleus" OR "CITE-seq" OR scRNA) AND "Homo sapiens"[Organism] AND ("1900/01/01"[Publication Date] : "2026/09/22"[Publication Date])'
    }
    for db,q in scopes.items():
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(dict(db=db,term=q,retmode='json',retmax=5000))
        data=fetch(url,f'esearch_{db}.json')
        if not data: continue
        ids=json.loads(data).get('esearchresult',{}).get('idlist',[])
        for i in range(0,len(ids),100):
            url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(dict(db=db,id=','.join(ids[i:i+100]),retmode='json'))
            fetch(url,f'esummary_{db}_{i//100}.json');time.sleep(0.4)

def parse_sources():
    parsed={}
    for f in SRC.glob('GSE*_metadata.txt'):
        series={}; samples=[]; current=series
        for line in f.read_text(encoding='utf-8').splitlines():
            if line.startswith('^SAMPLE = '):
                current={'gsm':[line.split(' = ',1)[1]]}; samples.append(current)
            elif line.startswith('!') and ' = ' in line:
                k,v=line[1:].split(' = ',1); k=k.removeprefix('Series_').removeprefix('Sample_')
                current.setdefault(k,[]).append(v)
        parsed[f.name.split('_')[0]]=dict(series=series,samples=samples)
    (OUT/'parsed_geo_metadata.json').write_text(json.dumps(parsed,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Parsed',len(parsed),'series')

def articles():
    parse_sources()
    obj=json.loads((OUT/'parsed_geo_metadata.json').read_text(encoding='utf-8'))
    ids=sorted(set(x for o in obj.values() for x in o['series'].get('pubmed_id',[])))
    for i in range(0,len(ids),50):
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(dict(db='pubmed',id=','.join(ids[i:i+50]),retmode='xml'))
        fetch(url,f'linked_pubmed_{i//50}.xml');time.sleep(.4)
    for pmc in ['PMC10978277','PMC11634783','PMC12423310']:
        fetch(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML',f'{pmc}.xml');time.sleep(.4)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('mode');p.add_argument('ids',nargs='*');a=p.parse_args()
    if a.mode=='search': search()
    elif a.mode=='geo': geo(a.ids)
    elif a.mode=='additional': additional_search()
    elif a.mode=='parse': parse_sources()
    elif a.mode=='articles': articles()
