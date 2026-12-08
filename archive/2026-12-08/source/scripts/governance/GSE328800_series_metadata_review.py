"""Read bounded GEO metadata only; no supplementary expression files are fetched."""
import sys,json,time,re,hashlib,urllib.request,urllib.error,csv
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path('results/GSE328800_SERIES_METADATA_REVIEW_20261015')
ROOT.mkdir(parents=True,exist_ok=True)
def log(**d):
    with (ROOT/'requests.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'time':datetime.now(timezone.utc).isoformat(),**d})+'\n')
def retrieve(url,dest,soft=False):
    if dest.exists(): return dest.read_text(encoding='utf-8')
    for attempt in (1,2):
        log(event='start',url=url,attempt=attempt)
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'metadata-only-source-review'}),timeout=45) as r:
                if int(r.headers.get('Content-Length',0))>5000000: raise ValueError('size cap')
                b=r.read(5000001)
                if len(b)>5000000: raise ValueError('size cap')
                t=b.decode('utf-8')
                if soft and not re.search(r'\^(SERIES|SAMPLE) = ',t): raise ValueError('not SOFT metadata')
                dest.write_bytes(b)
                log(event='success',url=url,status=r.status,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
                return t
        except urllib.error.HTTPError as e:
            log(event='http_error_stop',url=url,status=e.code);raise
        except (urllib.error.URLError,TimeoutError) as e:
            log(event='connection_error',url=url,attempt=attempt,error=str(e))
            if attempt==2: raise
            log(event='one_retry_after_60s');time.sleep(60)
        except Exception as e:
            log(event='validation_error_stop',url=url,error=str(e));raise
def fetch(acc,target='self',view='full'):
    url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={target}&form=text&view={view}'
    return retrieve(url,ROOT/f'{acc}_{target}_{view}.txt',True)
def audit():
    series=['GSE347395','GSE328800','GSE329169','GSE328970','GSE347104']
    summaries=[]; samples=[]; attachments=[]; hits=[]
    pattern=re.compile(r'\bHF\b|\bICM\b|\bNICM\b|ischemi|clinical|demograph|donor|patient|T1055|T1133|T1149|T1106|T1182|1127|supplementary.?table',re.I)
    for acc in series:
        t=fetch(acc)
        field=lambda k:' | '.join(re.findall('^!Series_'+k+r' = (.*)$',t,re.M))
        summaries.append({'GSE':acc,'title':field('title'),'relations':field('relation'),'GSM_count':len(re.findall('^!Series_sample_id = ',t,re.M)),'last_update':field('last_update_date')})
        for line in t.splitlines():
            if pattern.search(line) and not 'contact_' in line: hits.append({'series':acc,'GSM':'','line':line})
            if line.startswith('!Series_supplementary_file = '): attachments.append({'series':acc,'GSM':'','file':line.split(' = ',1)[1],'action':'LISTED_NOT_DOWNLOADED'})
        base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/suppl/'
        listing=retrieve(base,ROOT/f'{acc}_suppl_index.html')
        print(acc,'SUPPLEMENT_INDEX',re.sub('<[^>]+>',' ',listing)[-3500:])
        if 'filelist.txt' in listing:
            ft=retrieve(base+'filelist.txt',ROOT/f'{acc}_filelist.txt')
            print(acc,'FILELIST',ft[:4000])
        if acc=='GSE347395': continue
        st=fetch(acc,'gsm','brief')
        for block in re.split(r'(?=\^SAMPLE = )',st):
            m=re.match(r'\^SAMPLE = (GSM\d+)',block)
            if not m: continue
            gsm=m.group(1)
            sf=lambda k:' | '.join(re.findall('^!Sample_'+k+r' = (.*)$',block,re.M))
            samples.append({'series':acc,'GSM':gsm,'title':sf('title'),'source':sf('source_name_ch1'),'characteristics':sf('characteristics_ch1'),'description':sf('description'),'molecule':sf('molecule_ch1'),'relations':sf('relation'),'clinical_group':'NA','patient_bridge':'NA'})
            for line in block.splitlines():
                if pattern.search(line) and not 'contact_' in line: hits.append({'series':acc,'GSM':gsm,'line':line})
                if line.startswith('!Sample_supplementary_file'):
                    attachments.append({'series':acc,'GSM':gsm,'file':line.split(' = ',1)[1],'action':'LISTED_NOT_DOWNLOADED'})
    for name,rows in [('series_inventory',summaries),('gsm_sample_audit',samples),('attachment_inventory',attachments),('clinical_keyword_evidence',hits)]:
        with (ROOT/f'{name}.csv').open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    log(event='audit_complete',series=len(series),GSM=len(samples),expression_read=False)
    print('SUMMARY',json.dumps(summaries))
if __name__=='__main__':
    if sys.argv[1:]==['--closeout']:
        rows=list(csv.DictReader((ROOT/'gsm_sample_audit.csv').open(encoding='utf-8-sig')))
        parent=re.findall(r'^!Series_sample_id = (GSM\d+)',(ROOT/'GSE347395_self_full.txt').read_text(),re.M)
        assert len(rows)==len(set(r['GSM'] for r in rows))==123
        assert set(parent)==set(r['GSM'] for r in rows)
        for f,h in [('PROJECT_CURRENT.md','6a4a57cbae6b54480c77d656dc09c14a2973abdaa976779281fa02695b91469f'),('STATUS.md','d674cc9062d7a67e02035b51b10fc66fb87ba70d2478dd5f7d89076cc3c0deb0')]:
            actual=hashlib.sha256(Path(f).read_bytes()).hexdigest()
            assert actual==h
            log(event='state_file_unchanged',file=f,sha256=actual)
        log(event='closure_pass',unique_gsm=123,parent_child_difference=0,expression_read=False,large_matrix_download=False,initial_web_open='internal_error_no_content',official_metadata_requests='successful')
        files=[p for p in ROOT.iterdir() if p.is_file() and p.name!='output_manifest.csv']+[Path(__file__),Path('reports/GSE328800_SUPERSERIES_HF_REVIEW_20261015.md')]
        with (ROOT/'output_manifest.csv').open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
            for p in files:
                b=p.read_bytes();w.writerow({'path':str(p),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()})
        print('COMPLETE',len(files),'hashed artifacts; no scientific state changes');sys.exit()
    if sys.argv[1:]==['--audit']:
        audit();sys.exit()
    for acc in sys.argv[1:]:
        txt=fetch(acc)
        print('\n'.join(x for x in txt.splitlines() if re.match(r'!Series_(title|relation|supplementary_file|type|overall_design)',x)))
