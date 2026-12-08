"""Bounded source retrieval for method review; never reads expression/RDS or executes author code."""
from pathlib import Path
import json, hashlib, urllib.request, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports' / 'sources' / 'HUMAN-TPEX-METHOD-COMPARISON-01_v1'
OUT.mkdir(parents=True, exist_ok=True)
def get(url):
    req = urllib.request.Request(url, headers={'User-Agent':'research-method-review'})
    return urllib.request.urlopen(req, timeout=45).read()
def write(name, data):
    p=OUT/name
    if p.exists():
        if p.read_bytes()!=data: raise RuntimeError('Refuse overwrite: '+str(p))
    else: p.write_bytes(data)
    return {'file':str(p),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
def article(pmc):
    url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML'
    cached=OUT/(pmc+'.xml')
    raw=cached.read_bytes() if cached.exists() else get(url)
    r=ET.fromstring(raw)
    rec=write(pmc+'.xml',raw); rec['url']=url
    txt=[]
    for s in r.findall('.//sec'):
        title=''.join(s.find('title').itertext()) if s.find('title') is not None else ''
        body='\n'.join(''.join(p.itertext()) for p in s.findall('p'))
        txt.append('## '+title+'\n'+body)
    for s in r.findall('.//supplementary-material'):
        txt.append(ET.tostring(s,encoding='unicode'))
    write(pmc+'_sections.txt','\n\n'.join(txt).encode())
    return rec
def repo(name, keep):
    base='https://api.github.com/repos/'+name
    pref=name.replace('/','_')
    cached=OUT/(pref+'_tree.json')
    if cached.exists():
        prior=json.loads(cached.read_text()); commit=prior['commit']; tree=prior['tree']
    else:
        meta=json.loads(get(base)); branch=meta['default_branch']
        commit=json.loads(get(base+'/commits/'+branch))['sha']
        tree=json.loads(get(base+'/git/trees/'+commit+'?recursive=1'))
    recs=[write(pref+'_tree.json',json.dumps({'repo':name,'commit':commit,'tree':tree},ensure_ascii=False,indent=2).encode())]
    for f in tree['tree']:
        p=f['path']
        if f['type']!='blob' or not keep(p): continue
        url=f'https://raw.githubusercontent.com/{name}/{commit}/{p}'
        dest=pref+'__'+p.replace('/','__')
        try:
            b=(OUT/dest).read_bytes() if (OUT/dest).exists() else get(url)
        except Exception as e:
            recs.append({'url':url,'commit':commit,'status':'RETRIEVAL_FAILED','error':str(e)}); continue
        rec=write(dest,b)
        rec.update(url=url,commit=commit,repository=name); recs.append(rec)
        if p.endswith('.ipynb'):
            nb=json.loads(b)
            code='\n\n'.join(f'# NOTEBOOK CELL {i}\n'+''.join(c.get('source',[])) for i,c in enumerate(nb['cells']) if c['cell_type']=='code')
            write(pref+'__'+p.replace('/','__')+'.code.txt',code.encode())
    return recs
if __name__=='__main__':
    manifest=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures={pmc:pool.submit(article,pmc) for pmc in ['PMC8137700','PMC9729230','PMC12520982']}
        for pmc,fut in futures.items():
            try: manifest.append(fut.result())
            except Exception as e: manifest.append({'source':pmc,'status':'RETRIEVAL_FAILED','error':str(e)})
    for name,keep in [
        ('zgyaru/anti-PD1_ESCC',lambda p:p=='README.md' or p in ['scripts/Clustering.ipynb','scripts/SC_geneSets_analyses.ipynb']),
        ('carmonalab/ProjecTILs',lambda p:p in ['README.md','DESCRIPTION'] or p.startswith('R/') and any(w in p.lower() for w in ['project','predict','classif','filter']))]:
        manifest.extend(repo(name,keep))
    manifest.append(write('source_note_snapshot.md',Path(r'C:/Users/CYZ20/Documents/Codex/2026-09-10/realtime-voice-chat-2/outputs/Tpex生信识别_论文与现有方法初步对照_20260911.md').read_bytes()))
    for p in [ROOT/'STATUS.md',*[ROOT/'scripts/atlas'/s for s in ['08_cd8_state01.R','09_cd8_identity01.R','10_cd8_target01.R']]]:
        b=p.read_bytes(); manifest.append({'file':str(p),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'mode':'read_only_input'})
    write('source_manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2).encode())
    print(json.dumps({'status':'SOURCE_RETRIEVAL_COMPLETE','records':len(manifest),'output':str(OUT)},ensure_ascii=False))
