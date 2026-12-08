"""Open-access article XML / explicitly listed small metadata only; no matrices."""
from pathlib import Path
import datetime, hashlib, json, time, urllib.request, urllib.error, xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1'
DEST=OUT/'sources'
def get(url,name):
    p=DEST/name
    if p.exists(): return p
    for attempt in (1,2):
        start=datetime.datetime.now(datetime.timezone.utc).isoformat()
        fatal=False
        try:
            with urllib.request.urlopen(url,timeout=40) as r: data=r.read(8*1024*1024+1)
            if len(data)>8*1024*1024: raise ValueError('sidecar size cap')
            p.write_bytes(data)
            entry={'url':url,'start':start,'end':datetime.datetime.now(datetime.timezone.utc).isoformat(),'attempt':attempt,'status':'OK','bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
        except Exception as e:
            entry={'url':url,'start':start,'end':datetime.datetime.now(datetime.timezone.utc).isoformat(),'attempt':attempt,'status':'ERROR','error':str(e)}
            fatal=isinstance(e,(ValueError,urllib.error.HTTPError))
        with (OUT/'sidecar_requests.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(entry)+'\n')
        if entry['status']=='OK':return p
        if fatal or attempt==2:return None
        time.sleep(60)
    return None
if __name__=='__main__':
    path=get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9729230/fullTextXML','PMC9729230.xml')
    if path:
        tree=ET.parse(path)
        for tag in ('sec','supplementary-material','ext-link'):
            for e in tree.iter(tag):
                txt=' '.join(e.itertext());links=[x.attrib for x in e.iter() if any('href' in k for k in x.attrib)]
                if (tag=='sec' and any(w in txt[:100].lower() for w in ('data availability','code availability'))) or tag=='supplementary-material' or (tag=='ext-link' and any(w in txt.lower() for w in ('github','figshare','zenodo'))):
                    print(json.dumps({'tag':tag,'text':txt[:3000],'links':links},ensure_ascii=False))
