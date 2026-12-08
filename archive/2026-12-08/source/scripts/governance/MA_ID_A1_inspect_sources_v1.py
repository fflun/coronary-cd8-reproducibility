"""Inspect only already authorized source methods and metadata; no numeric payload."""
from pathlib import Path
import json,csv,gzip,re,hashlib,urllib.request
from html import unescape
from html.parser import HTMLParser
from xml.etree import ElementTree as ET
R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_A1_v1/run01'
class Text(HTMLParser):
    def __init__(self):super().__init__();self.parts=[]
    def handle_data(self,s):self.parts.append(s)
def html(s):
    p=Text();p.feed(s);return re.sub(r'\s+',' ',unescape(' '.join(p.parts)))
root=ET.parse(O/'source_cache/Wang_methods_live.xml').getroot()
paras=[]
for sec in root.findall('.//sec'):
    title=sec.find('title')
    t=''.join(title.itertext()) if title is not None else ''
    for p in sec.findall('p'):
        tx=''.join(p.itertext())
        if re.search(r'contig|cell ranger|cellranger|TCR sequencing|T cell receptor|V\(D\)J|scTCR|Data availability|HTO|hashtag|paired-end|productive',tx,re.I):
            paras.append({'section':t,'text':tx})
(O/'source_cache/Wang_methods_selected.json').write_text(json.dumps(paras,ensure_ascii=False,indent=2),encoding='utf-8')
print('WANG METHODS SELECTED')
for p in paras: print(p['section']+': '+p['text'][:2200])
print('WANG SUPPLEMENT LINKS (NO DOWNLOAD)')
for el in root.findall('.//supplementary-material'):
    print(ET.tostring(el,encoding='unicode')[:1700])
print('OTHER SOURCE METHODS')
for nm in ['Lavillegrand_methods.html','Winkels2018_cached.html']:
    p=R/'results/MA_U1_v1/run01/source_cache'/nm
    tx=html(p.read_text(encoding='utf-8'))
    found=[]
    for match in re.finditer(r'TotalSeq|CITE-seq|oligonucleotide|antibody-derived|antibody derived|TCR|V\(D\)J',tx,re.I):
        piece=tx[max(0,match.start()-220):match.start()+950]
        if piece not in found:found.append(piece)
    (O/'source_cache'/('selected_'+nm+'.json')).write_text(json.dumps(found,ensure_ascii=False,indent=2),encoding='utf-8')
    print(nm);print('\n'.join(found[:10]))
for acc in ['GSE251907','GSE182950','GSE97310','GSE149069']:
    p=O/'source_cache'/(acc+'_series_metadata.txt')
    if not p.exists():
        # One permitted retry for TLS handshake failure; metadata endpoint unchanged.
        url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full'
        try:
            with urllib.request.urlopen(url,timeout=35) as r:b=r.read(5_000_001)
            assert len(b)<5_000_000;p.write_bytes(b)
            (O/'source_cache'/(acc+'_retry_record.json')).write_text(json.dumps({'url':url,'reason':'one retry after TLS handshake timeout','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}),encoding='utf-8')
        except Exception as exc:
            (O/'source_cache'/(acc+'_retry_record.json')).write_text(json.dumps({'url':url,'reason':'one retry after TLS handshake timeout','error':str(exc)}),encoding='utf-8')
    if p.exists():
        text=p.read_text(encoding='utf-8');print(acc+' metadata');print(text[:6500])
    # Registered compressed SOFT caches are metadata only (no expression table).
    cache=R/'results/MA_U1_v1/run01/source_cache'/(acc+'_family.soft.gz')
    tx=gzip.open(cache,'rt',encoding='utf-8').read()
    assert '!sample_table_begin' not in tx.lower(),'Numeric SOFT section not allowed'
    sel=[ln for ln in tx.splitlines() if re.search(r'TCR|V\(D\)J|TotalSeq|CITE|antibody|data_processing|extract_protocol|library_strategy|supplementary_file',ln,re.I)]
    (O/'source_cache'/(acc+'_cached_metadata_selected.txt')).write_text('\n'.join(sel),encoding='utf-8')
    print('CACHE RELEVANT: '+'\n'.join(sel)[:3500])
