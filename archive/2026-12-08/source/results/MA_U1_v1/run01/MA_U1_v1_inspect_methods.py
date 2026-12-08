"""Display bounded method/source text and linked publication metadata only."""
import re,html,xml.etree.ElementTree as ET,sys
from pathlib import Path
base=Path(__file__).resolve().parents[2]/'results/MA_U1_v1/run01/source_cache'
for name in ['Wang_methods.html','Lavillegrand_methods.html']:
    if len(sys.argv)>1 and sys.argv[1] not in name:continue
    raw=(base/name).read_text(encoding='utf-8')
    raw=re.sub(r'<(script|style)\b.*?</\1>','',raw,flags=re.S|re.I)
    text=html.unescape(re.sub('<[^>]*>',' ',raw));text=re.sub(r'\s+',' ',text)
    print('\nSOURCE',name,'bytes',len(raw))
    for phrase in ['Three separate','Three separated','Single-cell RNA-seq','Single cell RNA-seq of aortic leukocytes','78–85','78-85','8 weeks','16 weeks','continuous diet','Continuous diet']:
        start=text.lower().find(phrase.lower())
        if start>=0:print('\nLOCATOR',phrase,'\n',text[max(0,start-300):start+2800])
if len(sys.argv)==1:
    root=ET.fromstring((base/'publications.xml').read_bytes())
    for x in root.findall('.//result'):print({k:x.findtext(k) for k in ['id','pmcid','title','authorString','pubYear','doi']})
    print((base/'GSE97310_readme.txt').read_text())
