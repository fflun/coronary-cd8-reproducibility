"""Normalize saved official HTML for auditable local reading; no new retrieval."""
from html.parser import HTMLParser
from pathlib import Path
import json
import re
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01'
class Parse(HTMLParser):
    def __init__(self):super().__init__();self.text=[];self.links=[];self.skip=0
    def handle_starttag(self,tag,attrs):
        if tag in ['script','style']:self.skip+=1
        if tag=='a':
            a=dict(attrs)
            if a.get('href'):self.links.append(a['href'])
        if tag in ['p','div','section','h1','h2','h3','tr','li']:self.text.append('\n')
    def handle_endtag(self,tag):
        if tag in ['script','style']:self.skip-=1
        if tag in ['p','h1','h2','h3','tr','li']:self.text.append('\n')
    def handle_data(self,data):
        if not self.skip:self.text.append(data)
p=Parse();p.feed((RUN/'sources/S03.payload').read_text(encoding='utf-8'))
lines=[re.sub(r'\s+',' ',s).strip() for s in ''.join(p.text).splitlines() if s.strip()]
with (RUN/'sources/S03_readable.txt').open('x',encoding='utf-8') as f:f.write('\n'.join(lines)+'\n')
links=sorted(set(x for x in p.links if any(k in x.lower() for k in ['supplement','github','zenodo','figshare','adx1736','osf.io'])))
with (RUN/'sources/S03_relevant_links.json').open('x',encoding='utf-8') as f:json.dump(links,f,indent=2)
print(json.dumps(links,indent=2))
