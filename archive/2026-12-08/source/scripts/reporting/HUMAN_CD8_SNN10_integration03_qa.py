"""Layout/manifest QA only; no scientific computations."""
from pathlib import Path
import csv,hashlib,json,re
from PIL import Image,ImageOps,ImageDraw
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[2];TAG='HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
OUT=ROOT/'reports'/f'{TAG}_v3';FIG=ROOT/'results/figures'/f'{TAG}_v3';Q=OUT/'visual_qa'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((OUT/'layout_receipt.json').read_text(encoding='utf-8'))
assert all(sha(ROOT/s['path'])==s['sha256'] for s in r['sources'])
md=(OUT/'Results_中英与图注.md').read_text(encoding='utf-8')
links=re.findall(r'\]\(([^)]+)\)',md);assert all((OUT/p).resolve().exists() for p in links)
for name,n in [('三张主图与补充图_阅读版.pdf',12),('Results_中英与图注_阅读版.pdf',10)]:assert len(PdfReader(OUT/name).pages)==n
texts=[p.extract_text() for p in PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages]
assert all(texts)
for s in ['0.294507','0.015097','0.018484','0.003037','0.017014','sample37','Figure 2.','Figure S5.']:assert s in '\n'.join(texts),s
(Q/'page_text_audit.json').write_text(json.dumps([dict(page=i+1,characters=len(t),starts=t[:110],ends=t[-110:]) for i,t in enumerate(texts)],ensure_ascii=False,indent=2),encoding='utf-8')
for prefix in ['fig','text']:
 files=sorted(Q.glob(prefix+'-*.png'))
 assert len(files)==(12 if prefix=='fig' else 10)
 for start in range(0,len(files),4):
  im=Image.new('RGB',(1500,2140),'#dce2e7');d=ImageDraw.Draw(im)
  for j,p in enumerate(files[start:start+4]):
   src=Image.open(p).convert('RGB');src.thumbnail((730,1010));x=(j%2)*750+(750-src.width)//2;y=(j//2)*1070+35
   im.paste(src,(x,y));d.text(((j%2)*750+15,(j//2)*1070+12),p.name,fill='black')
  im.save(Q/f'contact_{prefix}_{start//4+1}.jpg',quality=92)
print(json.dumps(dict(sources_unchanged=len(r['sources']),links=len(links),figure_pages=12,text_pages=10),ensure_ascii=False))
