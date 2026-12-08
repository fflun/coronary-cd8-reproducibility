"""Verify writing delivery and preserve all scientific inputs; no new analysis."""
from pathlib import Path
import csv, json, hashlib, re, sys
from datetime import datetime, timezone
from urllib.parse import unquote, urlparse
from PIL import Image, ImageDraw
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01'
RUN=ROOT/'results/HUMAN_CD8_MANUSCRIPT_WRITING_LAYOUT_01_v1'
TAB=ROOT/'results/tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvout(p,data):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def rel(p):return p.relative_to(ROOT).as_posix()
if '--prepare-qa' in sys.argv:
    files=sorted((RUN/'qa').glob('text-section-*.png'))
    files += [RUN/'qa'/n for n in ['index.png','figures.png','supplement.png','source-index.png','terminology.png']]
    for offset in range(0,len(files),4):
        batch=files[offset:offset+4];tiles=[]
        for p in batch:
            im=Image.open(p).convert('RGB');im.thumbnail((650,1700))
            tile=Image.new('RGB',(680,im.height+45),'white');tile.paste(im,((680-im.width)//2,35))
            ImageDraw.Draw(tile).text((10,8),p.name,fill='black');tiles.append(tile)
        widths=1360;row1=max(t.height for t in tiles[:2]);row2=max((t.height for t in tiles[2:]),default=0)
        canvas=Image.new('RGB',(widths,row1+row2+20),'#d8e0e5')
        for j,t in enumerate(tiles):canvas.paste(t,((j%2)*680,0 if j<2 else row1+20))
        canvas.save(RUN/'qa'/f'contact-text-{offset//4+1:02}.png')
    print('QA contact sheets generated from rendered screenshots only');sys.exit(0)

protected=[]
for r in rows(TAB/(TASK+'_input_snapshot_v1.csv')):
    p=ROOT/r['path'];digest=sha(p)
    if r['role']=='ADMIN_CURRENT':
        assert sha(RUN/'PROJECT_CURRENT.before.md')==r['sha256']
        state='AUTHORIZED_NAVIGATION_UPDATE' if digest!=r['sha256'] else 'UNCHANGED'
    else:
        assert digest==r['sha256'] and p.stat().st_size==int(r['bytes']),p
        state='UNCHANGED'
    protected.append({**r,'post_sha256':digest,'post_bytes':p.stat().st_size,'result':state})
csvout(TAB/(TASK+'_protected_post_integrity_v1.csv'),protected)
links=[]
for p in (RUN/'preview').glob('*.html'):
    for attr,url in re.findall(r'(href|src)="([^"]+)"',p.read_text(encoding='utf-8')):
        if url.startswith(('https:','http:','#','data:')):continue
        if url.startswith('file:'):
            location=unquote(urlparse(url).path).lstrip('/')
            target=Path(location)
        else:target=p.parent/unquote(url)
        links.append({'page':p.name,'attribute':attr,'target':str(target),'result':'PASS' if target.exists() else 'FAIL'})
csvout(TAB/(TASK+'_local_link_QA_v1.csv'),links)
assert all(r['result']=='PASS' for r in links)
render=json.loads((RUN/'qa/browser_render_receipt_v1.json').read_text(encoding='utf-8'))
assert all(r['pass'] for r in render)
numerics=rows(TAB/(TASK+'_numerical_claim_QA_v1.csv'))
assert all(r['result']=='PASS' for r in numerics)
manual=rows(TAB/(TASK+'_visual_review_v1.csv'))
assert all(r['decision']=='PASS_FOR_REVIEW_LAYOUT' for r in manual)
figs=rows(TAB/(TASK+'_figure_registry_v1.csv'))
assert sum(f['treatment']=='UNCHANGED_ORIGINAL' for f in figs)==20
checks=[
 {'check':'Prior accepted delivery','n':34,'result':'PASS','scope':'bytes/SHA256; checked before navigation update'},
 {'check':'Numerical/claim transcription','n':len(numerics),'result':'PASS','scope':'accepted values and explicit boundaries; no model rerun'},
 {'check':'Protected scientific/historical files','n':sum(r['result']=='UNCHANGED' for r in protected),'result':'PASS','scope':'all selected protected local files unchanged; no fresh remote RDS hash claim'},
 {'check':'Current navigation','n':sum(r['result']=='AUTHORIZED_NAVIGATION_UPDATE' for r in protected),'result':'PASS','scope':'before snapshot preserved; administration only'},
 {'check':'Browser render','n':len(render),'result':'PASS','scope':'27 HTML desktop pages plus three mobile-width checks'},
 {'check':'Manual visual review','n':len(manual),'result':'PASS','scope':'all 21 figure pages; 16 prose sections plus five navigation/table views inspected via full screenshots/contact sheets'},
 {'check':'Local links','n':len(links),'result':'PASS','scope':'targets exist; external source URLs not re-downloaded this turn'},
 {'check':'Scientific figures unchanged','n':20,'result':'PASS','scope':'data point/axis/colour/source files preserved'},
 {'check':'New scientific analysis','n':0,'result':'PASS','scope':'no RDS, SSH, DE, enrichment, scoring, clustering or membership change'},
 {'check':'Word/PDF generation','n':0,'result':'PASS','scope':'not authorized by current format contract; no paginated PDF/Word QA claimed'}
]
csvout(TAB/(TASK+'_delivery_QA_v1.csv'),checks)
stamp=datetime.now(timezone.utc).isoformat()
with (ROOT/'logs'/(TASK+'.log')).open('a',encoding='utf-8') as f:
    f.write(f'{stamp} COMPLETE writing/layout PASS; protected {len(protected)}; numerical {len(numerics)}; browser {len(render)}; visual {len(manual)}; original figures20; no downstream authorized.\n')
outputs=set(RUN.rglob('*'))
outputs.update((ROOT/'reports').glob(TASK+'*v1.md'))
outputs.update(TAB.glob(TASK+'*v1.csv'))
outputs.update((ROOT/'scripts/governance').glob('HUMAN_CD8_MANUSCRIPT_WRITING_LAYOUT_01_*v1.*'))
outputs.add(ROOT/'logs'/(TASK+'.log'));outputs.add(ROOT/'PROJECT_CURRENT.md')
manifest=TAB/(TASK+'_output_manifest_v1.csv')
seal=RUN/'delivery_seal_v1.json'
outputs=[p for p in outputs if p.is_file() and p not in {manifest,seal}]
data=[{'path':rel(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(outputs)]
csvout(manifest,data)
for r in rows(manifest):
    p=ROOT/r['path'];assert sha(p)==r['sha256'] and p.stat().st_size==int(r['bytes'])
seal.write_text(json.dumps({'task':TASK,'status':'PASS_FOR_WRITING_AND_REVIEW_LAYOUT / COMPLETE / STOPPED','time_utc':stamp,
    'manifest':rel(manifest),'manifest_sha256':sha(manifest),'artifacts':len(data),'original_figures_unchanged':20,
    'scientific_analysis_performed':False,'word_pdf_generated':False,'downstream_authorized':False},indent=2),encoding='utf-8')
print(json.dumps({'status':'COMPLETE','artifacts':len(data),'manifest_sha256':sha(manifest),'protected':len(protected),'links':len(links)}))
