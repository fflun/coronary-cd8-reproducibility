"""Read-only source extraction and reading-artifact assembly; no research analysis."""
from pathlib import Path
import hashlib, json, re
import pymupdf
from PIL import Image, ImageOps, ImageDraw

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports' / '罗仁飞论文_全文精读_20261021'
SRC = ROOT / 'references' / '403007220014_罗仁飞_学位论文.pdf'
OUT.mkdir(exist_ok=True)
(OUT / 'assets').mkdir(exist_ok=True)
(OUT / '核验').mkdir(exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
guard = [SRC, ROOT/'PROJECT_CURRENT.md', ROOT/'STATUS.md']
receipt_path = OUT/'核验'/'source_fingerprints.json'
if not receipt_path.exists():
    receipt_path.write_text(json.dumps({str(p):sha(p) for p in guard}, ensure_ascii=False, indent=2),encoding='utf-8')
d = pymupdf.open(SRC)
pages, blocks, assets = [], [], []
romans = ['I','II','III','IV','V','VI','VII','VIII','IX','X','XI','XII','XIII','XIV','XV']
for i,p in enumerate(d):
    n=i+1
    label = '封面' if n==1 else romans[n-2] if n<=16 else str(n-16)
    txt=p.get_text()
    txt=re.sub(r'[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}', '[联系邮箱省略]', txt)
    pages.append(dict(id=f'P{n:03}',pdf_page=n,printed_page=label,text=txt))
    for b in p.get_text('blocks'):
        if b[6]!=0 or b[1]<100 or b[3]>740: continue
        t=re.sub(r'[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}', '[联系邮箱省略]', b[4]).strip()
        if not t: continue
        blocks.append(dict(id=f'S{len(blocks)+1:04}',page=n,printed_page=label,bbox=list(b[:4]),type='text',original=t,language='en' if 7<=n<=11 else 'zh',reading_order=len(blocks)+1,confidence='text-layer; figure labels require image'))

fig_pages=[38,39,40,41,42,43,45,46,47,48,50,51,51,53,54,55,57,59,60,61,62,64]
for k,n in enumerate(fig_pages,1):
    p=d[n-1]; infos=p.get_image_info()
    if n==51:
        infos=[q for q in infos if (q['bbox'][1]<400 if k==12 else q['bbox'][1]>400)]
    rect=pymupdf.Rect(infos[0]['bbox'])
    for q in infos[1:]: rect |= pymupdf.Rect(q['bbox'])
    name=f'fig_3_{k:02}.png'
    p.get_pixmap(matrix=pymupdf.Matrix(2.6,2.6),clip=rect,alpha=False).save(OUT/'assets'/name)
    after=[b for b in p.get_text('blocks') if b[6]==0 and b[1]>=rect.y1-3 and b[1]<740]
    after.sort(key=lambda b:(b[1],b[0]))
    cap=[]; begun=False
    for b in after:
        t=b[4].strip()
        if not begun and re.match(r'图\s*3\.'+str(k)+r'(?:\s|$)',t): begun=True
        if begun:
            if re.match(r'(?:3\.[1-4]|为了|我们|通过|此前|最后|不同类型|既往研究)',t) and cap: break
            cap.append(t)
    assets.append(dict(id=f'F{k:03}',kind='figure',label=f'图3.{k}',page=n,printed_page=str(n-16),path='assets/'+name,bbox=list(rect),caption='\n'.join(cap),caption_id=f'C{k:03}',crop_confidence='embedded image bounding boxes; rendered in original layout'))

tables=[('2.1',20,414,505),('2.2',21,129,558),('2.3',21,626,731),('2.3',22,105,732),('2.3',23,105,732),('2.3',24,105,732),('2.4',25,563,704),('2.5',26,217,329),('2.6',26,480,566),('2.7',27,131,242),('2.8',30,233,535),('2.9',31,271,730),('2.10',32,585,734),('2.10',33,104,180),('3.1',63,475,684)]
for j,(label,n,y0,y1) in enumerate(tables,1):
    name=f'table_{label.replace(".","_")}_p{n:03}.png'
    rect=pymupdf.Rect(88,y0,508,y1)
    d[n-1].get_pixmap(matrix=pymupdf.Matrix(2.4,2.4),clip=rect,alpha=False).save(OUT/'assets'/name)
    assets.append(dict(id=f'T{j:03}',kind='table',label='表'+label,page=n,printed_page=str(n-16),path='assets/'+name,bbox=list(rect),caption='表'+label+'（跨页表按原页分段）',crop_confidence='manual bounds checked against text and page'))

sm=dict(source=str(SRC),sha256=sha(SRC),total_pages=len(d),scope='用户提供的中文论文；全文原文回查及中文教学解读，不做重复翻译或新科学分析',pages=pages,blocks=blocks,assets=assets)
(OUT/'source_map.json').write_text(json.dumps(sm,ensure_ascii=False,indent=2),encoding='utf-8')

# Contact sheets are verification aids, not reconstructed scientific figures.
for start in range(0,len(assets),6):
    sheet=Image.new('RGB',(1200,1380),'#eeeeee'); draw=ImageDraw.Draw(sheet)
    for z,a in enumerate(assets[start:start+6]):
        im=Image.open(OUT/a['path']).convert('RGB'); im.thumbnail((576,420))
        x=(z%2)*600+12; y=(z//2)*460+28
        sheet.paste(im,(x,y)); draw.text((x,y-20),f"{a['id']} PDF {a['page']} {a['path']}",fill='black')
    sheet.save(OUT/'核验'/f'contact_{start//6+1}.jpg',quality=90)
print(json.dumps(dict(pages=len(pages),blocks=len(blocks),figures=22,table_segments=len(tables),out=str(OUT)),ensure_ascii=False))
