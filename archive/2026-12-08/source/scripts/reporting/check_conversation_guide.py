from pathlib import Path
import json, hashlib
import pypdfium2 as pdfium
from PIL import Image, ImageDraw
from docx import Document

base=Path('C:/Users/CYZ20/Documents/单细胞测序/reports/导师汇报_三条路线_20261022_v1/对话整理与汇报手册')
out=base/'render'
pdf=pdfium.PdfDocument(str(out/'internal_review.pdf'))
pages=[]
texts=[]
for i,page in enumerate(pdf):
    im=page.render(scale=1.25).to_pil().convert('RGB')
    p=out/f'page_{i+1:03d}.png'; im.save(p); pages.append(p)
    texts.append(page.get_textpage().get_text_range())
for start in range(0,len(pages),12):
    sheet=Image.new('RGB',(1600,2280),'#dddddd'); draw=ImageDraw.Draw(sheet)
    for j,p in enumerate(pages[start:start+12]):
        im=Image.open(p); im.thumbnail((390,540))
        x=(j%4)*400+(400-im.width)//2; y=(j//4)*760+28
        sheet.paste(im,(x,y)); draw.text(((j%4)*400+12,(j//4)*760+7),f'Page {start+j+1}',fill='black')
    sheet.save(out/f'contact_{start+1:03d}.jpg')
docx=next(base.glob('*.docx')); doc=Document(docx)
report={'pages':len(pdf),'images':len(doc.inline_shapes),'tables':len(doc.tables),
        'short_pages':[{'page':i+1,'length':len(t.strip()),'text':t[:200]} for i,t in enumerate(texts) if len(t.strip())<100],
        'page_text':[{'page':i+1,'length':len(t.strip()),'first':t[:100],'last':t[-160:]} for i,t in enumerate(texts)]}
(out/'layout_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
(out/'page_text.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(texts)),encoding='utf8')
m=json.loads((base/'制作记录.json').read_text(encoding='utf8'))
m['sha256']=hashlib.sha256(docx.read_bytes()).hexdigest(); m['layout']=report
(base/'制作记录.json').write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in report.items() if k!='page_text'},ensure_ascii=True))
