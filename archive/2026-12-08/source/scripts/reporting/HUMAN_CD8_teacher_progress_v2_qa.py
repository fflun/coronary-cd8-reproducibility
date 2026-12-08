"""Presentation/package QA only. No research expression or statistical analysis."""
from pathlib import Path
import json, hashlib, zipfile, re, csv
from xml.etree import ElementTree as ET
from PIL import Image
from pypdf import PdfReader
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
TASK=ROOT/'reports/导师汇报_20261021_v2'
WORK=TASK/'制作'; OUT=TASK/'成品'
deck=OUT/'人源动脉CD8_导师进展汇报_v2.pptx'
old=ROOT/'reports/导师汇报_20261021_v1/成品_20261021/单细胞科研全流程汇报_20261021_放映版.pptx'
NS={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
def txt(x): return [''.join(e.itertext()) for e in ET.fromstring(x).findall('.//a:t',NS)]
checks=[]
with zipfile.ZipFile(deck) as z, zipfile.ZipFile(old) as oz:
    slides=[n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+\.xml',n)]
    notes=[n for n in z.namelist() if re.fullmatch(r'ppt/notesSlides/notesSlide\d+\.xml',n)]
    checks.append({'check':'46 slides and notes','pass':len(slides)==len(notes)==46})
    native=0
    for i in range(1,47):
        raw=z.read(f'ppt/slides/slide{i}.xml'); r=ET.fromstring(raw)
        hidden=r.attrib.get('show')=='0'
        checks.append({'check':f'slide {i} visibility','pass':hidden==(i>18)})
        native+=len(r.findall('.//a:tbl',NS))
        checks.append({'check':f'slide {i} speaker notes','pass':len(''.join(txt(z.read(f'ppt/notesSlides/notesSlide{i}.xml'))))>80})
        if 19<=i<=45:
            ot=ET.fromstring(oz.read(f'ppt/slides/slide{i}.xml'))
            old_tables=[[t.text or '' for t in tbl.findall('.//a:t',NS)] for tbl in ot.findall('.//a:tbl',NS)]
            new_tables=[[t.text or '' for t in tbl.findall('.//a:t',NS)] for tbl in r.findall('.//a:tbl',NS)]
            checks.append({'check':f'appendix {i} table text preserved','pass':old_tables==new_tables})
    media={hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('ppt/media/')}
    for r in json.loads((WORK/'figure_sources.json').read_text(encoding='utf8')):
        checks.append({'check':f"source image slide {r['slide']} embedded unchanged",'pass':r['sha256'] in media})
    slide_notes='\n'.join(''.join(txt(z.read(n))) for n in notes)
    checks.append({'check':'key scientific limits in speaker notes','pass':all(s in slide_notes for s in ['sample37','KEGG','.294507','42','IFN','TCR'])})
    textall='\n'.join('\n'.join(txt(z.read(n))) for n in slides)
    checks.append({'check':'no TODO placeholders','pass':not any(s in textall for s in ['TODO','Click to add','点击此处添加'])})
    checks.append({'check':'native editable tables exist','pass':native>=20,'count':native})
pdf=PdfReader(OUT/'人源动脉CD8_导师进展汇报_v2.pdf')
checks.append({'check':'PDF main slide export','pass':len(pdf.pages)==18,'pages':len(pdf.pages)})
for r in json.loads((WORK/'source_hashes_pre.json').read_text(encoding='utf8')):
    checks.append({'check':'source unchanged '+r['path'],'pass':hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']})
checks.append({'check':'all slides rendered by PowerPoint','pass':all((WORK/f'render/slide_{i:02}.png').exists() for i in range(1,47))})
(WORK/'contacts').mkdir(exist_ok=True)
for start in range(1,47,4):
    sheet=Image.new('RGB',(2000,1126),'#ddd')
    for j in range(4):
        if start+j>46: break
        img=Image.open(WORK/f'render/slide_{start+j:02}.png').convert('RGB').resize((1000,563))
        sheet.paste(img,((j%2)*1000,(j//2)*563))
    sheet.save(WORK/f'contacts/sheet_{start:02}.png')
report={'status':'PASS' if all(x['pass'] for x in checks) else 'RETURN','checks':checks,'pdf_pages':len(pdf.pages),'native_tables':native,'visual_qa':'separate human/model inspection required'}
(WORK/'delivery_qa.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in report.items() if k!='checks'},ensure_ascii=False))
for x in checks:
    if not x['pass']: print('FAIL',x)
