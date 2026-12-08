"""Inspect supplied PPT/PDF/Word read-only, retaining a separate audit snapshot."""
from pathlib import Path
import hashlib
import json
import xml.etree.ElementTree as ET
import zipfile
import pymupdf
from PIL import Image, ImageDraw
from pptx import Presentation

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'reports/江老师汇报_20261202_空间主线与全链定稿版'
OUT = ROOT / 'reports/江老师汇报独立核查_20261203_v1'
OUT.mkdir(exist_ok=True)
IMGS = OUT / 'pdf_review'
IMGS.mkdir(exist_ok=True)
ppt_path = next(SRC.glob('*.pptx'))
pdf_path = next(SRC.glob('*.pdf'))
docx_path = next(SRC.glob('*.docx'))
prs = Presentation(ppt_path)
pdf = pymupdf.open(pdf_path)
records = []
for i, slide in enumerate(prs.slides, 1):
    text = []
    pictures = []
    out_of_bounds = []
    for shape in slide.shapes:
        if shape.has_text_frame:
            text.append(shape.text)
        if shape.has_table:
            text.extend(' | '.join(c.text for c in row.cells) for row in shape.table.rows)
        if shape.shape_type == 13:
            pictures.append({'sha256':hashlib.sha256(shape.image.blob).hexdigest(),
                'width_inches':shape.width/914400, 'height_inches':shape.height/914400})
        if (shape.left < 0 or shape.top < 0 or shape.left+shape.width > prs.slide_width+9144
            or shape.top+shape.height > prs.slide_height+9144):
            out_of_bounds.append(shape.name)
    notes = slide.notes_slide.notes_text_frame.text if slide.has_notes_slide else ''
    records.append({'slide':i,'text':'\n'.join(text),'notes':notes,
                    'pictures':pictures,'out_of_bounds':out_of_bounds})
for i, page in enumerate(pdf, 1):
    pix = page.get_pixmap(matrix=pymupdf.Matrix(1.5,1.5), alpha=False)
    pix.save(IMGS/f'page_{i:02d}.png')
for group_start in range(1, len(pdf)+1, 6):
    sheet = Image.new('RGB',(1920,1704),'#dce0e5')
    draw = ImageDraw.Draw(sheet)
    for k, i in enumerate(range(group_start, min(group_start+6, len(pdf)+1))):
        im = Image.open(IMGS/f'page_{i:02d}.png').convert('RGB')
        im.thumbnail((948,534))
        x,y = (k%2)*960, (k//2)*568
        draw.text((x+8,y+3),f'PDF page {i}',fill='black')
        sheet.paste(im,(x+6,y+25))
    sheet.save(IMGS/f'contact_{group_start:02d}_{min(group_start+5,len(pdf)):02d}.png')
ns = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with zipfile.ZipFile(docx_path) as z:
    tree = ET.fromstring(z.read('word/document.xml'))
    docx_text = '\n'.join(''.join(p.itertext()) for p in tree.findall('.//w:t',ns))
(OUT/'ppt_text_and_notes.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'word_text.txt').write_text(docx_text,encoding='utf-8')
(OUT/'pdf_text.txt').write_text('\n\n'.join(f'PAGE {i+1}\n'+p.get_text() for i,p in enumerate(pdf)),encoding='utf-8')
receipt = {'ppt_slides':len(prs.slides),'pdf_pages':len(pdf),'ppt_aspect_ratio':prs.slide_width/prs.slide_height,
    'slides_with_notes':sum(bool(r['notes'].strip()) for r in records),
    'out_of_bounds':{r['slide']:r['out_of_bounds'] for r in records if r['out_of_bounds']},
    'source_files':{p.name:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in SRC.iterdir() if p.is_file()},
    'audit_scope':'No source modification. Rendered the delivered PDF; no new PowerPoint export.'}
(OUT/'delivery_inspection.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
for r in records:
    print(f"SLIDE {r['slide']}: {r['text'].splitlines()[0][:100]} | images={len(r['pictures'])}")
