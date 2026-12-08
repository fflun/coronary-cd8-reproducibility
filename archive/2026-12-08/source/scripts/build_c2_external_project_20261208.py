"""Build a planning document only; no research object or new cohort is read."""
from pathlib import Path
import re, json, hashlib, sys
from datetime import datetime
from zoneinfo import ZoneInfo
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.enum.text import WD_ALIGN_PARAGRAPH

ROOT = Path(__file__).resolve().parents[1]
REP = ROOT / 'reports/C2独立疾病验证_生信项目书_20261208_v1'
MD = REP / '01_后续生信项目书.md'
DOCX = REP / 'C2独立疾病验证_后续生信项目书.docx'

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

SOURCES = [
    ROOT/'AGENTS.md',
    ROOT/'reports/C2身份与生信论文定位_20261208_v1/01_C2怎么认_依据表.md',
    ROOT/'reports/C2_CD127患者级对照_20261206_v1/结果与解释.md',
    ROOT/'reports/C2刺激参考复核回应_20261208_v1/复核回应与建议.md',
    ROOT/'reports/颈动脉六人C2对齐与CD127_20261208_v1/结果与解释.md',
    ROOT/'reports/CD127前置与空间参考映射_20261207_v1/结果与汇报说明.md',
    ROOT/'reports/C2供体去重与生信扩展检索_20261208_v1/01_核查结论与生信路线.md',
    ROOT/'results/C2_STIMULUS_REFERENCE_20261208_v1/run01/plan.json',
    ROOT/'results/C2_STIMULUS_REFERENCE_20261208_v1/run01/inputs/gene_sets_frozen.json',
    ROOT/'results/GSE253902_C2_CD127_20261208_v1/run01/conditional_CD8/plan.json',
    ROOT/'results/tables/C2_STIMULUS_REVIEW_20261208_v1/R02_memory_six_verified_summary.csv',
]

before = {str(p.relative_to(ROOT)): sha(p) for p in SOURCES}
text = MD.read_text(encoding='utf-8')
overview = text.split('<!-- pagebreak -->')[0].strip()+'\n'
(REP/'00_先看这一页.md').write_text(overview, encoding='utf-8')
doc = Document()
sec = doc.sections[0]
sec.page_width = Inches(8.5); sec.page_height = Inches(11)
sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Inches(1)
sec.header_distance = sec.footer_distance = Inches(.45)

def set_font(style, size):
    style.font.name = 'Times New Roman'; style.font.size = Pt(size)
    style.font.color.rgb = RGBColor(0,0,0)
    rp = style.element.get_or_add_rPr()
    fonts = rp.find(qn('w:rFonts'))
    if fonts is None:
        fonts = OxmlElement('w:rFonts'); rp.insert(0,fonts)
    for a in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):
        fonts.attrib.pop(qn('w:'+a),None)
    for a in ('ascii','hAnsi','cs'): fonts.set(qn('w:'+a),'Times New Roman')
    fonts.set(qn('w:eastAsia'),'宋体')

for name, size in [('Normal',12),('Title',18),('Heading 1',15),('Heading 2',13),('List Bullet',12),('List Number',12),('Header',9),('Footer',9)]:
    set_font(doc.styles[name],size)
    f=doc.styles[name].paragraph_format
    f.line_spacing=1.1; f.space_after=Pt(6)
    if name.startswith('Heading'):
        f.keep_with_next=True; f.space_before=Pt(10)
    if name=='Title': f.space_after=Pt(8)
for b in doc.styles['Title'].element.xpath('./w:pPr/w:pBdr/w:bottom'):
    b.set(qn('w:val'),'nil')
doc.core_properties.title='C2独立疾病验证：后续生信研究项目书'
doc.core_properties.subject='公开数据验证与成文方案，尚未启动新队列科学计算'
doc.core_properties.author=''
doc.core_properties.keywords='C2; CD127; pseudobulk; external validation; project plan'

header=sec.header.paragraphs[0]
header.text='C2 后续生信研究计划    2026-12-08    v1'
foot=sec.footer.paragraphs[0]; foot.alignment=WD_ALIGN_PARAGRAPH.CENTER
foot.add_run('第 ')
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');foot._p.append(fld)
foot.add_run(' 页')

links=[]
token = re.compile(r'(\*\*.*?\*\*|\[[^\]]+\]\([^)]+\))')
def inline(p,s,small=False):
    for part in token.split(s):
        if not part:continue
        if part.startswith('**') and part.endswith('**'):
            r=p.add_run(part[2:-2]);r.bold=True
        elif part.startswith('[') and '](' in part:
            m=re.fullmatch(r'\[([^\]]+)\]\(([^)]+)\)',part)
            label,target=m.groups()
            if not re.match(r'https?://',target):
                path=(REP/target).resolve()
                assert path.exists(), str(path)
                target=path.as_uri()
            links.append({'label':label,'target':target})
            rid=p.part.relate_to(target,RT.HYPERLINK,is_external=True)
            h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rid)
            rxml=OxmlElement('w:r');rp=OxmlElement('w:rPr')
            color=OxmlElement('w:color');color.set(qn('w:val'),'1F4E79');rp.append(color)
            u=OxmlElement('w:u');u.set(qn('w:val'),'single');rp.append(u)
            fonts=OxmlElement('w:rFonts');fonts.set(qn('w:ascii'),'Times New Roman');fonts.set(qn('w:hAnsi'),'Times New Roman');fonts.set(qn('w:eastAsia'),'宋体');rp.append(fonts)
            if small:
                sz=OxmlElement('w:sz');sz.set(qn('w:val'),'21');rp.append(sz)
            rxml.append(rp);t=OxmlElement('w:t');t.text=label;rxml.append(t);h.append(rxml);p._p.append(h)
        else:r=p.add_run(part)
    if small:
        for r in p.runs:r.font.size=Pt(10.5)

def add_table(lines):
    rows=[[s.strip() for s in line.strip().strip('|').split('|')] for line in lines]
    rows=[r for r in rows if not all(re.fullmatch(r':?-+:?',s) for s in r)]
    tab=doc.add_table(rows=0,cols=len(rows[0]));tab.autofit=False
    widths=[1.18,2.65,2.67] if len(rows[0])==3 else [6.5/len(rows[0])]*len(rows[0])
    for col,w in zip(tab.columns,widths):col.width=Inches(w)
    pr=tab._tbl.tblPr
    borders=OxmlElement('w:tblBorders')
    for side in ('top','left','bottom','right','insideH','insideV'):
        x=OxmlElement('w:'+side);x.set(qn('w:val'),'single');x.set(qn('w:sz'),'4');x.set(qn('w:color'),'D9D9D9');borders.append(x)
    pr.append(borders)
    for n,row in enumerate(rows):
        cells=tab.add_row().cells
        trpr=tab.rows[-1]._tr.get_or_add_trPr()
        cant=OxmlElement('w:cantSplit');trpr.append(cant)
        if n==0:
            repeat=OxmlElement('w:tblHeader');trpr.append(repeat)
        for cell,s,w in zip(cells,row,widths):
            cell.width=Inches(w)
            cp=cell._tc.get_or_add_tcPr()
            margins=OxmlElement('w:tcMar')
            for side in ('top','bottom','left','right'):
                x=OxmlElement('w:'+side);x.set(qn('w:w'),'70');x.set(qn('w:type'),'dxa');margins.append(x)
            cp.append(margins)
            if n==0:
                shade=OxmlElement('w:shd');shade.set(qn('w:fill'),'ECEFF1');cp.append(shade)
            p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(2);p.paragraph_format.line_spacing=1.05
            inline(p,s,True)
            if n==0:
                p.paragraph_format.keep_with_next=True
                for r in p.runs:r.bold=True
    doc.add_paragraph().paragraph_format.space_after=Pt(0)

lines=text.splitlines();i=0;pending_break=False
while i<len(lines):
    line=lines[i].strip()
    if not line:i+=1;continue
    if line=='<!-- pagebreak -->':pending_break=True;i+=1;continue
    if line.startswith('|'):
        block=[]
        while i<len(lines) and lines[i].strip().startswith('|'):block.append(lines[i]);i+=1
        add_table(block);continue
    if line.startswith('# '):p=doc.add_paragraph(style='Title');inline(p,line[2:])
    elif line.startswith('## '):p=doc.add_paragraph(style='Heading 1');inline(p,line[3:])
    elif line.startswith('- '):p=doc.add_paragraph(style='List Bullet');inline(p,line[2:])
    elif re.match(r'^\d+\. ',line):
        p=doc.add_paragraph();inline(p,line)
    else:p=doc.add_paragraph();inline(p,line)
    if pending_break:
        p.paragraph_format.page_break_before=True
        pending_break=False
    i+=1
doc.save(DOCX)
after={str(p.relative_to(ROOT)):sha(p) for p in SOURCES}
assert before==after
manifest={
    'date':'2026-12-08','scope':'Plan creation only. No new cohort scientific computation.',
    'document':DOCX.name,'document_sha256':sha(DOCX),'source_sha256':before,
    'all_source_hashes_unchanged':before==after,'link_count':len(links),'links':links,
    'pages_planned':text.count('<!-- pagebreak -->')+1,
    'visual_review':'pending',
    'new_science_started':False,'status':'DRAFT_BUILT_PENDING_RENDER',
    'font_note':'Times New Roman Latin, explicit SimSun CJK fallback for Chinese glyphs',
    'render_note':'No bundled LibreOffice available on Windows; use native Word read-only PDF export and bundled PDFium for page inspection.'
}
(REP/'交付核验.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'docx':str(DOCX),'links':len(links),'sections':manifest['pages_planned'],'source_hashes_unchanged':True},ensure_ascii=False))
