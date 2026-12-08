"""Publication layout only: reuse immutable PDFs/tables; no scientific calculation."""
from pathlib import Path
import csv, hashlib, io, json, re, sys
from datetime import datetime, timezone
from xml.sax.saxutils import escape
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter, Transformation
import PIL

ROOT=Path(__file__).resolve().parents[2]
TAG='HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
OUT=ROOT/'reports'/f'{TAG}_v1'
FIG=ROOT/'results/figures'/f'{TAG}_v1'
FIG.mkdir(parents=True, exist_ok=True)
COR=ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1'
FUN=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01'
CAR=ROOT/'results/figures'
SOURCES={
 'hla':COR/'figures/02_HLAII_state_gap.pdf',
 'func':FUN/'figures/01_donor_differences.pdf',
 'sens':FUN/'figures/02_sensitivity.pdf',
 'clinical':COR/'figures/01_composition.pdf',
 'carotid':CAR/'HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_01_patient_differences.pdf',
 'depth':CAR/'HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_02_combination_depth_v1a.pdf',
 'codetect':ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_source_group.csv',
 'codetect_review':ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/REVIEW.md',
 'function_acceptance':ROOT/'reports/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_controller_acceptance.md',
 'clinical_acceptance':ROOT/'reports/HUMAN-GSE314596-SNN10-CLINICAL-CONTEXT-01_controller_acceptance.md',
 'carotid_acceptance':ROOT/'reports/HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_controller_acceptance.md',
 'STATUS':ROOT/'STATUS.md',
}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
before={k:sha(p) for k,p in SOURCES.items()}
for k in ('hla','func','sens','clinical','carotid','depth'):
    assert len(PdfReader(SOURCES[k]).pages)==1, k

placements=[]
BLUE=colors.HexColor('#183c57')
GRAY=colors.HexColor('#525d65')
def text(c, x, top, text, width, size=10, color=GRAY, bold=False):
    style=ParagraphStyle('note',fontName='Helvetica-Bold' if bold else 'Helvetica',fontSize=size,leading=size*1.35,textColor=color)
    par=Paragraph(text,style); w,h=par.wrap(width,500)
    par.drawOn(c,x,c._pagesize[1]-top-h)
    return top+h
def base_page(w,h,num,title,subtitle):
    b=io.BytesIO(); c=canvas.Canvas(b,pagesize=(w,h))
    text(c,28,18,num,90,13,BLUE,True)
    text(c,112,16,title,w-140,18,BLUE,True)
    text(c,28,47,subtitle,w-56,10)
    c.setStrokeColor(colors.HexColor('#c6d1d8')); c.line(28,h-74,w-28,h-74)
    c.setFont('Helvetica',8); c.setFillColor(GRAY)
    c.drawString(28,16,'Existing evidence only | v1 / 2026-10-21 | No new analysis or membership changes')
    return b,c
def finish(name,b,c,boxes):
    c.save(); page=PdfReader(io.BytesIO(b.getvalue())).pages[0]
    for key,x,top,w,h in boxes:
        src=PdfReader(SOURCES[key]).pages[0]
        sw,sh=float(src.mediabox.width),float(src.mediabox.height)
        scale=min(w/sw,h/sh)
        tx=x+(w-sw*scale)/2; ty=float(page.mediabox.height)-top-h+(h-sh*scale)/2
        page.merge_transformed_page(src,Transformation().scale(scale).translate(tx,ty))
        placements.append({'figure':name,'source_key':key,'source':str(SOURCES[key].relative_to(ROOT)),
          'sha256':before[key],'operation':'full-page uniform scaling; no crop, recolor or data redraw','scale':scale})
    writer=PdfWriter();writer.add_page(page)
    target=FIG/name
    with target.open('wb') as f:writer.write(f)
    return target

# Fig.1A is a typeset copy of an existing source table, not a new statistic/plot.
b,c=base_page(842,1070,'FIGURE 1','Coronary group 10: co-detection and HLA-II context',
              'GSE314596 | Current SNN working states | Descriptive co-detection plus existing donor contrasts')
text(c,28,86,'A  Same-cell co-detection in fixed states',786,12,BLUE,True)
with SOURCES['codetect'].open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
data=[['State','All cells','TCF7 + IL7R','+ GZMK + HLA-DRB1','% of state','Positive samples']]
for group in (6,10,0,3,13):
    row=next(r for r in rows if r['dataset']=='GSE314596' and r['working_cluster']==f'SNN_WORK_{group}')
    data.append([str(group)+(' (supp.)' if group==13 else ''),row['n'],row['TCF7_IL7R_n'],
      row['TCF7_IL7R_GZMK_HLADRB1_n'],f"{float(row['TCF7_IL7R_GZMK_HLADRB1_pct']):.2f}",row['TCF7_IL7R_GZMK_HLADRB1_positive_units']])
table=Table(data,colWidths=[85,90,135,210,100,166],rowHeights=25)
table.setStyle(TableStyle([('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTNAME',(0,1),(-1,-1),'Helvetica'),
 ('FONTSIZE',(0,0),(-1,-1),10),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#edf2f6')),
 ('BACKGROUND',(0,2),(-1,2),colors.HexColor('#edf5fa')),('ALIGN',(1,0),(-1,-1),'CENTER'),
 ('VALIGN',(0,0),(-1,-1),'MIDDLE'),('LINEBELOW',(0,0),(-1,0),.6,BLUE),('LINEBELOW',(0,-1),(-1,-1),.4,GRAY)]))
table.wrap(786,160);table.drawOn(c,28,1070-112-150)
text(c,28,270,'Counts and percentages copied from the existing source table. Positive samples are working-sample occurrences, not additional independent donors. The four-gene combination is not specific to group 10.',786,10)
text(c,28,314,'B  Existing within-donor HLA-II gaps, shown separately by disease background',786,12,BLUE,True)
text(c,28,851,'Reading the panels: a positive value means group 10 exceeds the indicated comparator within a donor. The P value in the top-left panel tests ICM versus NICM gap values, NOT the within-donor group-10-versus-6 contrast.',786,11,BLUE)
text(c,28,913,'Group 10 contains 240 GSE314596 cells (245 across the atlas). Sample37 contributes 107/240 and remains included. Existing accounting without sample37: 35/133 four-gene co-detections in 14 other samples. Detection is not protein positivity, purity, antigen presentation or Tpex certification.',786,10)
text(c,28,987,'Source: existing co-detection table and accepted clinical-context figure. No new cell selection or inference. Full definitions and sample-unit limits are in the accompanying Results and legends.',786,9)
f1=finish('Fig1_state_context.pdf',b,c,[('hla',28,342,786,490)])

b,c=base_page(842,850,'FIGURE 2','Within-donor functional-program differences',
              'GSE314596 | All nine frozen comparisons | 14 donors per comparison; sample37 retained')
text(c,28,710,'The group-10-versus-6 profile is directionally consistent: memory lower, effector and cytotoxic programs higher. Relative to groups 0/3, memory differences are weaker trends (Holm P=0.050243 / 0.060185), not corrected-significant differences.',786,11,BLUE)
text(c,28,774,'Depth remains important, especially against group 0 (nFeature/nCount IQR overlap in 3/14 and 2/14 donors). Scores are transcriptomic summaries, not fold changes or measured function. Original axes, points, all tests and sample37 marks are unchanged.',786,10)
f2=finish('Fig2_within_donor_function.pdf',b,c,[('func',28,85,786,605)])

b,c=base_page(1100,1160,'FIGURE 3','Carotid comparison: partial cross-study state support',
              'GSE253903 | 2,698 frozen core CD8 cells, seven states | C3 is not equated with coronary group 10 or A/B')
text(c,28,87,'A  Within-patient program contrasts: all fixed axes and comparators retained',1044,13,BLUE,True)
text(c,28,540,'B  Same-cell combinations, source concentration and evaluable depth subsets',1044,13,BLUE,True)
text(c,28,1030,'Partial, not exact replication: memory is lower in C3 than in C0, unlike the weak positive coronary group-10-versus-0/3 trend. Of 54 C3 combination-positive cells, 42 have IL7R-only memory detection; the TCF7-containing combination is 11/303.',1044,11,BLUE)
text(c,28,1090,'Depth-evaluable patients: C3-C1 / C0 / C4 = 2 / 4 / 3. Cytotoxic, immediate-early and combination-fraction results are not uniformly stable. Different program definitions and scales prevent direct cross-study magnitude comparisons. No disease tests or new identity claims.',1044,10)
f3=finish('Fig3_partial_cross_study_support.pdf',b,c,[('carotid',28,113,1044,411),('depth',28,568,1044,438)])

supp=[]
for name,key,num,title,note in [
 ('FigS1_function_sensitivity.pdf','sens','FIGURE S1','Prespecified functional sensitivity checks','Existing main / three-cell / leave-one-donor-out results. Directional robustness does not remove depth confounding or constitute independent-modality evidence.'),
 ('FigS2_disease_composition.pdf','clinical','FIGURE S2','Disease-background composition context','No clear ICM/NICM association: 12 versus 9 donors; primary proportions differ by -0.004794 percentage points (Holm P=1). Donor-labelled background samples are not strict healthy controls; sample37 remains included.')]:
    height=520 if key=='sens' else 860
    image_height=320 if key=='sens' else 650
    b,c=base_page(842,height,num,title,'Existing accepted figure, reproduced in full without data or graphical changes')
    text(c,28,height-100,note,786,11,BLUE)
    supp.append(finish(name,b,c,[(key,28,85,786,image_height)]))

bundle=PdfWriter()
for p in [f1,f2,f3,*supp]:bundle.append(str(p))
with (OUT/'主图与补充图_汇报阅读版.pdf').open('wb') as f:bundle.write(f)

# Editable Markdown remains authoritative prose; PDF is a reading copy.
pdfmetrics.registerFont(TTFont('CN','C:/Windows/Fonts/simsun.ttc',subfontIndex=0))
styles=getSampleStyleSheet()
styles.add(ParagraphStyle('CNBody',fontName='CN',fontSize=10.5,leading=17,spaceAfter=9,wordWrap='CJK'))
styles.add(ParagraphStyle('CNH1',parent=styles['CNBody'],fontSize=17,leading=24,spaceBefore=16,spaceAfter=12,textColor=BLUE))
styles.add(ParagraphStyle('CNH2',parent=styles['CNBody'],fontSize=13,leading=20,spaceBefore=12,textColor=BLUE))
styles.add(ParagraphStyle('ENBody',fontName='Helvetica',fontSize=10.5,leading=16,spaceAfter=9))
styles.add(ParagraphStyle('ENH1',parent=styles['ENBody'],fontName='Helvetica-Bold',fontSize=16,leading=22,spaceBefore=16,spaceAfter=12,textColor=BLUE,keepWithNext=True))
styles.add(ParagraphStyle('ENH2',parent=styles['ENBody'],fontName='Helvetica-Bold',fontSize=12,leading=18,spaceBefore=12,textColor=BLUE,keepWithNext=True))
story=[]
md=OUT/'Results_中英与图注.md'
for block in md.read_text(encoding='utf-8').split('\n\n'):
    block=block.strip()
    if not block:continue
    if block.startswith('# '):s='CNH1';block=block[2:]
    elif block.startswith('## '):s='CNH1';block=block[3:]
    elif block.startswith('### '):s='CNH2';block=block[4:]
    else:s='CNBody'
    # U+2212 has no visible glyph in SimSun; preserve signs using ASCII minus.
    block=block.replace('\u2212','-').replace('\u2013','-').replace('\u2014','-')
    if not re.search('[\u4e00-\u9fff]',block):s=s.replace('CN','EN')
    if block.startswith('|'):
        for line in block.splitlines():
            if re.fullmatch(r'[|: \-]+',line):continue
            story.append(Paragraph(escape(line.strip('|').replace('|',' / ')),styles['CNBody']))
    else:story.append(Paragraph(escape(block).replace('\n','<br/>'),styles[s]))
def footer(c,doc):
    c.setFont('Helvetica',8);c.setFillColor(GRAY)
    c.drawString(40,24,'SNN10 results module | Existing accepted evidence | 2026-10-21 v1')
    c.drawRightString(555,24,str(doc.page))
SimpleDocTemplate(str(OUT/'Results_中英与图注_阅读版.pdf'),pagesize=(595,842),leftMargin=42,rightMargin=42,topMargin=38,bottomMargin=45).build(story,onFirstPage=footer,onLaterPages=footer)

assert all(sha(p)==before[k] for k,p in SOURCES.items()),'Input changed'
with (OUT/'figure_source_map.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(placements[0]));w.writeheader();w.writerows(placements)
receipt={'task':TAG,'status':'LAYOUT_COMPLETE_PENDING_VISUAL_QA','timestamp':datetime.now(timezone.utc).isoformat(),
 'science_rerun':False,'membership_changed':False,'source_files_unchanged':len(SOURCES),
 'figure_pages':len(PdfReader(OUT/'主图与补充图_汇报阅读版.pdf').pages),
 'results_pages':len(PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages),
 'versions':{'python':sys.version.split()[0],'pypdf':__import__('pypdf').__version__,'reportlab':__import__('reportlab').Version,'Pillow':PIL.__version__},
 'sources':[{'key':k,'path':str(p.relative_to(ROOT)),'sha256':before[k],'post_same':sha(p)==before[k]} for k,p in SOURCES.items()],
 'layout_only_note':'Existing full PDF pages uniformly scaled; Fig1A existing aggregate table transcribed. No raw matrices, rescoring, statistics or filtering.'}
(OUT/'layout_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='sources'},ensure_ascii=False))
