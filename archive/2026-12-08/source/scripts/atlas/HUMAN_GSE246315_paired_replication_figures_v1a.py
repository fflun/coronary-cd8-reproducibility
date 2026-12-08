"""Three preregistered static figures from fixed result tables; no numeric models."""
import HUMAN_GSE246315_paired_replication_control_v1a as c
import numpy as np,html,json
F=c.ROOT/'results/figures';T=c.TAB;P=c.TASK
s=c.rd(T/f'{P}_fixed19_evidence_summary_v1a.csv');full=c.rd(T/f'{P}_P8_fixed853_effects_v1a.csv');d=c.rd(T/f'{P}_P8_patient_deltas_v1a.csv').set_index('source_feature_id')
blue='#27658d';orange='#b85e22';grey='#6b7280'
def text(x,y,v,size=17,color='#26323c',anchor='start',weight='normal'):
 return f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{html.escape(str(v))}</text>'
def line(x1,y1,x2,y2,color='#d9dfe3',dash=''):
 return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="1.5" stroke-dasharray="{dash}"/>'
def start(w,h,title,subtitle):return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif">',text(35,38,title,25,weight='bold'),text(35,68,subtitle,16)]
def finish(a,name):
 a.append('</g></svg>');p=F/f'{P}_{name}_v1a.svg';blob=''.join(a)
 if p.exists():
  if p.read_text(encoding='utf-8')==blob:return str(p)
  assert name=='01_fixed19_effects' and (c.RUN/'figure_QA_before'/p.name).exists()
 p.write_text(blob,encoding='utf-8');return str(p)
paths=[]
# Fixed source order, all19, no cherry-picking or confidence intervals invented.
a=start(1320,900,'Fixed 19 genes: paired effect estimates','GSE253903 original C1 (7 patients) vs GSE246315 adapted IL7R background (8 patients)')
x=lambda v:180+(v+2)*270
for tick in [-2,-1.5,-1,-.5,0,.5,1]:a.extend([line(x(tick),135,x(tick),795,'#9ca3af' if tick==0 else '#e5e7eb'),text(x(tick),825,tick,16,anchor='middle')])
a.extend([text(180,107,'○ Original',18,blue),text(345,107,'◆ External P8',18,orange),text(1060,107,'P8 FDR (853 family)',16)])
for i,r in s.iterrows():
 y=160+32*i;a.append(text(30,y+5,r.gene,18));a.append(f'<circle cx="{x(r.original_logFC)}" cy="{y}" r="6" fill="white" stroke="{blue}" stroke-width="2"/>')
 if np.isfinite(r.P8_logFC):
  xx=x(r.P8_logFC);a.append(f'<path d="M {xx} {y-7} L {xx+7} {y} L {xx} {y+7} L {xx-7} {y} Z" fill="{orange}"/>');a.append(text(1230,y+5,f'{r.P8_FDR_fixed853:.3g}',16,anchor='end'))
 else:a.append(text(1230,y+5,'NA: low expression',16,grey,anchor='end'))
a.extend([text(570,858,'log2 fold change: candidate − reference',18,anchor='middle'),text(35,889,'v1a • Point estimates, not confidence intervals. State transfer and depth limitations remain.',15)])
paths.append(finish(a,'01_fixed19_effects'))
# Sign relative to ORIGINAL direction, not independent evidence-count.
a=start(1480,950,'Fixed 19 genes: patient and sensitivity directions','+ original direction; − opposite; 0 exact zero; NA not evaluable. Patient columns are descriptive logCPM deltas.')
cols=list(d.columns);labels=['CEA'+v.rsplit('_',1)[-1] for v in cols]+['P8','P8 depth','P7 C+U','U7','U7 depth','LOO']
for j,l in enumerate(labels):a.append(text(172+j*85,127,l,16,anchor='middle'))
for i,r in s.iterrows():
 y=163+i*34;a.append(text(25,y+6,r.gene,18));ex=np.sign(r.original_logFC)
 vals=list(d.loc[r.source_feature_id])+[r.P8_logFC,r.P8_depth_logFC,r.LOO_11_logFC,r.U7_logFC,r.U7_depth_logFC]
 for j,v in enumerate(vals):
  sign=None if not np.isfinite(v) else np.sign(v)*ex;fill='#edf2f5' if sign is None else '#d4e6f0' if sign==1 else '#f3dfcc' if sign==-1 else '#f0f0f0';txt='NA' if sign is None else '+' if sign==1 else '−' if sign==-1 else '0'
  a.append(f'<rect x="{133+j*85}" y="{y-18}" width="78" height="30" fill="{fill}"/>');a.append(text(172+j*85,y+4,txt,18,anchor='middle'))
 a.append(text(172+13*85,y+4,f'{r.LOO_same_original}/8' if r.LOO_valid==8 else 'NA',17,anchor='middle'))
a.extend([text(35,863,'LOO: number of 8 leave-one-patient-out estimates retaining the original direction; not independent replications.',16),text(35,892,'P7 C+U reuses LOO excluding CEA11. U7 is a same-patient reference-composition sensitivity.',16),text(35,922,'Sources: frozen GSE253903 endpoints; GSE246315 12 fitted branches. v1a • NA is not zero.',16)])
paths.append(finish(a,'02_fixed19_stability'))
valid=full.estimable;v=full[valid];rho=c.load(c.RUN/'summary_receipt_v1a.json')['concordance'][0]['spearman_rho']
a=start(1000,1000,'Fixed 853-gene family: continuous effect comparison',f'{len(v)}/853 evaluable • Spearman rho = {rho:.3f} (descriptive; no gene-independence P value)')
lo=min(-2,float(min(v.frozen_logFC.min(),v.logFC.min())))-.1;hi=max(2,float(max(v.frozen_logFC.max(),v.logFC.max())))+.1
xy=lambda val:140+(val-lo)/(hi-lo)*720
yy=lambda val:845-(val-lo)/(hi-lo)*720
for tick in range(int(np.ceil(lo)),int(np.floor(hi))+1):
 a.extend([line(xy(tick),125,xy(tick),845),line(140,yy(tick),860,yy(tick)),text(xy(tick),876,tick,16,anchor='middle'),text(125,yy(tick)+5,tick,16,anchor='end')])
a.extend([line(140,845,860,845,'#445'),line(140,125,140,845,'#445'),line(xy(0),125,xy(0),845,'#778'),line(140,yy(0),860,yy(0),'#778'),line(140,845,860,125,'#7e8790','5 5')])
for _,r in v.iterrows():a.append(f'<circle cx="{xy(r.frozen_logFC)}" cy="{yy(r.logFC)}" r="3.2" fill="{blue}" opacity="0.45"/>')
a.extend([text(500,916,'GSE253903 original log2 fold change',19,anchor='middle'),f'<text transform="translate(35,505) rotate(-90)" font-size="19" text-anchor="middle">GSE246315 P8 log2 fold change</text>',text(35,956,'Candidate − reference in each cohort; equal axis scale. Dashed line: equal effect.',16),text(35,985,'v1a • Adapted background, not strict C1 or Tpex identity replication; depth selection remains possible.',15)])
paths.append(finish(a,'03_fixed853_scatter'))
if not (c.RUN/'figure_sources_v1a.json').exists():c.put(c.RUN/'figure_sources_v1a.json',dict(svg=paths,sources=[str(T/f'{P}_{n}_v1a.csv') for n in ['fixed19_evidence_summary','P8_fixed853_effects','P8_patient_deltas']],method='Static descriptive charts of frozen outputs; no new model'))
print(json.dumps(paths))
