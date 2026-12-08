"""Readback QA, fixed scientific figure files and delivery metadata. No scoring or DE."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import csv,json,math,statistics,hashlib,sys,html
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'
WORK=ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01'
TAB=ROOT/'results/tables';FIG=ROOT/'results/figures'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np,pandas as pd
from scipy import sparse

def read(name):
    with (TAB/f'{TASK}_{name}_v1.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()
def writej(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def out(name,rows):pd.DataFrame(rows).to_csv(TAB/f'{TASK}_{name}_v1.csv',index=False,encoding='utf-8-sig',na_rep='NA')
QA=[]
def check(name,truth):
    QA.append({'check':name,'PASS':bool(truth)})
    assert truth,name
def unitno(unit):return int(unit.rsplit('_',1)[1])

def verify():
    assert not (WORK/'delivery_numeric_QA.json').exists(),'No duplicate delivery QA'
    cells=read('cell_rule_sidecar');e=read('patient_comparison_readiness');flags=read('depth_cell_eligibility');balance=read('depth_balance')
    summary=json.loads((WORK/'coverage_complete.json').read_text())
    check('cell_keys_12818_unique',len(cells)==12818==len({r['cell_key'] for r in cells}))
    check('all_labels_and_AB_flags',all(r['layer'] in 'ABCU' and ((r['is_AB']=='True')==(r['layer'] in 'AB')) for r in cells))
    lookup={(r['cell_key'],r['contrast']):r['within_reference_both_marginal_ranges'] for r in flags}
    blookup={(r['patient_unit'],r['contrast'],r['field']):r for r in balance}
    pre='IL7R+ Naïve CD8 T cell';qualified={};statistics_rows=[]
    for r in e:
        d=[x for x in cells if x['patient_unit']==r['patient_unit'] and x['annotation_fine']==pre]
        c=[x for x in d if x['layer'] in 'AB'];ref=[x for x in d if x['layer'] in ('CU' if r['contrast']=='primary' else 'U')]
        tag=r['gsm']+'_'+r['contrast']
        check('counts_'+tag,len(c)==int(r['n_candidate']) and len(ref)==int(r['n_reference']) and len(d)==int(r['n_state']))
        ok=len(c)>=5 and len(ref)>=10
        check('eligibility_'+tag,ok==(r['eligible']=='True'))
        selected=[]
        for a in c:
            within=all(min(float(v[k]) for v in ref)<=float(a[k])<=max(float(v[k]) for v in ref) for k in ['full_gene_UMI','nFeature']) if ref else None
            check('depth_flag_'+tag+'_'+a['barcode'],lookup[a['cell_key'],r['contrast']]==('NA' if within is None else str(within)))
            if within:selected.append(a)
        check('depth_count_'+tag,len(selected)==int(r['candidate_after_depth']) if ref else r['candidate_after_depth']=='NA')
        if ok:qualified.setdefault(r['contrast'],[]).append(r)
        for field in ['full_gene_UMI','nFeature']:
            x=[math.log1p(float(a[field])) for a in c];y=[math.log1p(float(a[field])) for a in ref]
            var=(statistics.variance(x)+statistics.variance(y))/2 if len(x)>1 and len(y)>1 else 0
            expected=(statistics.mean(x)-statistics.mean(y))/math.sqrt(var) if var>0 else None
            observed=blookup[r['patient_unit'],r['contrast'],field]['SMD']
            check('SMD_'+tag+'_'+field,observed=='NA' if expected is None else math.isclose(expected,float(observed),rel_tol=1e-12,abs_tol=1e-12))
            if ok:statistics_rows.append({'contrast':r['contrast'],'patient_unit':r['patient_unit'],'field':field,'SMD':float(observed) if observed!='NA' else None})
    for contrast,nkey,ckey,rkey in [('primary','n_primary_eligible_patients','primary_candidate_n','primary_reference_n'),('U_sensitivity','n_U_eligible_patients','U_candidate_n','U_reference_n')]:
        q=qualified.get(contrast,[])
        check('summary_'+contrast,len(q)==summary[nkey] and sum(int(r['n_candidate']) for r in q)==summary[ckey] and sum(int(r['n_reference']) for r in q)==summary[rkey])
    # Independent COO-row accumulation verifies every saved raw-pseudobulk gene, not any effects.
    pb=pd.read_csv(WORK/'raw_pseudobulk_inputs.csv.gz',index_col=0)
    design=read('pseudobulk_library_design')
    for gsm in sorted(set(r['gsm'] for r in design)):
        d=WORK/'patients'/gsm;m=sparse.load_npz(d/'entry_full_raw_counts.npz').tocoo()
        md=pd.read_csv(d/'entry_metadata.csv',keep_default_na=False);pos={k:i for i,k in enumerate(md.cell_key)}
        entry=[x for x in cells if x['gsm']==gsm and x['annotation_fine']==pre]
        for r in [x for x in design if x['gsm']==gsm]:
            accepted='AB' if r['arm']=='candidate' else ('CU' if r['contrast']=='primary' else 'U')
            chosen=[pos[x['cell_key']] for x in entry if x['layer'] in accepted]
            bit=np.zeros(m.shape[1],dtype=bool);bit[chosen]=True;mask=bit[m.col]
            independent=np.bincount(m.row[mask],weights=m.data[mask],minlength=m.shape[0]).astype(np.int64)
            check('all_gene_raw_pb_'+r['library'],np.array_equal(independent,pb[r['library']].to_numpy()) and len(chosen)==int(r['n_cells']))
    main=qualified['primary'];us=qualified['U_sensitivity']
    diagnosis={'primary_depth_retained':sum(int(r['candidate_after_depth']) for r in main),'U_depth_retained':sum(int(r['candidate_after_depth']) for r in us),'primary_candidate_concentration_max':max(int(r['n_candidate']) for r in main)/summary['primary_candidate_n'],'primary_candidate_top2_fraction':sum(sorted([int(r['n_candidate']) for r in main],reverse=True)[:2])/summary['primary_candidate_n'],'primary_reference_U':sum(int(r['n_reference']) for r in e if r['contrast']=='U_sensitivity' and r['patient_unit'] in summary['primary_patients'])}
    diagnosis['primary_reference_C']=summary['primary_reference_n']-diagnosis['primary_reference_U']
    for contrast in ['primary','U_sensitivity']:
        for field in ['full_gene_UMI','nFeature']:
            values=[r['SMD'] for r in statistics_rows if r['contrast']==contrast and r['field']==field and r['SMD'] is not None]
            diagnosis[contrast+'_'+field+'_SMD_range']=[min(values),max(values)]
    out('independent_readback_QA',QA)
    writej(WORK/'delivery_numeric_QA.json',{'at':datetime.now(timezone.utc).isoformat(),'checks':len(QA),'all_PASS':all(x['PASS'] for x in QA),'raw_pseudobulk_libraries_checked':len(design),'genes_per_library':len(pb),'diagnostics':diagnosis})
    print(json.dumps(diagnosis,indent=2))

def esc(s):return html.escape(str(s))
def text(x,y,s,size=18,fill='#27333f',weight='normal',anchor='start'):
    return f'<text x="{x}" y="{y}" font-family="Arial, sans-serif" font-size="{size}" fill="{fill}" font-weight="{weight}" text-anchor="{anchor}">{esc(s)}</text>'
def line(x1,y1,x2,y2,color='#dce1e5',width=1):return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>'
def figures():
    e=read('patient_comparison_readiness');main=sorted([r for r in e if r['contrast']=='primary'],key=lambda r:unitno(r['patient_unit']))
    c=read('patient_state_layer_coverage');c={r['patient_unit']:r for r in c if r['annotation_fine']=='IL7R+ Naïve CD8 T cell'}
    colors={'AB':'#416d92','C':'#b28643','U':'#c3cbd3'};parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1250" height="850"><rect width="1250" height="850" fill="white"/>']
    parts += [text(55,43,'GSE246315 | Fixed IL7R-labelled CD8 background',25,weight='bold'),text(55,77,'Transferred RNA rules; patient is the independent unit. No differential tests.',17)]
    for i,(k,label) in enumerate([('AB','A+B candidate pattern'),('C','C effector-like pattern'),('U','U unresolved pattern')]):
        x=60+i*360;parts.append(f'<rect x="{x}" y="105" width="22" height="16" fill="{colors[k]}"/>');parts.append(text(x+31,119,label,17))
    x0=150;width=760;scale=width/800
    for tick in [0,200,400,600,800]:
        x=x0+tick*scale;parts.append(line(x,158,x,733));parts.append(text(x,755,tick,16,anchor='middle'))
    parts.append(text(535,784,'Number of cells in the fixed author background',18,anchor='middle'))
    parts.append(text(955,152,'A+B / reference    eligible',16))
    for i,r in enumerate(main):
        y=180+i*47;unit=r['patient_unit'];rec=c[unit];parts.append(text(125,y+6,'CEA '+str(unitno(unit)),18,anchor='end'));x=x0
        for k,n in [('AB',int(rec['AB'])),('C',int(rec['C'])),('U',int(rec['U']))]:
            if n:parts.append(f'<rect x="{x:.3f}" y="{y-13}" width="{n*scale:.3f}" height="26" fill="{colors[k]}"/>')
            x+=n*scale
        parts.append(text(955,y+6,f"{r['n_candidate']} / {r['n_reference']}     {'YES' if r['eligible']=='True' else 'NO'}",17))
    parts.append(text(55,827,'v1 | >=5 candidates + >=10 references in >=6 patients; author IL7R label is not original C1.',16));parts.append('</svg>')
    fig1=FIG/f'{TASK}_01_patient_coverage_v1.svg';fig1.write_text(''.join(parts),encoding='utf-8')
    dist=read('depth_distributions');dist={(r['patient_unit'],r['group'],r['field']):r for r in dist if r['scale']=='log1p'}
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1300" height="885"><rect width="1300" height="885" fill="white"/>']
    parts += [text(50,43,'Candidate-reference depth distributions within patients',25,weight='bold'),text(50,78,'Same fixed IL7R background | blue: A+B, grey: C+U | no cell-level tests',18),text(50,111,'Dots: median; thick bars: P25-P75; thin bars: P10-P90. These are cell distributions, not confidence intervals.',16)]
    for col,(field,title) in enumerate([('full_gene_UMI','log(1 + full-gene UMI)'),('nFeature','log(1 + detected genes)')]):
        left=180+col*620;w=440
        values=[float(dist[r['patient_unit'],g,field][q]) for r in main for g in ['AB','CU'] for q in ['p10','p90']]
        low=math.floor(min(values));high=math.ceil(max(values));xf=lambda v:left+(float(v)-low)/(high-low)*w
        parts.append(text(left+w/2,153,title,20,weight='bold',anchor='middle'))
        for t in range(low,high+1):parts.append(line(xf(t),180,xf(t),775));parts.append(text(xf(t),800,t,16,anchor='middle'))
        for i,r in enumerate(main):
            y=204+i*49;parts.append(text(left-15,y+5,'CEA '+str(unitno(r['patient_unit'])),17,anchor='end'))
            for g,dy,color in [('AB',-7,'#416d92'),('CU',8,'#747f88')]:
                row=dist[r['patient_unit'],g,field];yp=y+dy
                parts.append(line(xf(row['p10']),yp,xf(row['p90']),yp,color,2))
                parts.append(line(xf(row['p25']),yp,xf(row['p75']),yp,color,6))
                parts.append(f'<circle cx="{xf(row["median"]):.3f}" cy="{yp}" r="4" fill="{color}" stroke="white" stroke-width="1"/>')
    parts.append(text(50,841,'v1 | Eight coverage-eligible patients retain >=5 candidates after reference-range restriction.',17));parts.append(text(50,867,'Range overlap is not distribution balance; low-reference patients remain descriptive only.',17));parts.append('</svg>')
    fig2=FIG/f'{TASK}_02_depth_distributions_v1.svg';fig2.write_text(''.join(parts),encoding='utf-8')
    writej(WORK/'figure_plan.json',[{'svg':str(p.relative_to(ROOT)).replace('\\','/')} for p in [fig1,fig2]])

if __name__=='__main__':
    if sys.argv[1]=='verify':verify()
    elif sys.argv[1]=='figures':figures()
