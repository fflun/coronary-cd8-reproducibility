from pathlib import Path
import json, hashlib, collections as C, csv, gzip, re, math, sys
root=Path(__file__).resolve().parents[2]; task='LUO_NICHE_REGULON_CLOSURE_v1'; r=root/'results'/task/'run01'; t=root/'results/tables'/task; u=root/'results/tables/LUO_DISCOVERY_REFINEMENT_v1'
def rows(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def g(p,pat):return next(p.glob(pat))
q=json.loads((r/'delivery_QA.json').read_text('utf-8-sig'));rec=json.loads((r/'collect_receipt.json').read_text('utf-8-sig')); 
for name,ls,base,col in [('tables',q['tables'],t,'file'),('figures',q['figures'],root/'results/figures'/task,'file'),('collected',rec['manifest'],r/'remote','name')]:
    bad=[]
    for l in ls:
        p=base/l[col]
        if not p.is_file() or p.stat().st_size!=l['bytes'] or hashlib.sha256(p.read_bytes()).hexdigest()!=l['sha256']: bad.append(p.name)
    print(name,len(ls),'bad',bad)
rep=g(root/'reports','泛血管干性CD8全链无死角收官*')
from urllib.parse import unquote
html=g(rep,'*.html').read_text('utf8'); refs=re.findall(r'(?:href|src)="([^"]+)"',html)
print('HTML',len(refs),'missing',[x for x in refs if not x.startswith(('#','http','data:')) and not (rep/unquote(x)).exists()][:5])
b5=rows(g(root/'results/tables/LUO_B5_PAPER_LABEL_20261118_v1','B5*.csv'))
bset={x['barcode'] for x in b5}; supp={x['barcode'] for x in b5 if '证据不足' not in x['既有身份复核']}
m=rows(r/'m1_pure_15973_cells.csv.gz'); z={x['barcode'] for x in m if 'C2b' in x['refined_6state']};print('B5,C2b,shared829,shared817',len(bset),len(z),len(z&bset),len(z&supp))
a=rows(g(t,'N1_whole*summary.csv')); eco=rows(g(t,'N1_coronary_26*')); n2=rows(g(t,'N2*all_significant*')); n3=rows(g(t,'N3*significant*'))
print('full',sum(int(x['cells']) for x in a),'eco denominators',sum(int(x['total_cells']) for x in eco),sum(int(x['total_coronary_cells_150k']) for x in eco))
grp={x['source'] for x in n2}|{x['target'] for x in n2};print('signal groups',len(grp),'sampling',sum(min(1500,int(x['cells'])) for x in a if x['fine_compartment'] in grp))
print('LR',len(n2),len(n3),'zero', sum(float(x['pval'])==0 for x in n2),sum(float(x['pval'])==0 for x in n3))
for x in n2:
    if x['source']=='CD8_C2b_TrStem' and x['target']=='cDC1_XCR1_CLEC9A' and x['pathway_name'] in ['XCR','FLT3','LT','CD40']:print('LR example',x['interaction_name_2'],x['pval'],x['prob'])
orig=g(root/'results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01','tables')
j=rows(orig/'IDENTITY_STATE_TCR_JOIN.csv'); markers={x['cell']:x for x in rows(orig/'MARKER_COUNTS.csv')}; out=rows(root/'results/LUO_DISCOVERY_REFINEMENT_v1/run01/L2_GSE222318_cells_annotated_with_TCR.csv.gz'); by={x['cell']:x for x in j}
def yes(x):return x.lower() in ('true','1')
def countT(i):return sum(float(markers[i][x])>0 for x in ('CD3D','CD3E','TRAC'))
print('T raw counts',C.Counter(x['T_marker_detected'] for x in j),'vs counts mismatches',sum(int(x['T_marker_detected'])!=countT(x['cell']) for x in j))
print('bad flag mismatches to any',sum(yes(x['T_marker_detected'])!=(countT(x['cell'])>0) for x in out))
def newgate(x):return countT(x['cell'])>0 and (float(x['CD8A'])>0 or float(x['CD8B'])>0) and float(x['CD4'])==0 and not yes(x['CD4_multimarker_conflict']) and not yes(x['gamma_delta_conflict'])
for k,gate in [('published',lambda x:yes(x['Luo_Pure_CD8AB'])),('fixed',newgate)]:
    sel=[x for x in out if gate(x) and yes(x['paired'])]
    clones={x['clone_id'] for x in sel if x['clone_id']}; co=[x for x in out if yes(x['in_original_1331']) and yes(x['paired']) and x['clone_id'] in clones]
    print(k,len(sel),len(clones),'clone denominator',len(co),'flagFalse',sum(not yes(x['T_marker_detected']) for x in co),'true0',sum(countT(x['cell'])==0 for x in co),'noCD8',sum(float(x['CD8A'])==float(x['CD8B'])==0 for x in co))
print('S4',len(rows(g(t,'S4*'))),C.Counter(x['link_class'] for x in rows(g(t,'S4*'))))
print('R3 selected',[(x['TF'],x['paired_ttest_FDR']) for x in rows(g(t,'R3*paired*')) if x['TF'] in ('RUNX3','FOXO1','TCF7L2','IRF1','JUN','NFKB1','STAT4')])
print('tf output',[(x['contrast'],x['TF'],x['confidence'],x['n_paired_donors'],x['paired_ttest_FDR']) for x in rows(g(t,'R1*paired_comparisons*')) if 'C2b' in x['contrast'] and x['TF'] in ('FOXO1','MYC','REL','NFATC2')])

sys.path.insert(0,str(root/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np
import pandas as pd
from scipy import stats
from PIL import Image
s4=pd.read_csv(g(t,'S4*')); tech=pd.read_csv(g(t,'N1_donor26*'))
d=s4.merge(tech[['sample_batch','C2b_mean_pct_mt','C2b_mean_UMI']],on='sample_batch',validate='one_to_one')
for key in ['C2b','C2pure']:
    for hf in [False,True]:
        ss=d.dropna(subset=[key+'_prog_OXPHOS_Core',key+'_mean_pct_mt',key+'_mean_UMI','MI','Sex','Age'])
        if hf:ss=ss[ss.HF_group!='Donor']
        X=np.column_stack([np.ones(len(ss)),ss.MI,ss.Age,(ss.Sex=='M').astype(int),np.log10(ss[key+'_mean_UMI']),ss[key+'_mean_pct_mt']]).astype(float)
        y=ss[key+'_prog_OXPHOS_Core'].to_numpy(float)
        b=np.linalg.lstsq(X,y,rcond=None)[0];df=len(ss)-np.linalg.matrix_rank(X)
        se=((sum((y-X@b)**2)/df)*np.linalg.inv(X.T@X)[1,1])**.5
        print('OLS',key,'HF-only',hf,len(ss),round(b[1],5),round(2*stats.t.sf(abs(b[1]/se),df),6))
man=json.loads((r/'input_manifest.json').read_text('utf-8-sig'))
print('local input checks',len(man),'bad',[v['path'] for v in man if hashlib.sha256((root/v['path']).read_bytes()).hexdigest()!=v['sha256']])
for f in sorted(list((root/'results/figures/LUO_DISCOVERY_REFINEMENT_v1').glob('Fig0*.png'))+list((root/'results/figures'/task).glob('Fig0*.png'))):
    with Image.open(f) as im:
        print('PNG',f.name[:5],im.size,im.info.get('dpi')); im.verify()
m1=pd.DataFrame(m); print('B5 overlap by new state',m1[m1.barcode.isin(bset)].refined_6state.value_counts().to_dict())
print('new six states',m1.refined_6state.value_counts().to_dict())
tf=pd.read_csv(g(t,'R1*key_TF*')); sc=m1[['barcode','LODO_prob_Y1_Core6']].merge(tf,on='barcode',validate='one_to_one')
def auc(y,score):
    n=y.sum()
    return (stats.rankdata(score)[y].sum()-n*(n+1)/2)/(n*(len(y)-n))
for factor in ['FOXO1','LEF1','TCF7']:
    y=sc['ULM_'+factor]>1.96
    print('Core6',factor,len(y),int(y.sum()),round(auc(y,sc.LODO_prob_Y1_Core6.astype(float)),4))
car=pd.read_csv(root/'results/LUO_DISCOVERY_REFINEMENT_v1/run01/L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz')
def pan7(d):
    s=sum(d['ADT_CLR_'+k] for k in ['CD127','CD26','CD49f','CD73'])-sum(d['ADT_CLR_'+k] for k in ['CCR5','PD1','CD244'])
    return auc(d.Y_Luo_Stem_RNA_Rule.astype(bool),s)
print('Pan7 carotid pooled & patient median',round(pan7(car),4),round(float(np.median([pan7(d) for _,d in car.groupby('patient')])),4))
