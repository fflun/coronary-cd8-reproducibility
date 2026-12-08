"""Separate counts-based arithmetic check and small evidence receipt; no scoring."""
import csv,gzip,json,hashlib,statistics,math
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
P='HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1'
O=R/'results/HUMAN_CORONARY_HLAII_GENE_SUPPORT_01_v1'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert json.loads((O/'complete.json').read_text(encoding='utf-8'))['hits_reconciled']==16323
integrity=read(R/'results/tables'/(P+'_input_integrity.csv'))
assert all(sha(Path(r['path']))==r['sha256_before']==r['sha256_after'] for r in integrity)
paths={r['input']:Path(r['path']) for r in integrity}
summary=read(R/'results/tables'/(P+'_gene_direction_summary.csv'))
unit=read(R/'results/tables'/(P+'_unit_gene_evidence.csv'))
hit=read(R/'results/tables'/(P+'_source_hit_summary.csv'))
pairs=read(paths['pairs']);genes=sorted({r['gene'] for r in unit});selected={p[k] for p in pairs for k in ('barcode_group0','barcode_group8')}
values=defaultdict(dict)
with gzip.open(paths['values'],'rt',encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f):
        if r['barcode'] in selected and r['gene'] in genes:values[r['barcode']][r['gene']]=int(r['counts'])
assert len(values)==468 and all(len(x)==8 for x in values.values())
groups=defaultdict(list)
for p in pairs:
    for k in (0,8):groups[p['dataset'],p['unit'],k].append(p['barcode_group'+str(k)])
checks=0
for r in unit:
    if r['scope']!='MATCHED':continue
    for k in (0,8):
        bb=groups[r['dataset'],r['unit'],k];assert len(bb)==int(r['n'+str(k)])
        expected=sum(values[b][r['gene']]>0 for b in bb) if bb else None
        assert r['detected'+str(k)]==('NA' if expected is None else str(expected));checks+=1
    if r['detection_delta_8_minus_0']=='NA':continue
    d=Fraction(int(r['detected8']),int(r['n8']))-Fraction(int(r['detected0']),int(r['n0']))
    assert abs(float(d)-float(r['detection_delta_8_minus_0']))<1e-12;checks+=1
for s in summary:
    if s['scope']!='MATCHED_ALL':continue
    rr=[r for r in unit if r['scope']=='MATCHED' and r['dataset']==s['dataset'] and r['gene']==s['gene'] and int(r['n0'])>0]
    exact=sum(Fraction(int(r['detected8']),int(r['n8']))-Fraction(int(r['detected0']),int(r['n0'])) for r in rr)/len(rr)
    assert len(rr)==int(s['units']) and abs(float(exact)-float(s['mean_detection_delta']))<1e-12;checks+=1
for r in hit:
    if r['scope']!='MATCHED_ALL':continue
    bb=[b for (ds,u,k),v in groups.items() if ds==r['dataset'] and k==int(r['state']) for b in v]
    hh=Counter(sum(x>0 for x in values[b].values()) for b in bb)
    assert len(bb)==int(r['n']) and hh[0]==int(r['zero']) and hh[1]==int(r['one']) and sum(n for k,n in hh.items() if k>=2)==int(r['multi']);checks+=1
# Additional score/part checks use saved scores and selected counts; no score fitting.
saved={r['barcode']:r for r in read(paths['scores'])}
program=read(R/'results/tables'/(P+'_existing_program_unit.csv'))
parts=read(R/'results/tables'/(P+'_component_hit_unit.csv'))
hla={'HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1'}
for r in program:
    if r['scope']!='MATCHED':continue
    med=[]
    for k in (0,8):
        bb=groups[r['dataset'],r['unit'],k]
        vv=sorted(float(saved[b]['score_activation_HLAII']) for b in bb)
        m=(vv[(len(vv)-1)//2]+vv[len(vv)//2])/2 if vv else None
        assert r['median'+str(k)]=='NA' if m is None else abs(float(r['median'+str(k)])-m)<1e-12
        med.append(m);checks+=1
    if all(m is not None for m in med):
        assert abs(float(r['delta_0_minus_8'])-(med[0]-med[1]))<1e-12;checks+=1
for r in parts:
    if r['scope']!='MATCHED':continue
    bb=groups[r['dataset'],r['unit'],int(r['state'])]
    gg=hla if r['part']=='HLA_four' else set(genes)-hla
    hh=Counter(sum(values[b][g]>0 for g in gg) for b in bb)
    assert (int(r['zero']),int(r['one']),int(r['multi']))==(hh[0],hh[1],sum(n for k,n in hh.items() if k>=2));checks+=1
old_original=read(R/'results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_unit_comparisons.csv')
# Integrity of old comparisons is separately preserved; values are inspected below in closeout.
receipt=dict(status='PASS',checks=checks,implementation='separate raw-count detection, saved-score median, component breadth and exact Fraction arithmetic',
             no_program_score_recomputed=True,protected_input_count=len(integrity),utc=datetime.now(timezone.utc).isoformat())
(O/'review_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
cards=[]
for ds in ('GSE198750','GSE314596'):
    rr=[{k:r[k] for k in ('gene','units','equal_unit_detection0','equal_unit_detection8','mean_detection_delta','units_g8_higher','units_g0_higher','units_tied')} for r in summary if r['dataset']==ds and r['scope']=='MATCHED_ALL']
    cards.append(dict(id=ds.lower(),title=ds+'：固定质量配对后的8基因检出证据',queries=[dict(id=ds.lower()+'-gene',source=dict(label='固定activation/HLA-II逐基因核验',files=[P+'_gene_direction_summary.csv',P+'_source_hit_summary.csv'],
         caveats=['检出差为强细胞毒状态减记忆相关状态；不等于旧activation/HLA-II中位数分数的贡献率。','GSE198750为3位供者，GSE314596为21个工作样本；不混合统计独立性。']),
         columns=list(rr[0]),rows=rr,methods=[dict(language='calculation',code='Reuse all eight frozen activation/HLA-II genes and existing quality pairs. Detection is existing data > 0, independently reconciled with counts > 0. Per unit: detected/n for each state; difference = state8 minus state0. Average differences equally across units within each source. No score, threshold or matching change.')])]))
(O/'sources.json').write_text(json.dumps(dict(schemaVersion=1,items=cards),ensure_ascii=False,indent=2),encoding='utf-8')
with (R/'logs'/(P+'.log')).open('a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+f' SEPARATE REVIEW PASS {checks} checks\n')
print(json.dumps(receipt))
