"""Minimal independent Stage B table audit; no group expression tests or enrichment."""
from pathlib import Path
import csv, gzip, json, hashlib, collections, datetime
ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT/'results/GSE253903_C2_STAGE_B_20261208_v1/run01'
TAB = ROOT/'results/tables/GSE253903_C2_STAGE_B_20261208_v1'
OUT = ROOT/'reports/GSE253903_C2阶段B统筹验收_20261208_v1'
def read(p):
    with (gzip.open if p.suffix == '.gz' else open)(p, 'rt', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(2**20), b''): h.update(b)
    return h.hexdigest()
checks=[]
def ck(name, yes):
    checks.append({'check':name, 'passed':bool(yes)})
    if not yes: raise AssertionError(name)
# Group table is not read until the blind lock and final delivery exist.
qa=json.loads((RUN/'delivery_QA.json').read_text(encoding='utf-8'))
lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'))
join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'))
ck('lock precedes group join', datetime.datetime.fromisoformat(lock['time']) < datetime.datetime.fromisoformat(join['time']))
ck('locked threshold hash', sha(RUN/'threshold_lock.json') == join['threshold_lock_sha256'])
ck('no disease expression or enrichment', not qa['stage_C_started'] and not qa['symptom_expression_test_performed'] and not qa['enrichment_performed'])
for src in lock['source_tables']:
    p=Path(src['path']); p=p if p.is_absolute() else ROOT/p
    ck('locked source '+p.name, sha(p)==src['sha256'])
d=read(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz')
meta=read(RUN/'inputs/query_blind_metadata.csv')
cp=read(RUN/'conditional_CD8/query_predictions.csv')
fp=read(RUN/'full_TNK/query_predictions.csv')
ck('2698 exact keys both branches', len(d)==len(meta)==len(cp)==len(fp)==2698 and len({r['cell_key'] for r in d})==2698 and [r['cell_key'] for r in d]==[r['cell_key'] for r in meta]==[r['cell_key'] for r in cp]==[r['cell_key'] for r in fp])
ck('blind scientific table', not any('symptom' in k.lower() or 'disease' in k.lower() for k in d[0]))
counts=collections.Counter(); by=collections.defaultdict(collections.Counter)
diag=collections.defaultdict(collections.Counter)
early=['TCF7','CCR7','SELL']; eff=['GZMK','GZMB','PRF1','NKG7']
for r in d:
    p=r['patient']; lab=r['cd8_predicted.id']; high=float(r['cd8_prediction.score.max'])>=.5
    by[p]['core']+=1
    if high: counts[lab]+=1; by[p][lab]+=1
    vals=[float(r[g]) for g in early+eff]
    valid=all(v>=0 and v.is_integer() for v in vals)
    flag=valid and sum(float(r[g])>0 for g in early)>=2 and all(float(r[g])==0 for g in eff)
    for key in [p,'TOTAL']:
        z=diag[key]; z['cells']+=1; z['evaluable']+=int(valid); z['predicate_n']+=int(flag)
        z['GZMK_all_n']+=int(lab=='GZMK'); z['GZMK_high_n']+=int(lab=='GZMK' and high)
        z['predicate_GZMK_all_n']+=int(flag and lab=='GZMK')
        z['predicate_GZMK_high_n']+=int(flag and lab=='GZMK' and high)
        if flag: z['predicate_label_'+lab]+=1
ck('all 7 marker counts evaluable',diag['TOTAL']['evaluable']==2698)
th=int(lock['C2_minimum_cells']); gt=int(lock['GZMK_minimum_cells'])
ck('authorized threshold 8 or10', th in [8,10] and gt==th and not lock['symptom_labels_loaded'] and not lock['disease_effects_viewed'])
patients=read(TAB/'T12_locked_patient_eligibility_with_groups.csv')
ck('12 distinct patients groups6+6',len(patients)==12 and len({r['patient'] for r in patients})==12 and collections.Counter(r['group'] for r in patients)=={'symptomatic':6,'asymptomatic':6})
groups=collections.defaultdict(collections.Counter)
for r in patients:
    p=r['patient']; c=by[p]
    ck('patient count '+p,int(r['C2_n'])==c['C2'] and int(r['GZMK_n'])==c['GZMK'])
    groups[r['group']]['C2_only']+=int(c['C2']>=th)
    groups[r['group']]['paired']+=int(c['C2']>=th and c['GZMK']>=gt)
for src in json.loads((RUN/'protected_sources_pre.json').read_text(encoding='utf-8')):
    p=Path(src['path']); p=p if p.is_absolute() else ROOT/p
    ck('protected source '+p.name, sha(p)==src['sha256'])
out={'scope':'independent small-table counts, seven-gene predicate and integrity only','checks':checks,'all_passed':True,'primary_counts':dict(counts),'locked_threshold':th,'coverage':{g:dict(v) for g,v in groups.items()},'seven_gene_diagnostic':{p:dict(v) for p,v in diag.items()},'no_expression_or_enrichment_tests':True,'stage_C_started':False}
OUT.mkdir(parents=True,exist_ok=True)
(OUT/'统筹数值核查.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
rows=[dict(patient=p,**diag[p]) for p in sorted(diag)]
fields=['patient']+sorted({k for r in rows for k in r if k!='patient'})
with (OUT/'七基因诊断独立复算.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
print(json.dumps({'checks':len(checks),'pass':True,'counts':dict(counts),'threshold':th,'coverage':out['coverage'],'diagnostic':out['seven_gene_diagnostic']['TOTAL']},ensure_ascii=False))
