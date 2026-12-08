"""Controller read-only minimum recomputation: no expression models or enrichment."""
from pathlib import Path
import csv,gzip,json,hashlib,collections,datetime
ROOT=Path(__file__).resolve().parents[1]
RUN=ROOT/'results/GSE309462_C2_STAGE_B_20261208_v1/run01'
TAB=ROOT/'results/tables/GSE309462_C2_STAGE_B_20261208_v1'
OUT=ROOT/'reports/GSE309462_C2阶段B统筹验收_20261208_v1'
def read(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
checks=[]
def ck(name,yes):
    checks.append({'check':name,'passed':bool(yes)})
    if not yes:raise AssertionError(name)
meta=read(RUN/'inputs/query_blind_metadata.csv')
cp=read(RUN/'conditional_CD8/query_predictions.csv');fp=read(RUN/'full_TNK/query_predictions.csv')
ck('3999 predictions both branches exact key order',len(meta)==len(cp)==len(fp)==3999 and [r['cell_key'] for r in meta]==[r['cell_key'] for r in cp]==[r['cell_key'] for r in fp])
ck('blind metadata no disease or symptom fields',not any('disease' in k or 'symptom' in k for k in meta[0]))
by=collections.defaultdict(collections.Counter)
for m,p in zip(meta,cp):
    by[m['patient']]['core']+=1
    if float(p['prediction.score.max'])>=.5:by[m['patient']][p['predicted.id']]+=1
counts=collections.Counter(p['predicted.id'] for p in cp if float(p['prediction.score.max'])>=.5)
ck('primary C2=47 GZMK=3859',counts['C2']==47 and counts['GZMK']==3859)
ck('all winner C2=49',sum(p['predicted.id']=='C2' for p in cp)==49)
orig=read(TAB/'T11_all3999_predictions_original_keys.csv.gz')
core=read(ROOT/'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_core_v1.csv')
ck('original core unchanged membership',len({r['canonical_cell_key'] for r in orig})==3999 and {r['canonical_cell_key'] for r in orig}=={r['canonical_cell_key'] for r in core})
q=read(TAB/'T12_locked_patient_eligibility_with_groups.csv')
ck('12 rows patients and group total6+6',len(q)==12 and collections.Counter(r['group'] for r in q)=={'symptomatic':6,'asymptomatic':6})
for r in q:ck('patient counts '+r['patient'],int(r['C2_n'])==by[r['patient']]['C2'] and int(r['GZMK_n'])==by[r['patient']]['GZMK'])
ck('8 and10 retain same one patient',[p for p,c in by.items() if c['C2']>=8]==[p for p,c in by.items() if c['C2']>=10] and sum(c['C2']>=10 for c in by.values())==1)
lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'));join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'))
ck('lock before group join',datetime.datetime.fromisoformat(lock['time'])<datetime.datetime.fromisoformat(join['time']))
ck('lock content unchanged after join',sha(RUN/'threshold_lock.json')==join['threshold_lock_sha256'])
for d in lock['source_tables']:ck('blind locked source hash '+Path(d['path']).name,sha(Path(d['path']))==d['sha256'])
ck('locked 10 and no disease used',lock['C2_minimum_cells']==10 and lock['GZMK_minimum_cells']==10 and not lock['disease_labels_read_for_selection'])
ck('no expression-group join or stageC',not join['expression_joined_to_group'] and not join['stage_C_started'])
group=collections.defaultdict(collections.Counter)
for r in q:
    group[r['group']]['C2_only']+=int(int(r['C2_n'])>=10)
    group[r['group']]['paired']+=int(int(r['C2_n'])>=10 and int(r['GZMK_n'])>=10)
ck('group coverage 1symptomatic 0asymptomatic',group['symptomatic']=={'C2_only':1,'paired':1} and group['asymptomatic']=={'C2_only':0,'paired':0})
for d in json.loads((RUN/'protected_sources_pre.json').read_text(encoding='utf-8')):ck('protected source '+Path(d['path']).name,sha(Path(d['path']))==d['sha256'])
report={'scope':'controller small-table recomputation and source integrity; no biological reanalysis','time':datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),'checks':checks,'all_passed':True,'primary_counts':dict(counts),'group_coverage':{g:dict(v) for g,v in group.items()},'no_stage_C_authorization':True,'no_symptom_expression_or_enrichment_run':True,'scientific_conclusion':'Stage B executed; insufficient C2 patient coverage for Stage C; does not test disease association or prove biological absence'}
(OUT/'统筹数值核查.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'checks':len(checks),'all_passed':True,'C2':47,'GZMK':3859,'eligible_symptomatic':1,'eligible_asymptomatic':0,'stageC':False}))
